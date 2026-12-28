# encoding: utf-8
import os
import sys
from pathlib import PurePath
from collections import namedtuple
from struct import Struct, unpack, pack
from typing import BinaryIO, Optional, Any

import numpy as np
from pyNastran.utils import print_bad_path
from pyNastran.converters.tecplot.zone import Zone, TecplotDict
from pyNastran.utils import object_attributes, object_methods, object_stats

from cpylog import __version__ as CPYLOG_VERSION
if CPYLOG_VERSION > '1.6.0':
    from cpylog import get_logger
else:  # pragma: no cover
    from cpylog import get_logger2 as get_logger
PathLike = PurePath | str

# zone_type -> number of nodes per element
NNODES_PER_ELEMENT = {
    2: 3,  # FETRIANGLE
    3: 4,  # FEQUADRILATERAL
    4: 4,  # FETETRAHEDRON
    5: 8,  # FEBRICK
}

ZoneTuple = namedtuple('Zone', ['zone_name',
                                'strand_id', 'solution_time',
                                'zone_type', 'zone_type_str',
                                'data_packing', 'data_packing_str',
                                'celldim',
                                'raw_local',
                                'n_misc_neighbor_connections',
                                'nnodes',
                                'nelement',
                                'ijk'])

class Base:
    def object_attributes(obj: Any, mode: str='public',
                          keys_to_skip: Optional[list[str]]=None,
                          filter_properties: bool=False) -> list[str]:
        """
        List the names of attributes of a class as strings. Returns public
        attributes as default.

        Parameters
        ----------
        obj : instance
            the object for checking
        mode : str
            defines what kind of attributes will be listed
            * 'public' - names that do not begin with underscore
            * 'private' - names that begin with single underscore
            * 'both' - private and public
            * 'all' - all attributes that are defined for the object
        keys_to_skip : list[str]; default=None -> []
            names to not consider to avoid deprecation warnings
        filter_properties: bool: default=False
            filters the @property objects

        Returns
        -------
        attribute_names : list[str]
            sorted list of the names of attributes of a given type or None
            if the mode is wrong

        """
        return object_attributes(obj,
                                 mode=mode,
                                 keys_to_skip=keys_to_skip,
                                 filter_properties=filter_properties)

    def object_methods(obj: Any, mode: str='public',
                       keys_to_skip: Optional[list[str]]=None) -> list[str]:
        """
        List the names of methods of a class as strings. Returns public methods
        as default.

        Parameters
        ----------
        obj : instance
            the object for checking
        mode : str
            defines what kind of methods will be listed
            * "public" - names that do not begin with underscore
            * "private" - names that begin with single underscore
            * "both" - private and public
            * "all" - all methods that are defined for the object
        keys_to_skip : list[str]; default=None -> []
            names to not consider to avoid deprecation warnings

        Returns
        -------
        method : list[str]
            sorted list of the names of methods of a given type
            or None if the mode is wrong

        """
        return object_methods(obj,
                              mode=mode,
                              keys_to_skip=keys_to_skip)

    def object_stats(obj: Any, mode: str='public',
                     keys_to_skip: Optional[list[str]]=None,
                     filter_properties: bool=False) -> str:
        """Prints out an easy to read summary of the object"""
        return object_stats(obj,
                            mode=mode,
                            keys_to_skip=keys_to_skip,
                            filter_properties=filter_properties)


class TecplotBinary(Base):
    def __init__(self, log=None, debug: bool=False):
        # defines binary file specific features
        self._endian: bytes = b'<'
        self._n = 0

        self.tecplot_filename: PathLike = ''
        self.log = get_logger(log, debug)
        self.debug = debug

        # mesh = None : model hasn't been read
        self.is_mesh = None

        self.title = 'tecplot geometry and solution file'
        self.variables = None

        self.zones: list[Zone] = []
        # mesh = True : this is a structured/unstructured grid

        # mesh = False : this is a plot file
        self.use_cols = None

        # TODO: what is this for?
        self.dtype = None

        self._uendian = ''
        self.n = 0

    def show(self, n: int, types: str='ifs', endian=None):  # pragma: no cover
        assert self.n == self.f.tell()
        nints = n // 4
        data = self.f.read(4 * nints)
        strings, ints, floats = self.show_data(data, types=types, endian=endian)
        self.f.seek(self.n)
        return strings, ints, floats

    def show_data(self, data: bytes, types: str='ifs', endian=None):  # pragma: no cover
        """
        Shows a data block as various types

        Parameters
        ----------
        data : bytes
            the binary string bytes
        types : str; default='ifs'
            i - int
            f - float
            s - string
            d - double (float64; 8 bytes)
            q - long long (int64; 8 bytes)

            l - long (int; 4 bytes)
            I - unsigned int (int; 4 bytes)
            L - unsigned long (int; 4 bytes)
            Q - unsigned long long (int; 8 bytes)
        endian : str; default=None -> auto determined somewhere else in the code
            the big/little endian {>, <}

        .. warning:: 's' is apparently not Python 3 friendly

        """
        return self._write_data(sys.stdout, data, types=types, endian=endian)

    def _write_data(self, f, data: bytes, types: str='ifs', endian=None):  # pragma: no cover
        """
        Useful function for seeing what's going on locally when debugging.

        Parameters
        ----------
        data : bytes
            the binary string bytes
        types : str; default='ifs'
            i - int
            f - float
            s - string
            d - double (float64; 8 bytes)
            q - long long (int64; 8 bytes)

            l - long (int; 4 bytes)
            I - unsigned int (int; 4 bytes)
            L - unsigned long (int; 4 bytes)
            Q - unsigned long long (int; 8 bytes)
        endian : str; default=None -> auto determined somewhere else in the code
            the big/little endian {>, <}

        """
        n = len(data)
        nints = n // 4
        ndoubles = n // 8
        strings = None
        ints = None
        floats = None
        longs = None

        if endian is None:
            endian = self._uendian
            assert endian is not None, endian

        f.write('\nndata = %s:\n' % n)
        for typei in types:
            assert typei in 'sifdq lIL', 'type=%r is invalid' % typei

        if 's' in types:
            strings = unpack('%s%is' % (endian, n), data)
            f.write("  strings = %s\n" % str(strings))
        if 'i' in types:
            ints = unpack('%s%ii' % (endian, nints), data)
            chrs = [chr(val) if 40 <= val <= 120 else val
                    for val in ints]
            f.write("  ints    = %s\n" % str(ints))
            f.write("  chrs    = %s\n" % str(chrs))
        if 'f' in types:
            floats = unpack('%s%if' % (endian, nints), data)
            f.write("  floats  = %s\n" % str(floats))
        if 'd' in types:
            doubles = unpack('%s%id' % (endian, ndoubles), data[:ndoubles*8])
            f.write("  doubles (float64) = %s\n" % str(doubles))

        if 'l' in types:
            longs = unpack('%s%il' % (endian, nints), data)
            f.write("  long  = %s\n" % str(longs))
        if 'I' in types:
            ints2 = unpack('%s%iI' % (endian, nints), data)
            f.write("  unsigned int = %s\n" % str(ints2))
        if 'L' in types:
            longs2 = unpack('%s%iL' % (endian, nints), data)
            f.write("  unsigned long = %s\n" % str(longs2))
        if 'q' in types:
            longs = unpack('%s%iq' % (endian, ndoubles), data[:ndoubles*8])
            f.write("  long long (int64) = %s\n" % str(longs))
        f.write('\n')
        return strings, ints, floats

    def show_ndata(self, n: int, types: str='ifs'):  # pragma: no cover
        return self._write_ndata(sys.stdout, n, types=types)

    def _write_ndata(self, f, n: int, types: str='ifs'):  # pragma: no cover
        """
        Useful function for seeing what's going on locally when debugging.
        """
        nold = self.n
        data = self.f.read(n)
        self.n = nold
        self.f.seek(self.n)
        return self._write_data(f, data, types=types)

    def write_tecplot_binary(self, tecplot_filename: PathLike,
                             version: str='102') -> None:
        assert version == '102', version
        for izone, zone in enumerate(self.zones):
            if zone.element_data is not None and zone.element_data.shape[1]:
                # TODO: support cell centered data
                raise NotImplementedError(f'zone {izone} ({zone.name!r}) has cell centered '
                                          'data, which cannot be written to binary')

        nvars = len(self.variables)
        #sprint('vars =', self.variables)
        assert nvars >= 1, self.variables
        self.log.info(f'writing Tecplot binary {tecplot_filename}')
        with open(tecplot_filename, 'wb') as tecplot_file:
            _write_binary_header(self, tecplot_file, version)
            _write_binary_zone_headers(
                self, tecplot_file, nvars, version)
            _write_binary_results(
                self, tecplot_file, nvars, version)

    def read_tecplot_binary(self, tecplot_filename: PathLike,
                            zones_to_exclude: Optional[list[int]]=None,
                            zones_to_include: Optional[list[int]] = None,
                            ) -> None:
        """
        Supports multiblock, but FEQUADs in BLOCK format only
        This is actually a semi-competent reader, so that's the good news

        http://www.hgs.k12.va.us/tecplot/documentation/tp_data_format_guide.pdf
        """
        set_zones_to_exclude, set_zones_to_include = get_zones_set(
            zones_to_exclude, zones_to_include)
        log = self.log
        assert os.path.exists(tecplot_filename), print_bad_path(tecplot_filename)
        log.info(f'reading tecplot: {tecplot_filename}')

        self.n = 0
        with open(tecplot_filename, 'rb') as self.f:
            file_obj = self.f
            out = _read_binary_header(self, file_obj)
            version, header_dict, title, file_type, variables, zone_tuples = out
            del out

            self.is_mesh = True
            self.header_dict = header_dict
            self.variables = variables
            self.title = title

            nvars = len(variables)

            # zone_data for every zone (even excluded ones) because a
            # later zone may share variables with it
            all_zone_data: list[np.ndarray] = []
            for izone, zone_tuple in enumerate(zone_tuples):
                zone_name = zone_tuple.zone_name
                log.debug(f'-----izone={izone} {zone_name!r}-----')
                tris, quads, tets, hexas, zone_data = _read_binary_results(
                    self, file_obj, zone_tuple, nvars, version, all_zone_data)
                all_zone_data.append(zone_data)
                if quads is not None:
                    log.debug(f'quads.min/max = {quads.min()} {quads.max()}')
                    assert quads.min() >= 0, quads.min()

                save_zone = get_save_zone_flag(
                    log, izone, set_zones_to_exclude, set_zones_to_include)
                if save_zone:
                    zone = Zone.set_zone_from_360(
                        log, header_dict, variables,
                        zone_name,
                        strand_id=zone_tuple.strand_id,
                        data_packing=zone_tuple.data_packing_str,
                        zone_type=zone_tuple.zone_type_str,
                        tris=tris, quads=quads,
                        tets=tets, hexas=hexas,
                        zone_data=zone_data,
                        )
                    if zone_tuple.ijk is not None:
                        # ORDERED: I, J, K like the ascii reader
                        imax, jmax, kmax = zone_tuple.ijk
                        zone.headers_dict['I'] = imax
                        if jmax > 1 or kmax > 1:
                            zone.headers_dict['J'] = jmax
                        if kmax > 1:
                            zone.headers_dict['K'] = kmax
                    self.zones.append(zone)
                #assert quads.max() <= 236_064, (zone_name, quads.max())

            # final check
            data = file_obj.read(1)
            if len(data):
                raise RuntimeError("there is data at the end of the file "
                                   "that wasn't read")
        if self.zones:
            zone = self.zones[-1]
            self.header_dict = zone.headers_dict
            self.variables = zone.variables
        del self.f

def _write_binary_zone_headers(model: TecplotBinary,
                               tecplot_file: BinaryIO,
                               nvars: int,
                               version: str) -> None:
    #end 357.0, 299.0,
    start_of_zone_flag = pack(b'<f', 299.0)
    for zone in model.zones:
        tecplot_file.write(start_of_zone_flag)
        zone_type = _get_binary_zone_type(zone)

        if version == '102':
            #print(f'writing name={zone.name!r}')
            data = _write_string(zone.name)
            tecplot_file.write(data)

            # zone_color=-1 (Tecplot picks), zone_type
            data = pack('<2i', -1, zone_type)
            tecplot_file.write(data)

            # data_packing=0 (BLOCK), specify_var_location=0,
            # n_face_neighbor_connections=0
            data = pack('<3i', 0, 0, 0)
            tecplot_file.write(data)

            if zone_type == 0:
                # ORDERED: IMax, JMax, KMax
                imax, jmax, kmax = _get_ijk(zone)
                data = pack('<3i', imax, jmax, kmax)
            else:
                # FE: NumPts, NumElements, ICellDim, JCellDim, KCellDim
                data = pack('<5i', zone.nnodes, zone.nelements, 0, 0, 0)
            tecplot_file.write(data)

            # no auxiliary data
            data = pack('<i', 0)
            tecplot_file.write(data)
        else:
            raise NotImplementedError(version)
    return

def _get_binary_zone_type(zone: Zone) -> int:
    """gets the binary zone type (0=ORDERED, 2=FETRIANGLE, ..., 5=FEBRICK)"""
    if zone.is_structured:
        return 0
    return zone.zone_type_int

def _get_ijk(zone: Zone) -> tuple[int, int, int]:
    """gets IMax, JMax, KMax for an ORDERED zone"""
    headers_dict = zone.headers_dict
    imax = int(headers_dict['I'])
    jmax = int(headers_dict.get('J', 1))
    kmax = int(headers_dict.get('K', 1))
    nnodes = imax * jmax * kmax
    assert nnodes == zone.nnodes, (imax, jmax, kmax, nnodes, zone.nnodes)
    return imax, jmax, kmax

def _write_binary_results(model: TecplotBinary,
                          tecplot_file: BinaryIO,
                          nvars: int, version: str) -> None:
    #elif flag == 357.0:
    # EOHMARKER (end of header marker)

    assert isinstance(version, str), version

    #end 357.0, 299.0,
    start_of_results_flag = pack(b'<f', 357.0)
    start_of_zone_flag = pack(b'<f', 299.0)

    #print('writing 357.0')
    tecplot_file.write(start_of_results_flag)

    for zone in model.zones:
        #print('writing 299.0')
        tecplot_file.write(start_of_zone_flag)
        zone_type = _get_binary_zone_type(zone)

        # INT32*N
        # Variable data format, N=Total number of vars
        # 1=Float, 2=Double, 3=LongInt,
        # 4=ShortInt, 5=Byte, 6=Bit
        results = []
        dtypes = []
        _prep_results_dtypes(results, dtypes, zone.zone_data)

        data = pack(f'<{nvars}i', *dtypes)
        tecplot_file.write(data)

        # only version 102 is written, which has no passive variables
        has_var_sharing = 0
        data = pack(b'<i', has_var_sharing)
        tecplot_file.write(data)

        connectivity_sharing = -1
        data = pack(b'<i', connectivity_sharing)
        tecplot_file.write(data)

        if version != '102': # definitely right
            # Tecplot 10
            min_max_data = _get_min_max(results)
            tecplot_file.write(min_max_data)

        ## Zone Data. Each variable is in data format as
        ## specified above
        for result in results:
            datai = result.tobytes()
            tecplot_file.write(datai)

        if zone_type == 0:  # ORDERED; no connectivity
            continue
        elif zone_type == 2: # FETRIA
            elements = zone.tri_elements
        elif zone_type == 3: # FEQUAD
            elements = zone.quad_elements
        elif zone_type == 4: # FETETRAHEDRON
            elements = zone.tet_elements
        elif zone_type == 5:  # FEBRICK
            elements = zone.hexa_elements
        else:
            raise RuntimeError(zone_type)
        # version 102 connectivity is one based
        elements_one_based = np.asarray(elements, dtype='int32') + 1
        tecplot_file.write(elements_one_based.ravel().tobytes())
    return


def _prep_results_dtypes(results_list: list[np.ndarray],
                         dtypes: list[int],
                         data: np.ndarray,) -> None:
    nvars = data.shape[1]
    assert nvars >= 1, nvars
    for i in range(nvars):
        results_list.append(data[:, i])
    dtypes += _get_dtypes_from_array(data)
    assert len(dtypes) > 0

def _read_binary_results(
        self: TecplotBinary,
        file_obj: BinaryIO,
        zone: ZoneTuple,
        nvars: int,
        version: bytes,
        previous_zone_data: list[np.ndarray]) -> tuple[
            Optional[np.ndarray], # tris
            Optional[np.ndarray], # quads
            Optional[np.ndarray], # tets
            Optional[np.ndarray], # hexas
            np.ndarray,           # zone_data
        ]:
    """
    Reads the DATA SECTION of a single zone (after the EOHMARKER).

    Version 102 (Tecplot 10)::

      FLOAT32         zone marker = 299.0
      INT32*NV        variable data format
                      1=Float, 2=Double, 3=LongInt, 4=ShortInt, 5=Byte, 6=Bit
      INT32           has variable sharing (0=no, 1=yes)
      INT32*NV        zero based zone to share each variable with
                      (-1 = no sharing; only if 'has variable sharing')
      INT32           zero based zone to share connectivity with (-1 = no sharing)
      data            one array per non-shared variable
      INT32*L*NElem   (FE) one based connectivity

    Version 112 (Tecplot 360) adds:

      INT32           has passive variables (before 'has variable sharing')
      INT32*NV        is variable passive (only if 'has passive variables')
      FLOAT64*2*NV'   (min, max) of each non-shared, non-passive variable
                      (after the connectivity sharing flag)
      INT32*L*NElem   (FE) zero based connectivity

    Parameters
    ----------
    zone : ZoneTuple
        the zone header
    nvars : int
        the number of variables
    version : bytes
        b'102' or b'112'
    previous_zone_data : list[np.ndarray]
        the (nnodes, nvars) data of the previous zones; used for
        variable sharing

    Returns
    -------
    tris, quads, tets, hexas : (nelement, L) int ndarray or None
        the zero based connectivity (version 102 is converted from one based);
        all None for ORDERED zones; only the one matching the zone type is set
    zone_data : (nnodes, nvars) float ndarray
        the nodal data

    Notes
    -----
    Passive variables have no data and are set to 0.0, which is how
    Tecplot treats them.
    Version 112 data is always in BLOCK format, regardless of the
    zone header.  Version 102 POINT data is interleaved by node.
    """
    log = self.log
    zone_type = zone.zone_type
    nnodes = zone.nnodes
    nelement = zone.nelement
    is_v102 = (version == b'102')

    # FLOAT32: zone marker = 299.0
    data = file_obj.read(4); self.n += 4
    marker, = unpack('<f', data)
    assert marker == 299.0, marker

    # INT32*NV: variable data format
    ndata = 4 * nvars; data = file_obj.read(ndata); self.n += ndata
    data_fmts = list(unpack(f'<{nvars}i', data))
    log.debug(f'data_fmts={data_fmts}')

    is_passive = np.zeros(nvars, dtype='bool')
    if not is_v102:
        # INT32: has passive variables (0=no, 1=yes)
        data = file_obj.read(4); self.n += 4
        has_passive_vars, = unpack('<i', data)
        assert has_passive_vars in {0, 1}, has_passive_vars
        if has_passive_vars:
            # INT32*NV: is variable passive (0=no, 1=yes)
            ndata = 4 * nvars; data = file_obj.read(ndata); self.n += ndata
            is_passive = (np.frombuffer(data, dtype='int32') == 1)
            log.debug(f'is_passive={is_passive.tolist()}')

    # INT32: has variable sharing (0=no, 1=yes)
    data = file_obj.read(4); self.n += 4
    has_var_sharing, = unpack('<i', data)
    assert has_var_sharing in {0, 1}, has_var_sharing
    share_zone = np.full(nvars, -1, dtype='int32')
    if has_var_sharing:
        # INT32*NV: zero based zone number to share each variable with
        ndata = 4 * nvars; data = file_obj.read(ndata); self.n += ndata
        share_zone = np.frombuffer(data, dtype='int32').copy()
        log.debug(f'share_zone={share_zone.tolist()}')
        assert share_zone.max() < len(previous_zone_data), (share_zone, len(previous_zone_data))

    # INT32: zero based zone number to share connectivity with (-1=no sharing)
    data = file_obj.read(4); self.n += 4
    connectivity_sharing, = unpack('<i', data)
    if connectivity_sharing != -1:
        # TODO: support connectivity sharing
        raise NotImplementedError(f'connectivity_sharing={connectivity_sharing}')

    is_ordered = is_ordered_zone(zone_type)
    if is_fe_poly_zone(zone_type):
        # TODO: support FEPOLYGON/FEPOLYHEDRON zones (p.158)
        raise NotImplementedError('FEPOLYGON/FEPOLYHEDRON zones are not supported')
    if not is_ordered and zone_type not in NNODES_PER_ELEMENT:
        # TODO: support FELINESEG zones
        raise NotImplementedError(f'zone_type={zone_type_int_to_str(zone_type)}')

    is_shared = (share_zone != -1)
    has_data = ~(is_passive | is_shared)
    nvars_data = int(has_data.sum())
    if not is_v102 and nvars_data:
        # FLOAT64*2*NV': (min, max) of each non-shared, non-passive variable
        unused_min_max, ndata = _read_binary_min_max(file_obj, nvars_data)
        self.n += ndata

    # Zone Data. Each variable is in the data format specified above.
    data_fmts_data = [data_fmt for data_fmt, is_datai in zip(data_fmts, has_data)
                      if is_datai]
    if nvars_data:
        nvalues = nvars_data * nnodes
        zone_data0, ndata = _load_binary_data(file_obj, nvalues, data_fmts_data)
        self.n += ndata
        if is_v102 and zone.data_packing == 1:
            # POINT: x1, y1, z1, ..., x2, y2, z2, ...
            zone_data_active = zone_data0.reshape((nnodes, nvars_data))
        else:
            # BLOCK: x1, x2, ..., y1, y2, ...
            zone_data_active = zone_data0.reshape((nvars_data, nnodes)).T
        dtype = zone_data_active.dtype
    else:
        dtype = 'float32'

    zone_data = np.zeros((nnodes, nvars), dtype=dtype)
    if nvars_data:
        zone_data[:, has_data] = zone_data_active
    for ivar in np.where(is_shared)[0]:
        zone_data[:, ivar] = previous_zone_data[share_zone[ivar]][:, ivar]
    assert file_obj.tell() == self.n

    tris = quads = tets = hexas = None
    if is_ordered:
        # ORDERED zones have no connectivity
        return tris, quads, tets, hexas, zone_data

    # INT32*L*NElem: connectivity (one based for 102; zero based for 112)
    nnodes_per_element = NNODES_PER_ELEMENT[zone_type]
    nints = nnodes_per_element * nelement
    elements0, ndata = _load_binary_data(file_obj, nints, data_fmt='int32')
    self.n += ndata
    elements = elements0.reshape(nelement, nnodes_per_element)
    if is_v102:
        elements = elements - 1
    if nelement:
        assert elements.min() >= 0, elements.min()
        assert elements.max() < nnodes, (elements.max(), nnodes)

    if zone_type == 2:    # FETRIANGLE
        tris = elements
    elif zone_type == 3:  # FEQUADRILATERAL
        quads = elements
    elif zone_type == 4:  # FETETRAHEDRON
        tets = elements
    else:  # zone_type == 5: FEBRICK
        hexas = elements
    return tris, quads, tets, hexas, zone_data


def find_ints(file_obj: BinaryIO, n0: int) -> int: # pragma: no cover
    """
    The Tecplot 360 manual is unclear, so to figure out the data
    structure we can just search for known data. It's best to search
    for elements (they're ints).  If I know that there are 100,000
    values prior to the element data, I can figure out that that data
    has to be a lot of results first
    """
    # first_quad is the element we're looking for
    # values are 0 - based, so first_quad -> first_quad2
    first_quad = [38913, 7087, 7094, 7094]
    first_quad2 = [val - 1 for val in first_quad]
    first_val = first_quad2[0]

    #nvalues = 1_000_000
    nvalues = 921_000
    ndata = nvalues * 4; datai = file_obj.read(ndata)
    ints = np.frombuffer(datai, dtype='int32')
    i0s = np.where(ints == first_val)[0]
    for i0 in i0s:
        print('  ', i0, ints[i0:i0+4])
    file_obj.seek(n0)

    #i0 = 920705
    #ndata2 = 3682712
    ndata2 = i0s[0] * 4
    print('i0 =', i0, ndata2)
    return ndata2

def _load_binary_data(file_obj: BinaryIO,
                      nvalues: int,
                      data_fmt: list[int] | int | str) -> tuple[np.ndarray, int]:
    """
    Reads BLOCK formatted data (all values of variable 1, then variable 2, ...)

    Variable data format
    N=Total number of vars
    1=Float, 2=Double, 3=LongInt,
    4=ShortInt, 5=Byte, 6=Bit

    Parameters
    ----------
    nvalues : int
        number of values to read
    data_fmt : list[int], int, str
        str: int32, int64, float32, float64
        int: 1, 2, 3, 4, 5
        data_fmt: [1, 1, 1, ...], [2, 2, 2, ...], [1, 2, 1, ...]

    Returns
    -------
    data_array : (nvalues, ) ndarray
        the data; mixed formats are upcast to float64
    ndata : int
        the number of bytes read

    Notes
    -----
    There is no official int32 option in the Tecplot format, so -1 is
    used internally for int32 connectivity.
    TODO: doesn't support 6 (Bit)
    """
    data_fmts = _data_fmt_to_list(data_fmt)
    nvars = len(data_fmts)
    assert nvalues % nvars == 0, (nvalues, nvars, nvalues % nvars)
    nvalues_per_variable = nvalues // nvars

    ndatas, dtypes = _data_fmt_ndatas_dtype(data_fmts)

    if max(data_fmts) == min(data_fmts):
        dtype = dtypes[0]
        ndata = nvalues * int(ndatas[0])
        data = file_obj.read(ndata)
        assert len(data) == ndata, (len(data), ndata)
        data_array = np.frombuffer(data, dtype=dtype)
    else:
        ndata = 0
        arrays = []
        for dtype, ndatai in zip(dtypes, ndatas):
            nbytes = nvalues_per_variable * int(ndatai)
            data = file_obj.read(nbytes)
            assert len(data) == nbytes, (len(data), nbytes)
            arrays.append(np.frombuffer(data, dtype=dtype).astype('float64'))
            ndata += nbytes
        data_array = np.hstack(arrays)
    return data_array, ndata


def _data_fmt_ndatas_dtype(data_fmts: list[int]) -> tuple[np.ndarray, list[str]]:
    """
    TODO: there is no official int32 option using the integer format?
    TODO: doesn't support 4, 5, 6 -> (shortInt, Byte, Bit)
    """
    ndata_fmts = len(data_fmts)
    ndatas = np.zeros(ndata_fmts, dtype='int32')
    dtypes = []
    for i, data_fmt in enumerate(data_fmts):
        if data_fmt == -1:  # faked
            ndata = 4
            dtype = 'int32'
        elif data_fmt == 1:
            ndata = 4
            dtype = 'float32'
        elif data_fmt == 2:
            dtype = 'float64'
            ndata = 8
        elif data_fmt == 3:
            dtype = 'int64'
            ndata = 8
        elif data_fmt == 4:
            dtype = 'int16'
            ndata = 2
        elif data_fmt == 5:
            dtype = 'uint8'
            ndata = 1
        else:
            raise NotImplementedError(data_fmt)
        ndatas[i] = ndata
        dtypes.append(dtype)
    return ndatas, dtypes

def _data_fmt_to_list(data_fmt: str | int | list[int]) -> list[int]:
    """
    puts the data in tecplot form

    TODO: there is no official int32 option using the integer format?
    TODO: doesn't support 4, 5, 6 -> (shortInt, Byte, Bit)
    """
    if isinstance(data_fmt, str):
        if data_fmt == 'int32':
            data_fmt = -1  # faked
        elif data_fmt == 'float32':
            data_fmt = 1
        elif data_fmt == 'float64':
            data_fmt = 2
        elif data_fmt == 'int64':
            data_fmt = 3
        else:
            raise RuntimeError(data_fmt)

    if isinstance(data_fmt, int):
        data_fmts = [data_fmt]
    else:
        data_fmts = data_fmt
    return data_fmts

def _get_dtypes_from_array(data: np.ndarray) -> list[int]:
    """
     INT32*N
    Variable data format, N=Total number of vars
    1=Float, 2=Double, 3=LongInt,
    4=ShortInt, 5=Byte, 6=Bit
    """
    assert len(data.shape) == 2, data.shape
    dtype = data.dtype.name
    nvars = data.shape[1]
    if dtype == 'float32':
        dtypes = [1] * nvars
    elif dtype == 'float64':
        dtypes = [2] * nvars
    else:
        raise RuntimeError(dtype)
    return dtypes

def _read_binary_zone_headers(
        self,
        file_obj: BinaryIO,
        n: int, nvars: int,
        version: bytes) -> tuple[int, list[ZoneTuple]]:
    """
    Reads the zone headers (iv. Zones) of the HEADER SECTION

    Version 102 (Tecplot 10)::

      FLOAT32   zone marker = 299.0
      INT32*N   zone name
      INT32     zone color (-1 = Tecplot picks)
      INT32     zone type
      INT32     data packing (0=BLOCK, 1=POINT)
      INT32     specify var location (0=all nodal, 1=specify)
      INT32*NV  variable location (only if specify var location)
      INT32     number of user defined face neighbor connections
      INT32*3   (ORDERED) IMax, JMax, KMax
      INT32*2   (FE) NumPts, NumElements
      INT32*3   (FE) ICellDim, JCellDim, KCellDim (unused)
      INT32     1=auxiliary name/value pair to follow, 0=no more

    Version 112 (Tecplot 360)::

      FLOAT32   zone marker = 299.0
      INT32*N   zone name
      INT32     parent zone
      INT32     strand id
      FLOAT64   solution time
      INT32     not used (-1)
      INT32     zone type
      INT32     specify var location (0=all nodal, 1=specify)
      INT32*NV  variable location (only if specify var location)
      INT32     are raw local 1-to-1 face neighbors supplied
      INT32     number of misc user defined face neighbor connections
      INT32*3   (ORDERED) IMax, JMax, KMax
      INT32*2   (FE) NumPts, NumElements
      INT32*3   (FE) ICellDim, JCellDim, KCellDim (unused)
      INT32     1=auxiliary name/value pair to follow, 0=no more

    Notes
    -----
    Version 112 has no data packing flag; the data is always BLOCK.
    TODO: has an artificial cap of 1000 zones
    TODO: FELINESEG, FEPOLYGON/FEPOLYHEDRON, cell centered
          and face neighbor zones are not supported
    """
    zones = []
    izone = -1
    log = self.log
    while izone < 1000:
        izone += 1
        data = file_obj.read(4); n += 4
        zone_marker = unpack('<f', data)[0]
        if zone_marker != 299.0:
            log.debug(f'end of zones; marker={zone_marker}')
            n -= 4
            file_obj.seek(n)
            break
        assert n == file_obj.tell()

        # Zone name.
        # N = (length of zone name) + 1.
        zone_name, n = _read_string(file_obj, n)
        log.debug(f'zone_name = {zone_name!r}')

        if version == b'102':
            data = file_obj.read(20); n += 20
            (unused_zone_color, zone_type, data_packing, specify_var,
             n_misc_neighbor_connections) = unpack('<5i', data)
            strand_id = -1
            solution_time = np.nan
            raw_local = 0
        elif version == b'112':
            data = file_obj.read(24); n += 24
            (unused_parent_zone, strand_id, solution_time,
             unused_a, zone_type, specify_var) = unpack('<2id2i', data)
            data_packing = 0  # BLOCK
        else:
            raise NotImplementedError(version)

        log.debug(f'  strand_id={strand_id} solution_time={solution_time:g} '
                  f'zone_type={zone_type} data_packing={data_packing} '
                  f'specify_var={specify_var}')
        assert zone_type in {0, 1, 2, 3, 4, 5, 6, 7}, zone_type
        assert -2 <= strand_id < 32700, strand_id
        assert data_packing in {0, 1}, data_packing
        assert specify_var in {0, 1}, specify_var

        if specify_var:
            # INT32*NV: 0=node, 1=cell centered
            ndatai = 4 * nvars; data = file_obj.read(ndatai); n += ndatai
            var_location = np.frombuffer(data, dtype='int32')
            if var_location.max() != 0:
                # TODO: support cell centered data
                raise NotImplementedError(f'cell centered data; var_location={var_location.tolist()}')

        if version == b'112':
            data = file_obj.read(8); n += 8
            raw_local, n_misc_neighbor_connections = unpack('<2i', data)
            assert raw_local in {0, 1}, raw_local
        log.debug(f'  raw_local={raw_local} '
                  f'n_misc_neighbor_connections={n_misc_neighbor_connections}')
        if raw_local or n_misc_neighbor_connections:
            # TODO: support face neighbors
            raise NotImplementedError(f'face neighbors; raw_local={raw_local} '
                                      f'n_misc_neighbor_connections={n_misc_neighbor_connections}')

        if is_fe_poly_zone(zone_type):
            # TODO: support FEPOLYGON/FEPOLYHEDRON zones (p.153)
            raise NotImplementedError('FEPOLYGON/FEPOLYHEDRON zones are not supported')

        if is_ordered_zone(zone_type):
            # INT32*3: IMax, JMax, KMax
            data = file_obj.read(12); n += 12
            ijk = unpack('<3i', data)
            assert min(ijk) >= 1, ijk
            nnodes = ijk[0] * ijk[1] * ijk[2]
            nelement = 0
            celldim = [0, 0, 0]
            log.debug(f'  ijk={ijk} nnodes={nnodes}')
        else:
            # INT32*5: NumPts, NumElements, ICellDim, JCellDim, KCellDim
            data = file_obj.read(20); n += 20
            nnodes, nelement, *celldim = unpack('<5i', data)
            ijk = None
            log.debug(f'  nnodes={nnodes} nelement={nelement} celldim={celldim}')
            assert nelement > 0, nelement
        assert nnodes > 0, nnodes

        # auxiliary data name/value pairs
        while True:
            data = file_obj.read(4); n += 4
            has_aux, = unpack('<i', data)
            assert has_aux in {0, 1}, has_aux
            if has_aux == 0:
                break
            aux_name, n = _read_string(file_obj, n)
            data = file_obj.read(4); n += 4
            aux_value_format, = unpack('<i', data)
            assert aux_value_format == 0, aux_value_format  # 0=string
            aux_value, n = _read_string(file_obj, n)
            log.debug(f'  aux: {aux_name}={aux_value!r}')
        assert n == file_obj.tell()

        if zone_type != 0 and zone_type not in NNODES_PER_ELEMENT:
            # TODO: support FELINESEG zones
            raise NotImplementedError(f'zone_type={zone_type_int_to_str(zone_type)}')

        data_packing_str = 'BLOCK' if data_packing == 0 else 'POINT'
        zone_type_str = zone_type_int_to_str(zone_type)

        zone = ZoneTuple(
            zone_name=zone_name,
            strand_id=strand_id,
            solution_time=solution_time,
            zone_type=zone_type,
            zone_type_str=zone_type_str,
            data_packing=data_packing,
            data_packing_str=data_packing_str,
            raw_local=raw_local,
            n_misc_neighbor_connections=n_misc_neighbor_connections,
            celldim=celldim,
            nnodes=nnodes,
            nelement=nelement,
            ijk=ijk)
        zones.append(zone)
    return n, zones


def zone_type_int_to_str(zone_type: int) -> str:
    """converts the binary zone type to a string (e.g., 5 -> 'FEBRICK')"""
    zone_types = {
        0: 'ORDERED',
        1: 'FELINESEG',
        2: 'FETRIANGLE',
        3: 'FEQUADRILATERAL',
        4: 'FETETRAHEDRON',
        5: 'FEBRICK',
        6: 'FEPOLYGON',
        7: 'FEPOLYHEDRON',
    }
    if zone_type not in zone_types:
        raise NotImplementedError(zone_type)
    return zone_types[zone_type]

def is_ordered_zone(zone_type: int) -> bool:
    """
    0=ORDERED***
    1=FELINESEG
    2=FETRIANGLE
    3=FEQUADRILATERAL
    4=FETETRAHEDRON
    5=FEBRICK
    6=FEPOLYGON
    7=FEPOLYHEDRON
    """
    ordered_zone = (zone_type == 0)
    return ordered_zone

def is_fe_poly_zone(zone_type: int) -> bool:
    """
    0=ORDERED
    1=FELINESEG
    2=FETRIANGLE
    3=FEQUADRILATERAL
    4=FETETRAHEDRON
    5=FEBRICK
    6=FEPOLYGON***
    7=FEPOLYHEDRON***
    """
    fe_poly = (zone_type in {6, 7})
    return fe_poly

def is_fe_zone(zone_type: int) -> bool:
    """
    0=ORDERED
    1=FELINESEG***
    2=FETRIANGLE***
    3=FEQUADRILATERAL***
    4=FETETRAHEDRON***
    5=FEBRICK***
    6=FEPOLYGON***
    7=FEPOLYHEDRON***
    """
    fe_poly = (zone_type in {1, 2, 3, 4, 5, 6, 7})
    return fe_poly

def _write_string(title: str) -> bytes:
    """we convert to an A to 65 using the ascii system"""
    ints = []

    # verify we're in ascii, so we don't get ord bugs
    unused_title_bytes = title.encode('ascii')

    for char in title:
        ints.append(ord(char))
    ints.append(0)  # end of string flag
    nchars = len(ints)

    data = pack(f'<{nchars}i', *ints)
    #print(f'string_ints = {title} {ints}')
    return data

def _write_binary_header(model: TecplotBinary,
                         teplot_file: BinaryIO,
                         version: str) -> None:
    # write header
    assert version == '102', version
    version_bytes = version.encode('ascii')
    version_marker = b'#!TDV' + version_bytes
    assert version_marker in {b'#!TDV102', b'#!TDV111', b'#!TDV112', }, version_marker

    byte_order = 1 # little endian
    data = pack('<8si', version_marker, byte_order)
    teplot_file.write(data)
    teplot_file.write(_write_string(model.title))

    #header_dict['title'] = title
    #header_dict['variables'] = var_names

    nvars = len(model.variables)
    data = pack(b'<i', nvars)
    teplot_file.write(data)
    assert len(model.variables) > 0
    for var in model.variables:
        teplot_file.write(_write_string(var))

def _read_binary_header(model: TecplotBinary,
                        file_obj: BinaryIO) -> tuple[bytes, TecplotDict,
                                                     str, str,
                                                     list[str], list[ZoneTuple]]:
    #version, header_dict, title, file_type, var_names, zones
    """
    HEADER SECTION
    The header section contains: the version number of the file, a title
    of the file, the names of the variables to be plotted, the
    descriptions of all zones to be read in and all text and geometry
    definitions.
    """
    self = model
    log = self.log
    data = file_obj.read(8); model.n += 8

    # i. Magic number, Version number
    version_marker = unpack('<8s', data)[0]
    #b'#!TDV102',  # Tecplot 10; 2003
    #b'#!TDV111',  # Tecplot 360; 2008  <--- not supported
    #b'#!TDV112',  # Tecplot 360; 2015 Fun3d
    #b'#!TDV191',  # Tecplot 360; 2020  <--- not supported
    assert version_marker in {b'#!TDV102', b'#!TDV111', b'#!TDV112', }, version_marker

    version = version_marker[5:]
    assert version in {b'102', b'112'}, version
    log.debug(f'version = {version!r}')

    # ii. Integer value of 1.
    data = file_obj.read(4); model.n += 4
    byte_order = unpack('<i', data)[0]
    assert byte_order == 1, byte_order

    if version == b'102':  # Tecplot 10; 2003
        file_type_int = 0
    else:
        # iii. Title and variable names.
        # FileType:
        #   0 = FULL,
        #   1 = GRID,
        #   2 = SOLUTION
        data = file_obj.read(4); model.n += 4
        file_type_int = unpack('<i', data)[0]
        assert file_type_int == 0, file_type_int

    if file_type_int == 0:
        file_type = 'full'
    else:
        raise NotImplementedError(file_type_int)

    title, n = _read_string(file_obj, model.n)
    log.debug(f'title = {title!r}')
    model.n = n

    # Number of variables (NumVar) in the datafile.
    data = file_obj.read(4); model.n += 4
    nvars = unpack('<i', data)[0]
    assert 1 <= nvars <= 100_000, nvars  # upper bound catches a misread
    #print(f'nvars = {nvars}')w
    log.debug(f'nvars = {nvars}')

    # Variable names.
    # N = L[1] + L[2] + .... L[NumVar]
    #where:
    # L[i] = length of the ith variable name + 1
    # (for the terminating 0 value).
    var_names = []
    for unused_ivar in range(nvars):
        var_name, n = _read_string(file_obj, model.n)
        model.n = n
        var_names.append(var_name)
    log.debug('var_names = %s' % var_names)
    assert model.n == model.f.tell()

    #------------------------------------------
    # iv. Zones
    #Zone marker. Value = 299.0
    n, zones = _read_binary_zone_headers(
        model, model.f, model.n, nvars, version)
    model.n = n

    data = file_obj.read(4); model.n += 4
    flag = unpack('f', data)[0]

    if flag == 299.0:
        raise RuntimeError('geometry')
        # geometry
        y = 1
        # INT32
        # Position CoordSys
        #   0=Grid, 1=Frame,
        #   2=FrameOffset(not used),
        #   3= OldWindow(not used),
        #   4=Grid3D
        #
        # INT32
        # Scope 0=Global 1=Local
        #
        # INT32
        # DrawOrder 0=After, 1=Before
        #
        # FLOAT64*3
        # (X or Theta),(Y or R),(Z or dummy)
        # i.e. the starting location
        #
        # INT32
        # Zone (0=all)
        #
        # INT32
        # Color
        #
        # INT32
        # FillColor
        #
        # INT32
        # IsFilled (0=no 1=yes)
        #
        # INT32
        # GeomType 0=Line, 1=Rectangle 2=Square,
        # 3=Circle, 4=ellipse
        #
        # INT32
        # LinePattern 0=Solid 1=Dashed 2=DashDot
        # 3=DashDotDot 4=Dotted
        # 5=LongDash
        #
        # FLOAT64
        # Pattern Length
        #
        #
        # FLOAT64
        # Line Thickness
        ndata = (
            4 * 4 + 3 * 8 +
            4 * 5 + 8
        )
        data = file_obj.read(ndata); model.n += ndata
        (position_coord, scope, draw_order, x, y, z, zone,
        color, fillcolor, is_filled, geom_type, linepattern, pattern_length,
        ) = unpack('<3idddi 5id ', data)
        del position_coord, scope, draw_order, x, y, z, zone
        del color, fillcolor, is_filled, geom_type, linepattern, pattern_length
    elif flag == 357.0:
        # EOHMARKER (end of header marker)
        pass
    else:
        raise RuntimeError(f'expected a geometry (299.0) or end of header (357.0) marker; flag={flag}')

    header_dict = TecplotDict()
    header_dict['title'] = title
    header_dict['variables'] = var_names
    return version, header_dict, title, file_type, var_names, zones


def _get_min_max(results: list[np.ndarray]) -> list[np.ndarray]:
    min_max = []
    for result in results:
        mini = result.min()
        maxi = result.max()
        min_max.append(np.array([mini, maxi]))
    return min_max

def _read_binary_min_max(file_obj: BinaryIO, nvars: int) -> tuple[np.ndarray, int]:
    """
    Compressed list of min/max pairs for each non-shared and
    non-passive variable.  For each non-shared and non-passive
    variable (as specified previously)

    TODO: support shared/non-passive variables
    """
    nvalues_min_max = nvars * 2 # nnodes
    min_max_data, ndata = _load_binary_data(file_obj, nvalues_min_max,
                                            data_fmt='float64')

    # (min, max) pairs for each variable
    min_max_data = min_max_data.reshape((nvars, 2))
    return min_max_data, ndata

def _read_string(file_obj: BinaryIO, n: int) -> tuple[str, int]:
    """
    The letter 'A' has an ASCII value of 65. The WORD
       written to the data file for the letter 'A' is then
       65. In fortran this could be done by doing the following:
    All character strings are null terminated
    (i.e. terminated by a zero value)
    """
    buffer = 20 * 4
    fmt = Struct('<20i')
    all_ints = []
    while 1:
        data = file_obj.read(buffer)
        ints = fmt.unpack(data)
        #print('ints =', ints)
        try:
            i0 = ints.index(0)
        except ValueError:
            i0 = -1

        if i0 == -1:
            n += buffer
            all_ints.extend(ints)
        else:
            n += 4 * i0 + 4  # we have a +4 to skip the null byte
            all_ints.extend(ints[:i0])  # we leave off the +1 to skip the null byte
            file_obj.seek(n)
            break

    chars = [chr(val) for val in all_ints]
    string = ''.join(chars)
    #print('string =', string)
    return string, n


def get_zones_set(zones_to_exclude: Optional[set[int]],
                  zones_to_include: Optional[set[int]],
                  ) -> tuple[Optional[set[int]],
                             Optional[set[int]]]:
    set_zones_to_exclude = None
    set_zones_to_include = None
    if zones_to_exclude is not None and zones_to_include is not None:
        raise RuntimeError()
    elif zones_to_include:
        set_zones_to_include = zones_to_exclude_to_set(zones_to_include)
    else:
        set_zones_to_exclude = zones_to_exclude_to_set(zones_to_exclude)
    return set_zones_to_exclude, set_zones_to_include

def get_save_zone_flag(log,
                       izone: int,
                       set_zones_to_exclude: Optional[set[int]],
                       set_zones_to_include: Optional[set[int]]) -> bool:
    if set_zones_to_exclude is not None:
        save_zone = True
        if izone in set_zones_to_exclude:
            save_zone = False
            log.warning(f'skipping izone={izone} by exclusion')
    elif set_zones_to_include is not None:
        save_zone = False
        if izone not in set_zones_to_include:
            save_zone = True
            log.warning(f'skipping izone={izone} by inclusion')
    else:
        raise RuntimeError((set_zones_to_exclude, set_zones_to_include))
    return save_zone

def zones_to_exclude_to_set(zones_to_exclude: Optional[list[int]]=None) -> set[int]:
    """
    Simplifies zone exclusion

        Parameters
    ----------
    zones_to_exclude : list[int]; default=None -> []
        0-based list of zones to exlcude

    Returns
    -------
    set_zones_to_exclude : set[int]
        0-based list of zones to exlcude

    """
    if zones_to_exclude is None:
        set_zones_to_exclude = set([])
    else:
        set_zones_to_exclude = set(zones_to_exclude)
    return set_zones_to_exclude

def show(file_obj: BinaryIO, n: int, types: str='ifs', endian: str='<'):
    """not safe from positional errors"""
    nold = file_obj.tell()
    nints = n // 4
    data = file_obj.read(4 * nints)
    strings, ints, floats = show_data(data, types=types, endian=endian)
    file_obj.seek(nold)
    return strings, ints, floats

def show_data(data: bytes, types: str='ifs', endian: str='<'):
    """
    Shows a data block as various types

    Parameters
    ----------
    data : bytes
        the binary string bytes
    types : str; default='ifs'
        i - int
        f - float
        s - string
        d - double (float64; 8 bytes)
        q - long long (int64; 8 bytes)

        l - long (int; 4 bytes)
        I - unsigned int (int; 4 bytes)
        L - unsigned long (int; 4 bytes)
        Q - unsigned long long (int; 8 bytes)
    endian : str; default=None -> auto determined somewhere else in the code
        the big/little endian {>, <}

    .. warning:: 's' is apparently not Python 3 friendly

    """
    return _write_data(sys.stdout, data, types=types, endian=endian)

def _write_data(f, data: bytes, types: str='ifs', endian: str='<'):
    """
    Useful function for seeing what's going on locally when debugging.

    Parameters
    ----------
    data : bytes
        the binary string bytes
    types : str; default='ifs'
        i - int
        f - float
        s - string
        d - double (float64; 8 bytes)
        q - long long (int64; 8 bytes)

        l - long (int; 4 bytes)
        I - unsigned int (int; 4 bytes)
        L - unsigned long (int; 4 bytes)
        Q - unsigned long long (int; 8 bytes)
        h/H - signed/unsigned short (16 bit int)
    endian : str; default=None -> auto determined somewhere else in the code
        the big/little endian {>, <}

    """
    n = len(data)
    nshorts = n // 2
    nints = n // 4
    ndoubles = n // 8
    strings = None
    ints = None
    floats = None
    longs = None

    assert endian is not None, endian
    f.write('\nndata = %s:\n' % n)
    for typei in types:
        assert typei in 'sifdq lIL hH', 'type=%r is invalid' % typei

    if 's' in types:
        strings = unpack('%s%is' % (endian, n), data)
        f.write("  strings = %s\n" % str(strings))
    if 'i' in types and nints > 0:
        ints = unpack('%s%ii' % (endian, nints), data)
        chrs = [chr(val) if 32 <= val <= 130 else val
                for val in ints]
        f.write("  ints    = %s\n" % str(ints))
        f.write("  chrs    = %s\n" % str(chrs))
    if 'f' in types and nints > 0:
        floats = unpack('%s%if' % (endian, nints), data)
        f.write("  floats  = %s\n" % str(floats))
    if 'd' in types and ndoubles > 0:
        doubles = unpack('%s%id' % (endian, ndoubles), data[:ndoubles*8])
        f.write("  doubles (float64) = %s\n" % str(doubles))

    if 'l' in types and nints > 0:
        longs = unpack('%s%il' % (endian, nints), data)
        f.write("  long  = %s\n" % str(longs))
    if 'I' in types and nints > 0:
        ints2 = unpack('%s%iI' % (endian, nints), data)
        f.write("  unsigned int = %s\n" % str(ints2))
    if 'L' in types and nints > 0:
        longs2 = unpack('%s%iL' % (endian, nints), data)
        f.write("  unsigned long = %s\n" % str(longs2))
    if 'q' in types and ndoubles > 0:
        longs = unpack('%s%iq' % (endian, ndoubles), data[:ndoubles*8])
        f.write("  long long (int64) = %s\n" % str(longs))

    if 'h' in types and nshorts > 0:
        signed_short = unpack('%s%ih' % (endian, nshorts), data)
        f.write("  signed short (int16) = %s\n" % str(signed_short))
    if 'H' in types and nshorts > 0:
        unsigned_short = unpack('%s%iH' % (endian, nshorts), data)
        f.write("  unsigned short (int16) = %s\n" % str(unsigned_short))
    f.write('\n')
    return strings, ints, floats

def show_ndata(file_obj: BinaryIO, n: int, types: str='ifs', endian: str='<'):
    return _write_ndata(file_obj, sys.stdout, n, types=types, endian=endian)

def _write_ndata(file_obj: BinaryIO, f, n: int, types: str='ifs', endian: str='<'):
    """
    Useful function for seeing what's going on locally when debugging.
    """
    nold = file_obj.tell()
    data = file_obj.read(n)
    file_obj.seek(nold)
    return _write_data(f, data, types=types, endian=endian)
