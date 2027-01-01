"""
Defines:
 - read_op2_geom(op2_filename=None, combine=True, subcases=None,
                 exclude_results=None, include_results=None,
                 validate=True, xref=True,
                 build_dataframe=False, skip_undefined_matrices=True,
                 mode='msc', log=None, debug=True, debug_file=None, encoding=None)
 - OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
   - OP2

"""
from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING

from pyNastran.op2v.geom.geom1 import GEOM1
from pyNastran.op2v.geom.geom2 import GEOM2
from pyNastran.op2v.geom.geom3 import GEOM3
from pyNastran.op2v.geom.geom4 import GEOM4

from pyNastran.op2v.geom.ept import EPT
from pyNastran.op2v.geom.mpt import MPT
from pyNastran.op2v.geom.edt import EDT
from pyNastran.op2v.geom.edom import EDOM
from pyNastran.op2v.geom.add_methods import OP2vAddMethods

from pyNastran.op2.tables.geom.dit import DIT
from pyNastran.op2.tables.geom.dynamics import DYNAMICS

from pyNastran.bdfv.bdf import BDF
from pyNastran.bdf.errors import DuplicateIDsError
from pyNastran.op2.op2 import (
    OP2, FatalError, SortCodeError, DeviceCodeError, FortranMarkerError,
)
from pyNastran.op2.op2_geom import (
    OP2GeomCommon as _OP2GeomCommon,
    OP2Geom as _OP2Geom,
    _read_op2_geom,
    bdf_to_op2_geom as _bdf_to_op2_geom,
    attach_op2_results_to_bdf as _attach_op2_results_to_bdf,
)
from pyNastran.utils import PathLike

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger


def read_op2_geom(op2_filename: Optional[PathLike]=None,
                  combine: bool=True,
                  subcases: Optional[list[int]]=None,
                  exclude_results: Optional[list[str]]=None,
                  include_results: Optional[list[str]]=None,
                  validate: bool=True, xref: bool=True,
                  build_dataframe: bool=False, skip_undefined_matrices: bool=True,
                  mode: str='msc', log: SimpleLogger=None, debug: bool=True,
                  debug_file: Optional[PathLike]=None,
                  encoding: Optional[str]=None,
                  stop_on_unparsed_geom_card: bool=False):
    """see ``pyNastran.op2.op2_geom.read_op2_geom``"""
    return _read_op2_geom(
        OP2Geom,
        op2_filename=op2_filename, combine=combine, subcases=subcases,
        exclude_results=exclude_results, include_results=include_results,
        validate=validate, xref=xref,
        build_dataframe=build_dataframe,
        skip_undefined_matrices=skip_undefined_matrices,
        mode=mode, log=log, debug=debug, debug_file=debug_file,
        encoding=encoding,
        stop_on_unparsed_geom_card=stop_on_unparsed_geom_card)


class OP2GeomCommon(_OP2GeomCommon):
    """interface for the vectorized OP2Geom class"""
    def _init_geom_readers(self) -> None:
        self.reader_geom2 = GEOM2(self)
        self.reader_geom1 = GEOM1(self)
        self.reader_geom3 = GEOM3(self)
        self.reader_geom4 = GEOM4(self)

        self.reader_ept = EPT(self)
        self.reader_mpt = MPT(self)
        self.reader_edt = EDT(self)    # aero/sets
        self.reader_edom = EDOM(self)  # optimization
        self.reader_contact = None
        self.reader_dit = DIT(self)
        self.reader_dynamic = DYNAMICS(self)
        self.reader_axic = None

    def _get_table_mapper(self):
        table_mapper = _OP2GeomCommon._get_table_mapper(self)
        # not yet enabled for op2v
        table_mapper.pop(b'VIEWTB', None)
        table_mapper.pop(b'EDOM', None)
        return table_mapper


class OP2Geom(BDF, OP2GeomCommon):
    """creates an interface for the OP2 and vectorized BDF classes"""
    _properties = _OP2Geom._properties

    def __init__(self, make_geom: bool=True,
                 debug: bool=False, log: Any=None,
                 debug_file: Optional[str]=None,
                 mode: str='msc', revision: str='',
                 idtype: str='int64', fdtype: str='float64'):
        """see ``pyNastran.op2.op2_geom.OP2Geom``"""
        BDF.__init__(self, debug=debug, log=log, idtype=idtype, fdtype=fdtype)
        # the shared DIT/DYNAMICS readers add pyNastran.bdf objects
        self._add_methods = OP2vAddMethods(self)
        OP2GeomCommon.__init__(self, make_geom=make_geom,
                               debug=debug, log=log, debug_file=debug_file,
                               mode=mode, revision=revision)

    def read_h5(self, h5_filename: PathLike, combine=None):
        """TODO: should support geometry"""
        from pyNastran.op2v.op2_interface.h5_pytables.h5_results import read_h5_geometry_result
        read_h5_geometry_result(self, h5_filename, root_path='/')

    def read_op2(self, op2_filename: Optional[PathLike]=None, combine: bool=True,
                 build_dataframe: Optional[bool]=False,
                 skip_undefined_matrices: bool=False,
                 encoding: Optional[str]=None):
        """see ``OP2.read_op2``"""
        idtype = getattr(self, 'idtype', 'int64')
        fdtype = getattr(self, 'fdtype', 'float64')
        OP2.read_op2(self, op2_filename=op2_filename, combine=combine,
                     build_dataframe=build_dataframe,
                     skip_undefined_matrices=skip_undefined_matrices,
                     encoding=encoding)
        # the op2 reader deletes idtype/fdtype
        self.idtype = idtype
        self.fdtype = fdtype
        # some readers use card.add(...) (pending) and others use
        # card._save(...) (parsed), so parse the pending cards
        self.parse_cards()
        #if len(self.grid.node_id) == 0:
            #self.gpdt_to_nodes()

    def __getstate__(self):
        """clears out a few variables in order to pickle the object"""
        raise NotImplementedError()

    def export_hdf5_file(self, hdf5_file, exporter=None):
        """see ``pyNastran.op2.op2_geom.OP2Geom.export_hdf5_file``"""
        OP2GeomCommon.export_hdf5_file(self, hdf5_file)
        BDF.export_hdf5_file(self, hdf5_file)


def bdf_to_op2_geom(model: BDF, validate: bool=True) -> OP2Geom:
    """converts a BDF() -> OP2Geom()"""
    return _bdf_to_op2_geom(model, validate=validate, op2_geom_cls=OP2Geom)


def attach_op2_results_to_bdf(bdf_model: BDF, op2_model: Optional[OP2]=None,
                              validate: bool=True) -> OP2Geom:
    """We're up-converting a BDF and an OP2 result into an OP2Geom object."""
    return _attach_op2_results_to_bdf(
        bdf_model, op2_model=op2_model, validate=validate, op2_geom_cls=OP2Geom)
