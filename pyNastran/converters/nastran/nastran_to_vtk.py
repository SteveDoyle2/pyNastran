"""exports Nastran geometry/results to *.vtu/*.vtk"""
from __future__ import annotations
import os
from typing import Optional, TYPE_CHECKING

import pyNastran
from pyNastran.utils import PathLike, set_log_level
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
from pyNastran.gui.testing_methods import FakeGUIMethods
from pyNastran.gui.utils.vtk.vtk_export import get_results_ugrid, write_vtk_ugrid
from pyNastran.converters.nastran.gui.nastran_io import NastranIO
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.bdf.bdf import BDF
    from pyNastran.op2.op2_geom import OP2


class NastranGUI(FakeGUIMethods):
    def __init__(self, inputs=None):
        FakeGUIMethods.__init__(self, inputs=inputs)
        self.nastran_io = NastranIO(self)
        self.build_fmts(['nastran'], stop_on_failure=True)

    def load_nastran_geometry(self, *args, **kwargs):
        return self.nastran_io.load_nastran_geometry(*args, **kwargs)

    def load_nastran_results(self, *args, **kwargs):
        return self.nastran_io.load_nastran_results(*args, **kwargs)


def nastran_to_vtk(bdf_filename: PathLike | BDF,
                   op2_filename: Optional[PathLike | OP2],
                   vtu_filename: PathLike,
                   log_level: str='error',
                   compression_level: int=5) -> vtkUnstructuredGrid:
    """
    Converts a Natsran geometry/results to vtk *.vtu

    Parameters
    ----------
    bdf_filename: str, BDF, OP2Geom
        the geometry
    op2_filename: str, OP2, OP2Geom
        the results; can be '' for no op2
    vtu_filename : str
        the vtk output filename; expected to be a:
         - *.vtu file (preferred; xml file)
         - *.vtk file (binary legacy format)
    log_level : str; default='warning'
        'debug', 'info', 'warning', 'error'
    compression_level : int; default=5
        applies only to vtu
        LZMA compression level (0-9)
        5 is balanced performance and used by Paraview

    Returns
    -------
    vtk_ugrid : vtkUnstructuredGrid
        the unstructured grid object and all the results

    Examples
    --------
    bdf_filename = 'fem.bdf'
    op2_filename = 'fem.op2'
    vtk_filename = 'fem.vtu'

    bdf_model = read_bdf(bdf_filename)
    op2_model = read_op2(op2_filename)
    model = read_op2_geom(op2_filename)

    nastran_to_vtk(bdf_model, op2_model, vtk_filename)
    nastran_to_vtk(bdf_filename, op2_filename, vtk_filename)
    nastran_to_vtk(model, model, vtk_filename)

    Note
    ----
    Kind of a hack, but it will always work assuming the GUI works

    Legacy - use *.vtk
    It’s a serial formats that are easy to read and write either
    by hand or programmatically.

    XML - use *.vtu (preferred)
    More flexible but more complex than the legacy file format, it
    supports random access, parallel I/O, and portable data compression
    and are preferred to the serial VTK file formats whenever possible.

    VTKHDF - not supported
    This is a file format using the same concepts as the XML formats
    described above but relying on HDF5 for actual storage. It is
    simpler than the XML. It provides good I/O performance as well as
    robust and flexible parallel I/O capabilities and may to replace
    others file formats once it will be complete. It can be read/written
    using either hdf5 directly or the vtkhdf implementation in VTK.

    """
    filename = str(vtu_filename).lower()
    assert filename.endswith(('.vtu', '.vtk')), vtu_filename

    gui = NastranGUI()
    gui.create_secondary_actors = False

    log = gui.log
    set_log_level(log, log_level)

    gui.load_nastran_geometry(bdf_filename)
    if gui.grid is None:
        raise RuntimeError('vtk_ugrid is None')

    if op2_filename:
        gui.load_nastran_results(op2_filename)

    vtk_ugrid = get_results_ugrid(gui)
    write_vtk_ugrid(vtk_ugrid, vtu_filename, compression_level=compression_level)
    return vtk_ugrid


def main() -> None:  # pragma: no cover
    PKG_PATH = pyNastran.__path__[0]
    MODEL_PATH = os.path.join(PKG_PATH, '..', 'models')

    bdf_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.bdf')
    op2_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.op2')
    vtk_filename = os.path.join(MODEL_PATH, 'elements', 'static_elements.vtu')
    nastran_to_vtk(bdf_filename, op2_filename, vtk_filename)

    op2_filename = os.path.join(MODEL_PATH, 'elements', 'modes_elements.op2')
    vtk_filename = os.path.join(MODEL_PATH, 'elements', 'modes_elements.vtu')
    nastran_to_vtk(op2_filename, op2_filename, vtk_filename)


if __name__ == '__main__':  # pragma: no cover
    main()
    print("done")
