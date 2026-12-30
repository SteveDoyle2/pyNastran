"""defines functions found in VTK that are overwritten for various reasons"""
import sys
import numpy as np

from pyNastran.gui.vtk_common_core import (
    vtkIdTypeArray, vtkTypeInt32Array, vtkVersion, VTK_VERSION as vtk_version)
from pyNastran.gui.vtk_interface import vtkCellArray
from pyNastran.gui.vtk_util import (
    create_vtk_array, get_numpy_array_type,
    get_vtk_array_type, numpy_to_vtkIdTypeArray, # numpy_to_vtk,
)


IS_TESTING = 'test' in sys.argv[0]
_VTK_VERSION = vtkVersion.GetVTKVersion()
VTK_VERSION_SPLIT = [int(val) for val in _VTK_VERSION.split('.')]
_VTK_ERROR_MESSAGE = f'VTK version={vtk_version!r} is not supported (use 9.4<=vtk<=9.7)'
if VTK_VERSION_SPLIT[0] == 9:
    if not(4 <= VTK_VERSION_SPLIT[1] <= 7):
        raise NotImplementedError(_VTK_ERROR_MESSAGE)
else:  # pragma: no cover
    raise NotImplementedError(_VTK_ERROR_MESSAGE)

_USE_LEGACY_CELL_TYPES = tuple(VTK_VERSION_SPLIT[:2]) < (9, 6)
_INT32_MAX = np.iinfo(np.int32).max


def create_vtk_cell_array(offsets: np.ndarray,
                          connectivity: np.ndarray) -> vtkCellArray:
    """Build a ``vtkCellArray`` from modern ``(offsets, connectivity)`` arrays.

    Uses 32-bit storage (``vtkTypeInt32Array``, half the RAM of 64-bit
    ``vtkIdTypeArray``) whenever all offsets and point indices fit in signed
    32-bit integers, and falls back to 64-bit ``vtkIdTypeArray`` otherwise.
    Compatible with VTK 9.0+ (including 9.4-latest).
    """
    offsets = np.ascontiguousarray(offsets).ravel()
    connectivity = np.ascontiguousarray(connectivity).ravel()
    if connectivity.dtype.itemsize <= 4 and np.issubdtype(connectivity.dtype, np.signedinteger):
        conn_fits_32 = True
    else:
        conn_fits_32 = (len(connectivity) == 0 or int(connectivity.max()) <= _INT32_MAX)

    use_32bit = (
        len(connectivity) <= _INT32_MAX
        and (len(offsets) == 0 or int(offsets[-1]) <= _INT32_MAX)
        and conn_fits_32
    )
    if use_32bit:
        int32_vtk_type = vtkTypeInt32Array().GetDataType()
        vtk_offsets = numpy_to_vtk(
            np.asarray(offsets, dtype=np.int32), deep=1, array_type=int32_vtk_type)
        vtk_conn = numpy_to_vtk(
            np.asarray(connectivity, dtype=np.int32), deep=1, array_type=int32_vtk_type)
    else:
        vtk_offsets = numpy_to_vtk_idtype(offsets, deep=1)
        vtk_conn = numpy_to_vtk_idtype(connectivity, deep=1)

    vtk_cells = vtkCellArray()
    vtk_cells.SetData(vtk_offsets, vtk_conn)
    return vtk_cells


def get_cell_types_array(ugrid):
    """Return the VTK cell-types array for a ``vtkUnstructuredGrid``.

    VTK >= 9.6 deprecated ``GetCellTypesArray()`` in favor of 0-arg
    ``GetCellTypes()``; VTK 9.4-9.5 requires ``GetCellTypesArray()``.
    """
    if _USE_LEGACY_CELL_TYPES:
        return ugrid.GetCellTypesArray()
    return ugrid.GetCellTypes()


def numpy_to_vtk_idtype(ids: np.ndarray, deep: int=1) -> vtkIdTypeArray:
    #self.selection_node.GetProperties().Set(vtkSelectionNode.INVERSE(), 1)
    dtype = get_numpy_idtype_for_vtk()
    ids = np.asarray(ids, dtype=dtype)
    # deep=1 by default: callers pass the returned vtkIdTypeArray directly into
    # VTK C++ setters (SetData / SetSelectionList) without retaining the numpy
    # buffer, so deep=0 leaves VTK pointing at freed memory (use-after-free).
    vtk_ids = numpy_to_vtkIdTypeArray(ids, deep=deep)
    return vtk_ids

def get_numpy_idtype_for_vtk() -> str:
    """This gets the numpy dtype that we need to use to make vtk not crash"""
    isize = vtkIdTypeArray().GetDataTypeSize()
    if isize == 4:
        dtype = 'int32' # TODO: can we include endian?
    elif isize == 8:
        dtype = 'int64'
    else:  # pragma: no cover
        msg = 'isize=%s' % str(isize)
        raise NotImplementedError(msg)
    return dtype


def numpy_to_vtk(num_array: np.ndarray,
                 deep: int=0,
                 array_type=None):  # pragma: no cover
    """Converts a contiguous real numpy Array to a VTK array object.

    This function only works for real arrays that are contiguous.
    Complex arrays are NOT handled.  It also works for multi-component
    arrays.  However, only 1, and 2 dimensional arrays are supported.
    This function is very efficient, so large arrays should not be a
    problem.

    If the second argument is set to 1, the array is deep-copied from
    from numpy. This is not as efficient as the default behavior
    (shallow copy) and uses more memory but detaches the two arrays
    such that the numpy array can be released.

    WARNING: You must maintain a reference to the passed numpy array, if
    the numpy data is gc'd and VTK will point to garbage which will in
    the best case give you a segfault.

    Parameters
    ----------
    - num_array :  a contiguous 1D or 2D, real numpy array.

    Notes
    -----
    This was pulled from VTK and modified to eliminate numpy 1.14 warnings.
    VTK uses a BSD license, so it's OK to do that.

    #vtk_typecode = int64 3
    #vtk_typecode = int64 12
    #vtk_typecode = int64 16
    #vtk_typecode = float32 10
    #vtk_typecode = float64 11
    """
    z = np.asarray(num_array)
    if not z.flags.contiguous:
        z = np.ascontiguousarray(z)

    shape = z.shape
    assert z.flags.contiguous, 'Only contiguous arrays are supported.'
    assert len(shape) < 3, \
           "Only arrays of dimensionality 2 or lower are allowed!"
    assert not np.issubdtype(z.dtype, np.complexfloating), \
           "Complex numpy arrays cannot be converted to vtk arrays."\
           "Use real() or imag() to get a component of the array before"\
           " passing it to vtk."

    # First create an array of the right type by using the typecode.
    if array_type:
        vtk_typecode = array_type
    else:
        vtk_typecode = get_vtk_array_type(z.dtype)
    result_array = create_vtk_array(vtk_typecode)

    # Fixup shape in case its empty or scalar.
    try:
        test_var = shape[0]
    except Exception:
        shape = (0,)

    # Find the shape and set number of components.
    if len(shape) == 1:
        result_array.SetNumberOfComponents(1)
    else:
        result_array.SetNumberOfComponents(shape[1])

    result_array.SetNumberOfTuples(shape[0])

    # Ravel the array appropriately.
    arr_dtype = get_numpy_array_type(vtk_typecode)
    if np.issubdtype(z.dtype, arr_dtype) or \
       z.dtype == np.dtype(arr_dtype):
        z_flat = np.ravel(z)
    else:
        z_flat = np.ravel(z).astype(arr_dtype)
        # z_flat is now a standalone object with no references from the caller.
        # As such, it will drop out of this scope and cause memory issues if we
        # do not deep copy its data.
        deep = 1

    # Point the VTK array to the numpy data.  The last argument (1)
    # tells the array not to deallocate.
    result_array.SetVoidArray(z_flat, len(z_flat), 1)
    if deep:
        copy = result_array.NewInstance()
        copy.DeepCopy(result_array)
        result_array = copy
    else:
        result_array._numpy_reference = z
    return result_array

#vtk.util.numpy_support.numpy_to_vtk = numpy_to_vtk
