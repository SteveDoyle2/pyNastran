"""
Various numpy dependent mathematical functions are defined in this file.
This includes:
 - c = cross2d(a, b)
 - row_col_pairs = unique2d(array)
 - row_col_pairs, optional_index, optional_inverse = unique_rows(
       return_index=False, return_inverse=False):
 - augmented_identity(A)
 - complex_array = real_imag_to_complex(real, imag)

"""
from typing import Optional
import numpy as np
from pyNastran.utils.mathematics import get_abs_max

#ver = np.lib.NumpyVersion(np.__version__)
#if ver < '1.13.0':


def hstack_unique(list_of_arrays: list[np.ndarray],
                  unique: bool=True,
                  ) -> np.ndarray:
    """
    Stacks an arrays

    list_of_arrays = [
        [1, 2, 3], [4, 5, 6, 7, 3],
    ]
    stacked = [1, 2, 3, 4, 5, 6, 7, 3]
    unique_stacked = [1, 2, 3, 4, 5, 6, 7]
    """
    myarray = hstack_lists(list_of_arrays, unique_sort=False)
    if unique:
        myarray = np.unique(myarray)
    return myarray

#def hstack_unique_sort(list_of_arrays: list[np.ndarray],
                       #unique: bool=True,
                       #sort: bool=True,
                       #) -> np.ndarray:
    #myarray = hstack_lists(list_of_arrays)
    #if unique and sort:
        #myarray = np.unique(myarray)
    #elif sort:
        #myarray = myarray.copy()
        #myarray.sort()
    #else:
        #raise RuntimeError(f'cannot unique without sorting; unique={unique} sort={sort}')
    #return myarray


def hstack_lists(list_of_arrays: list[np.ndarray],
                 unique_sort: bool=False) -> np.ndarray:
    """
    Stacks an array

    list_of_arrays = [
        [1, 2, 3], [4, 5, 6, 7, 3],
    ]
    stacked = [1, 2, 3, 4, 5, 6, 7, 3]
    """
    if len(list_of_arrays) == 1:
        array = list_of_arrays[0]
    else:
        array = np.hstack(list_of_arrays)
    if unique_sort:
        array = np.unique(array)
    return array


def vstack_lists(list_of_arrays: list[np.ndarray]) -> np.ndarray:
    """
    Stacks an array

    list_of_arrays = [
        [
            [1, 2, 3],
        ],
        [
            [1, 2, 3],
            [1, 2, 3],
        ]
    ]
    stacked = [
        [1, 2, 3],
        [1, 2, 3],
        [1, 2, 3],
    ]

    """
    if len(list_of_arrays) == 1:
        array = list_of_arrays[0]
    else:
        array = np.vstack(list_of_arrays)
    return array


def pivot_table(data, rows, cols, shape: int=0) -> tuple[np.ndarray, np.ndarray]:
    """
    A pivot table is a useful tool to make "square" and slicable data from
    data that is not square.  A PCOMP may have 10 layers for all elements
    but one, so a pivot table is a great choice here to find the max layer
    thickness.

    PCOMP: rows=element_ids, cols=layer

    Parameters
    ----------
    data : (nx*ny,), (nx,ny), (nx,ny,nz) float array
       the data to pivot
    shape: int; default=0 -> guess
       adds a check on the shape of the input data

    Returns
    -------
    pivot_data : float array
        adds one dimension to the output; sticks nan in the
        blank areas.
        (nx*ny, )       -> (nx, ny)
        (nx*ny, nz)     -> (nx, ny, nz)
        (nw, nx*ny, nz) -> (nw, nx, ny, nz)
        Some examples:
        (ntimes, nelements*nlayers, nheaders) -> (ntimes, nelements, nlayers, nheaders)

    Example
    -------
    data = [1, 2, 3, 4, 5, 6, 7]
    rows = [1, 1, 1, 2, 2, 3, 4]
    cols = [1, 2, 3, 1, 2, 1, 1]
    pivot_data = [
        [1,   2,   3],
        [4,   5, nan],
        [6, nan, nan],
        [7, nan, nan]
    ]
    rows_new = [1, 2, 3, 4]
    """
    ncount = len(rows)
    icount = np.arange(ncount)
    assert len(data.shape) in [1, 2, 3], data.shape
    nresults = data.shape[-1]

    rows_new, row_pos_new = np.unique(rows, return_inverse=True)
    cols_new, col_pos_new = np.unique(cols, return_inverse=True)
    nrows = len(rows_new)
    ncols = len(cols_new)
    # assert data.size <= (nrows * ncols * nresults), f'size={data.size} nrows={nrows} ncols={ncols} nresults={nresults}'

    nshape = len(data.shape)
    if shape != 0:
        assert nshape == shape, f'data.shape={data.shape} -> nshape={nshape}; expected={shape}'
    if nshape == 3:
        ntimes = data.shape[0]
        shape2 = (ntimes, nrows, ncols, nresults)
    elif nshape == 2:
        shape2 = (nrows, ncols, nresults)
    elif nshape == 1:
        shape2 = (nrows, ncols)
    else:  # pragma: no cover
        raise RuntimeError(nshape)

    pivot_tablei = np.full((nrows, ncols), -1, dtype='int32')
    pivot_tablei[row_pos_new, col_pos_new] = icount
    #print(pivot_tablei)

    ipivot_row, ipivot_col = np.where(pivot_tablei != -1)
    default_val = np.nan if data.dtype.name not in {'int32', 'int64'} else -1
    data2 = np.full(shape2, default_val, dtype=data.dtype)

    # np.where returns (row, col) in sorted order, so look up which input
    # row goes there; the input isn't necessarily sorted (e.g., a CQUAD4
    # PCOMP with plies written as 1, 2, 4, 3)
    idata = pivot_tablei[ipivot_row, ipivot_col]
    if nshape == 3:
        data2[:, ipivot_row, ipivot_col, :] = data[:, idata, :]
    elif nshape == 2:
        data2[ipivot_row, ipivot_col, :] = data[idata, :]
    elif nshape == 1:
        data2[ipivot_row, ipivot_col] = data[idata]
    else:  # pragma: no cover
        raise NotImplementedError(nshape)
    return data2, rows_new


def unique2d(a: np.ndarray, return_index=False):
    """
    Gets the unique pairs in a 2D vector where the pairs are defined:
    (column 0, column 1).

    Parameters
    ----------
    a : (n,2) ndarray
        the input data

    Returns
    -------
    u : (m,2)
        the unique values in a

    .. note:: this is intended to be used to find unique rows of
              element-id/property-id or property-id/material-id pairs
    .. note:: it works by finding the unique complex numbers and doesn't
              extend well to a 3 column pair
    """
    x, y = a.T
    b = x + y*1.0j
    idx = np.unique(b, return_index=True)[1]
    if return_index:
        return a[idx], idx
    return a[idx]

#def unique_rows(data):
    #"""
    #finds the unique rows of a numpy array
    #"""
    #uniq = unique(data.view(data.dtype.descr * data.shape[1]))
    #return uniq.view(data.dtype).reshape(-1, data.shape[1])


def duplicates(ids: np.ndarray) -> np.ndarray:
    """finds the duplicate ids"""
    counts = np.bincount(ids)
    return np.where(counts > 1)[0]


def is_monotonic(int_array: np.ndarray,
                 is_strict: bool=False,
                 ) -> bool:
    """is the array monotonic?"""
    diff = np.diff(int_array, n=1)
    if is_strict:
        out = np.all(diff > 0)
    else:
        out = np.all(diff >= 0)
    return out


def unique_rows(A: np.ndarray, return_index=False, return_inverse=False):
    """
    Similar to MATLAB's unique(A, 'rows'), this returns B, I, J
    where B is the unique rows of A and I and J satisfy
    A = B[J,:] and B = A[I,:]

    Returns
    -------
    I : ndarray
        the index array;
        returns if return_index=True
    J : ndarray
        the inverse array;
        returns if return_inverse=True

    Example (not tested)
    --------------------
    >>> B       = unique_rows(A, return_index=False, return_inverse=False)
    >>> B, I    = unique_rows(A, return_index=True,  return_inverse=False)
    >>> B, J    = unique_rows(A, return_index=False, return_inverse=True)
    >>> B, I, J = unique_rows(A, return_index=True,  return_inverse=True)

    per https://github.com/numpy/numpy/issues/2871
    """
    A = np.require(A, requirements='C')
    assert A.ndim == 2, 'array must be 2D; shape=%s' % str(A.shape)

    B = np.unique(A.view([('', A.dtype)] * A.shape[1]),
                  return_index=return_index,
                  return_inverse=return_inverse)

    if return_index or return_inverse:
        return (B[0].view(A.dtype).reshape((-1, A.shape[1]), order='C'),) \
            + B[1:]
    else:
        return B.view(A.dtype).reshape((-1, A.shape[1]), order='C')


def real_imag_to_complex(real: np.ndarray, imag: np.ndarray) -> np.ndarray:
    """
    Combines real and imaginary arrays into a complex array.

    Parameters
    ----------
    real / imag : np.ndarray
        the real/imaginary parts (broadcastable shapes)

    Returns
    -------
    complex_array : np.ndarray
        complex64 for float32 input; complex128 for float64 input

    Notes
    -----
    Don't use ``real + 1j * imag``.  ``1j * imag`` evaluates ``0 * imag``
    for the real part, so an ``inf`` in ``imag`` gives ``0 * inf = nan``.
    That silently corrupts the real part, or raises FloatingPointError
    when ``np.seterr(all='raise')`` is active (many test modules set it at
    import, so the failure depends on test order).
    """
    real = np.asarray(real)
    imag = np.asarray(imag)
    dtype = np.result_type(real.dtype, imag.dtype, np.complex64)
    complex_array = np.empty(np.broadcast_shapes(real.shape, imag.shape), dtype=dtype)
    complex_array.real = real
    complex_array.imag = imag
    return complex_array


def cross2d(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Interface to np.cross for 2d matrices

    [cx0, cy0, cz0] = [ax0, ay0, az0]   [bx0, by0, bz0]
    |cx1, cy1, cz1| = |ax1, ay1, az1| x |bx1, by1, bz1|
    |cx2, cy2, cz2| = |ax2, ay2, az2|   |bx2, by2, bz2|
    [cx3, cy3, cz3] = [ax3, ay3, az3]   [bx3, by3, bz3]
    """
    # axisa=-1, axisb=-1, axisc=-1,
    return np.cross(a, b, axis=1)


def augmented_identity(nx: int, ny: int) -> np.ndarray:
    """
    Creates an Identity Matrix augmented with zeros.
    The location of the extra zeros depends on nx/ny.

    .. code-block:: python

       [ 1, 0, 0, 0 ]
       [ 0, 1, 0, 0 ]
       [ 0, 0, 1, 0 ]

    """
    eye = np.eye(max(nx, ny), dtype='float64')
    return eye[:nx, :ny]


def perpendicular_vector(v: np.ndarray) -> np.ndarray:
    """
    Finds an arbitrary perpendicular vector to *v*.

    Parameters
    -----------
    v : (3, ) float ndarray
        Vector

    Returns
    --------
    u : (3, ) float ndarray
        Perpendicular vector

    """
    # for two vectors (x, y, z) and (a, b, c) to be perpendicular,
    # the following equation has to be fulfilled
    #     xyz dot abc = 0
    #     0 = ax + by + cz = 0

    # x = y = z = 0 is not an acceptable solution
    if v[0] == v[1] == v[2] == 0.:
        raise ValueError('zero-vector')

    # If one dimension is zero, this can be solved by setting that to
    # non-zero and the others to zero. Example: (4, 2, 0) lies in the
    # x-y-Plane, so (0, 0, 1) is orthogonal to the plane.
    if v[0] == 0:
        return np.array([1., 0., 0.])
    if v[1] == 0:
        return np.array([0., 1., 0.])
    if v[2] == 0:
        return np.array([0., 0., 1.])

    # arbitrarily set a = b = 1
    # then the equation simplifies to
    #     c = -(x + y)/z
    return np.array([1., 1., -1.0 * (v[0] + v[1]) / v[2]])


def perpendicular_vector2d(v_array: np.ndarray) -> np.ndarray:
    """
    Finds an array of arbitrary perpendicular vector to *v_array*.

    Parameters
    -----------
    v_array : (3, ) or (n, 3) float ndarray
        Vector

    Returns
    --------
    v_array : (n, 3) float ndarray
        Perpendicular vector

    """
    v = np.atleast_2d(v_array)
    # for two vectors (x, y, z) and (a, b, c) to be perpendicular,
    # the following equation has to be fulfilled
    #     xyz dot abc = 0
    #     0 = ax + by + cz = 0

    # x = y = z = 0 is not an acceptable solution
    v1 = v[:, 0]
    v2 = v[:, 1]
    v3 = v[:, 2]

    v1_equals_0 = v1 == 0.
    v2_equals_0 = v2 == 0.
    v3_equals_0 = v3 == 0.
    ibad = np.where(v1_equals_0 & v2_equals_0 & v3_equals_0)[0]
    if ibad.size:
        raise ValueError('zero-vector')

    vout = np.full(v.shape, np.nan, dtype=None, order='C')
    # If one dimension is zero, this can be solved by setting that to
    # non-zero and the others to zero. Example: (4, 2, 0) lies in the
    # x-y-Plane, so (0, 0, 1) is orthogonal to the plane.
    iv1 = np.where(v1_equals_0)[0]
    iv2 = np.where(v2_equals_0)[0]
    iv3 = np.where(v3_equals_0)[0]
    if iv1.size:
        vout[iv1] = [1., 0., 0.]
    if iv2.size:
        vout[iv2] = [0., 1., 0.]
    if iv3.size:
        vout[iv3] = [0., 0., 1.]

    all_true = v1_equals_0 | v2_equals_0 | v3_equals_0
    #print('iv1 =', iv1)
    #print('iv2 =', iv2)
    #print('iv3 =', iv3)
    #print('all_true =', all_true)
    if np.all(all_true):
        return vout
    is_3d = np.where(~all_true)[0]
    #print('----------')
    #print('is_3d =', is_3d)
    #print(vout)

    # arbitrarily set a = b = 1
    # then the equation simplifies to
    #     c = -(x + y)/z
    vout[is_3d, :2] = 1.
    vout[is_3d, 2] = -1. * (v[is_3d, 0] + v[is_3d, 1]) / v[is_3d, 2]
    return vout


def hypot_norm(x: np.ndarray, axis: int) -> np.ndarray:
    """
    Euclidean (2-) norm along an axis that never squares the values.

    Parameters
    ----------
    x : np.ndarray
        real or complex values (e.g., (n, 3) translations)
    axis : int
        the axis to reduce (e.g., 1 for the xyz components)

    Returns
    -------
    xnorm : np.ndarray
        the norm; float32 for float32/complex64 input

    Notes
    -----
    ``np.linalg.norm`` computes sqrt(sum(x**2)).  For float32 results, x**2
    underflows when |x| < ~1e-19 (see models/elements/loadstep_elements.op2),
    which raises under ``np.seterr(all='raise')`` and otherwise flushes small
    norms to 0.  ``np.hypot.reduce`` avoids the squares, so there's no need to
    upcast to float64.  It's about as fast as ``np.linalg.norm``.
    ``np.abs`` of a complex value is also a hypot, so complex64 stays safe.
    An empty ``axis`` raises a ValueError (hypot has no identity).

    hypot(nan, tiny) sets a spurious underflow flag (numpy 2.5, float32) even
    though the result (nan) is right, and a ~1e-38 result rounds to a
    subnormal.  hypot never loses a value to underflow, so it's ignored.
    """
    if np.iscomplexobj(x):
        x = np.abs(x)
    with np.errstate(under='ignore'):
        xnorm = np.hypot.reduce(x, axis=axis)
    return xnorm


def hypot_nanstd(x: np.ndarray, axis: Optional[int]=None) -> np.ndarray:
    """
    Population standard deviation (ddof=0) ignoring nans, like
    ``np.nanstd``, but without squaring the deviations.

    Parameters
    ----------
    x : np.ndarray
        the values
    axis : int; default=None
        the axis to reduce; None reduces all the values

    Returns
    -------
    std : np.ndarray
        same dtype as x (float32 stays float32); nan for an all-nan slice

    Notes
    -----
    ``np.nanstd`` squares the deviations from the mean, which underflows for
    float32 deviations below ~1e-19 and raises under ``np.seterr(all='raise')``.
    std = hypot(dev_1, ..., dev_n) / sqrt(n) has no squares, so no upcast
    to float64 is needed.  The mean and the final division can round a ~1e-38
    value to a subnormal, which is a correct result, so that underflow
    is ignored (see ``hypot_norm`` for the nan/hypot underflow flag).
    """
    if axis is None:
        x = x.ravel()
        axis = 0
    is_nan = np.isnan(x)
    nvalid = (~is_nan).sum(axis=axis, keepdims=True).astype(x.dtype)
    with np.errstate(under='ignore', invalid='ignore', divide='ignore'):
        x0 = np.where(is_nan, 0., x)
        mean = x0.sum(axis=axis, keepdims=True) / nvalid
        dev = np.where(is_nan, 0., x - mean)
        std = np.hypot.reduce(dev, axis=axis, keepdims=True) / np.sqrt(nvalid)
    return np.squeeze(std, axis=axis)

#def underflow_norm(x: np.ndarray,
                   #ord=None, axis=None,
                   #keepdims: bool=False) -> np.ndarray:
    #"""see numpy.linalg.norm"""
    #try:
        #normi = np.linalg.norm(x, axis=axis)
    #except FloatingPointError:
        ## the dreaded underflow
        #if x.dtype == np.float32:
            #x = x.astype('float64')
            #normi = np.linalg.norm(x, axis=axis)
        #else:  # pragma: no cover
            ## the next step would be to nan the min=max depending on the axis
            #raise
    #return normi


def abs_min_max(x: np.ndarray, axis: int) -> np.ndarray:
    max_values = np.amax(x, axis=axis)
    min_values = np.amin(x, axis=axis)
    y = get_abs_max(min_values, max_values, dtype=x.dtype)
    return y


def abs_nan_min_max(x: np.ndarray, axis: int) -> np.ndarray:
    if x.ndim == 2 and axis == 1 and x.shape[1] == 1:
        # hack to prevent:
        #   RuntimeWarning: All-NaN slice encountered
        # happens when the shape is (N, 1), so min=max=y and we can return out
        y = x[:, 0]
    else:
        max_values = np.nanmax(x, axis=axis)
        min_values = np.nanmin(x, axis=axis)
        y = get_abs_max(min_values, max_values, dtype=x.dtype)
    return y


class ElementRowMap:
    """
    Maps ids (e.g., element ids) to their rows in an array that may not be
    sorted by id (e.g., a GUI whose cells are grouped by element type).

    Use ``get_rows`` so a plain sorted id array keeps working.

    Attributes
    ----------
    element_id : (n,) int np.ndarray
        the ids in row order
    isort : (n,) int np.ndarray | None
        the argsort of element_id; None if element_id is already sorted
    """
    def __init__(self, element_id: np.ndarray):
        element_id = np.asarray(element_id)
        self.element_id = element_id
        is_sorted = len(element_id) < 2 or bool(np.all(element_id[1:] > element_id[:-1]))
        self.isort = None if is_sorted else np.argsort(element_id, kind='stable')

    def __len__(self) -> int:
        return len(self.element_id)

    def rows(self, ids: np.ndarray) -> np.ndarray:
        """
        Gets the row of each id.

        Returns
        -------
        rows : (nid,) int np.ndarray
            ids past the largest id are len(self), like np.searchsorted

        Notes
        -----
        Like np.searchsorted, ids that aren't in element_id (but are in
        range) aren't detected; check element_id[rows] == ids if needed.
        """
        if self.isort is None:
            return np.searchsorted(self.element_id, ids)
        n = len(self.element_id)
        i = np.searchsorted(self.element_id, ids, sorter=self.isort)
        rows = np.full(len(i), n, dtype=self.isort.dtype)
        is_valid = i < n
        rows[is_valid] = self.isort[i[is_valid]]
        return rows


def get_rows(element_id: np.ndarray, ids: np.ndarray,
             element_rows: Optional[ElementRowMap]=None) -> np.ndarray:
    """
    Gets the row of each id in element_id.

    Parameters
    ----------
    element_id : (n,) int np.ndarray
        the ids in row order; must be sorted if element_rows is None
    ids : (nid,) int np.ndarray
        the ids to find
    element_rows : ElementRowMap; default=None
        the map for an unsorted element_id (built once per model);
        None -> np.searchsorted(element_id, ids)
    """
    if element_rows is None:
        return np.searchsorted(element_id, ids)
    assert len(element_rows) == len(element_id), (len(element_rows), len(element_id))
    return element_rows.rows(ids)
