"""Matrix decoder for Nastran GINO column-string matrices."""
from __future__ import annotations

from typing import TYPE_CHECKING
import numpy as np

if TYPE_CHECKING:
    from pyNastran.op2.fast.core import FastOP2
    from pyNastran.op2.result_objects.matrix import Matrix


def is_matrix(op2: "FastOP2", name: str) -> bool:
    """Returns True if block `name` has a GINO column-string matrix trailer."""
    if name not in op2.blocks:
        return False
    from pyNastran.op2.fast.tables import TABLE_DISPATCHERS
    if name in TABLE_DISPATCHERS:
        return False
    tr = op2.blocks[name].trailer
    if len(tr) < 5:
        return False
    _matnum, ncols, mrows, form, tout = tr[:5]
    return ncols > 0 and mrows > 0 and form in (1, 2, 6, 9) and tout in (1, 2, 3, 4)


def read_matrix(op2: "FastOP2", name: str, symmetrize: bool = True) -> np.ndarray:
    """Reads a Nastran GINO column-string matrix block into a 2D NumPy array.

    Parameters
    ----------
    op2 : FastOP2
        The FastOP2 reader instance.
    name : str
        Matrix name (e.g. 'DELTAK', 'DELTAM', 'KGG', 'UGV', 'CMODAL').
    symmetrize : bool, default=True
        If True and the matrix has symmetric form (form=6), mirrors lower triangle
        to upper triangle when only the lower triangle was stored.

    Returns
    -------
    mat : np.ndarray
        2D array of shape (nrows, ncols).
    """
    if name not in op2.blocks:
        raise KeyError(f"Matrix '{name}' not found in OP2. Available: {op2.block_names}")

    blk = op2.blocks[name]
    ncols = blk.trailer[1]
    mrows = blk.trailer[2]
    form = blk.trailer[3]
    mtype = blk.trailer[4]

    w = op2.word_size
    int_dtype = np.dtype(op2.endian + ("i8" if w == 8 else "i4"))

    is_complex = mtype in (3, 4)
    is_double = (w == 8) or (mtype in (2, 4))
    dtype = np.complex128 if is_complex else (np.float64 if is_double else np.float32)
    flt_dtype = np.dtype(op2.endian + ("f8" if is_double else "f4"))

    mat = np.zeros((mrows, ncols), dtype=dtype)
    recs = [r for r in op2.records(name) if r.rtype != 0]

    for col in range(min(ncols, len(recs))):
        rec = recs[col]
        for off, n in rec.chunks:
            if n <= w:
                continue
            irow = int(np.frombuffer(op2.mm[off:off + w], int_dtype, 1)[0]) - 1
            raw = np.frombuffer(op2.mm[off + w:off + n], flt_dtype)
            if is_complex:
                arr = raw.reshape(-1, 2)
                vals = arr[:, 0] + 1j * arr[:, 1]
            else:
                vals = raw
            n_terms = len(vals)
            if 0 <= irow and irow + n_terms <= mrows:
                mat[irow:irow + n_terms, col] = vals

    # Form 6 = symmetric matrix: mirror only when strictly one triangle is stored
    if symmetrize and form == 6 and mrows == ncols:
        upper_empty = not np.any(np.triu(mat, 1))
        lower_empty = not np.any(np.tril(mat, -1))
        if upper_empty != lower_empty:
            diag = np.diag(mat).copy()
            mat = mat + mat.T
            np.fill_diagonal(mat, diag)

    return mat


def to_pyNastran_matrix(op2: "FastOP2", name: str) -> "Matrix":
    """Reads matrix and returns a standard pyNastran Matrix instance."""
    from pyNastran.op2.result_objects.matrix import Matrix

    blk = op2.blocks[name]
    data = read_matrix(op2, name)
    form = blk.trailer[3]
    return Matrix(name=name, form=form, data=data)
