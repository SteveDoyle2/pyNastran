"""Interface to various numpy utilities"""
import numpy as np

integer_types = (int, np.int32, np.int64)
integer_string_types = (int, np.int32, np.int64, bytes, str)
integer_float_types = (int, np.int32, np.int64, float, np.float32)
float_types = (float, np.float32, np.float64)
bytes_type = (bytes, np.bytes_)

type_integer_float = tuple[int, np.int32, np.int64, float, np.float32]

def zip_strict(*arrays):
   lengths = [len(array) for array in arrays]
   assert min(lengths) == max(lengths), f'lengths={lengths} should be the same'
   assert len(lengths) > 0, lengths
   return zip(*arrays)

def empty_array(shape, dtype: str, default_int: int=-1) -> np.ndarray:
   """creates a null int/float array"""
   if dtype in {'int32', 'int64'}:
      out = np.full(shape, default_int, dtype=dtype)
   else:
      out = np.full(shape, np.nan, dtype=dtype)
   return out

def index_of(ids: np.ndarray, values: np.ndarray, name: str='id') -> np.ndarray:
    """
    Gets the index of each value in ids

    Parameters
    ----------
    ids : (n, ) int ndarray
        the unique ids; doesn't need to be sorted
    values : (m, ) int ndarray
        the ids to find
    name : str; default='id'
        the type of id for the error message (e.g., 'element')

    Returns
    -------
    index : (m, ) int ndarray
        ids[index] == values

    Raises
    ------
    KeyError
        a value isn't in ids

    Notes
    -----
    Use this instead of ``np.searchsorted(ids, values)``, which silently
    gives the wrong index when ids is unsorted (e.g., the GUI's
    element_ids for nastran3, which are ordered by card type).
    """
    ids = np.asarray(ids)
    values = np.asarray(values)
    if len(values) == 0:
        return np.zeros(0, dtype='int64')
    if len(ids) == 0:
        raise KeyError(f'{name} ids={np.unique(values).tolist()} are missing')
    isort = np.argsort(ids)
    sorted_ids = ids[isort]
    i = np.searchsorted(sorted_ids, values)
    i = np.clip(i, 0, len(sorted_ids) - 1)
    is_missing = sorted_ids[i] != values
    if np.any(is_missing):
        missing = np.unique(values[is_missing])
        raise KeyError(f'{name} ids={missing.tolist()} are missing')
    return isort[i]

def cast_ints(ints: list[int], dtype: str='int32') -> np.ndarray:
   if dtype == 'int32':
      try:
         int_array = np.array(ints, dtype=dtype)
      except OverflowError:
         int_array = np.array(ints, dtype='int64')
   elif dtype == 'int64':
      int_array = np.array(ints, dtype=dtype)
   else:
      raise RuntimeError(dtype)
   return int_array
