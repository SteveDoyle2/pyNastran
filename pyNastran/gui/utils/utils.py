"""
Simple pure python utilities (not vtk/qt) used by the GUI
"""
import bisect
from typing import Optional
import numpy as np

def is_value(value: Optional[float]) -> bool:
    return not is_blank(value)

def is_blank(value: Optional[float]) -> bool:
    if value is None or not np.isfinite(value):
        return True
    return False

def find_next_value_in_sorted_list(lst: list[int],
                                   old: int, new: int) -> int:
    """
    iold=1 and inew=2, but there is no value of 2, so we skip to 3

    Parameters
    ----------
    lst : list[int]
        the sorted, valid values (e.g., the case keys); must not be empty
    old : int
        the previous value; doesn't need to be in lst
        (e.g., the active case was just deleted)
    new : int
        the requested value

    Returns
    -------
    value : int
        new if it's in lst; otherwise the next value in the direction of
        travel (new >= old is increasing), wrapping around at the ends

    """
    if new in lst:
        return new
    if new >= old:
        # increasing icase; skip deleted values (or wrap to the start)
        # [1, 2, *, 4, 5]
        #  2 -> 4
        #  5 -> 1
        i = bisect.bisect_left(lst, new)
        value = lst[i] if i < len(lst) else lst[0]
    else:
        # decreasing icase; skip deleted values (or wrap to the end)
        # [1, 2, *, 4, 5]
        #  4 -> 2
        #  1 -> 5
        i = bisect.bisect_right(lst, new)
        value = lst[i - 1] if i > 0 else lst[-1]
    return value
