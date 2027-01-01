"""
defines:
 - ResultCommon
 - is_value
 - is_blank

Pure-Python / NumPy result base class and utilities (no GUI / VTK / Qt concerns).
"""
from __future__ import annotations
from abc import abstractmethod
from typing import Any, Optional
import numpy as np


def is_value(value: Optional[float]) -> bool:
    return not is_blank(value)


def is_blank(value: Optional[float]) -> bool:
    if value is None or not np.isfinite(value):
        return True
    return False


class ResultCommon:
    def __init__(self):
        self.class_name = self.__class__.__name__
        self.is_real = False
        self.is_complex = False
        self.is_method_array = False

    def get_location(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_location')

    @abstractmethod
    def get_imin_imax(self, i: int, name: str,
                      ) -> tuple[int, int] | tuple[None, None]:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_imin_imax')

    @abstractmethod
    def get_min_max(self, i: int, name: str):  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_min_max')

    @abstractmethod
    def get_fringe_result(self, i: int, name: str) -> Any:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_fringe_result')

    @abstractmethod
    def get_fringe_vector_result(self, i: int, name: str) -> tuple[Any, Any]:  # pragma: no cover
        raise NotImplementedError(f'{self.class_name}.get_fringe_vector_result')

    def get_vector_size(self, i: int, name: str) -> int:
        """vector_size=1 is the default"""
        return 1

    def get_scale(self, i: int, name: str) -> float:
        return 0.0

    def get_arrow_scale(self, i: int, name: str) -> float:
        return 0.0

    def get_phase(self, i: int, name: str) -> Optional[float]:
        return None

    #------------
    # setters
    def set_min_max(self, i: int, name: str, min_value: float, max_value: float):  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def set_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a displacement scale factor.')

    def set_arrow_scale(self, i: int, name: str, scale):
        raise RuntimeError('This object cannot set a vector scale factor.')

    def set_phase(self, i: int, name: str, phase) -> None:
        pass

    #------------
    # default getters
    def get_default_min_max(self, i: int, name: str) -> tuple[float, float]:  # pragma: no cover
        raise NotImplementedError(self.class_name)

    def get_default_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_arrow_scale(self, i: int, name: str) -> float:
        return 0.

    def get_default_phase(self, i: int, name: str) -> None:
        return None

    def _get_complex_displacements_by_phase(self, i: int, name: str, phase: float):
        raise NotImplementedError(self.class_name)
