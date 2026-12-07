"""pyNastran API compatibility proxy and result adapters for FastOP2.

Enables FastOP2 to act as a drop-in replacement for legacy read_op2 / OP2
without sacrificing standalone speed or introducing heavy legacy dependencies.
"""
from __future__ import annotations

from typing import TYPE_CHECKING, Any, Optional, Union
import numpy as np

if TYPE_CHECKING:
    from pyNastran.op2.fast.core import FastOP2
    from pyNastran.op2.fast.tables import (
        ElementTable,
        GridPointForcesTable,
        GridPointStressTable,
        GridPointWeightData,
        StrainEnergyTable,
        VectorTable,
    )


class ElementCategoryProxy:
    """Proxy providing attribute access to element tables like op2_results.stress.cquad4_stress."""

    def __init__(self, op2: "FastOP2", category: str):
        self._op2 = op2
        self._category = category
        self._cache: dict[str, dict[int, Any]] = {}

    def __getattr__(self, name: str) -> dict[int, Any]:
        suffix = f"_{self._category}"
        if name.endswith(suffix):
            ename = name[:-len(suffix)].upper()
        else:
            ename = name.upper()

        if name not in self._cache:
            self._cache[name] = self._resolve(ename)
        return self._cache[name]

    def _resolve(self, ename: str) -> dict[int, Any]:
        results: dict[int, Any] = {}
        if self._category == "stress":
            table_names = ("OES1", "OES1X1", "OES1X", "OES1C", "OESVM1", "OESVM1C")
        elif self._category == "force":
            table_names = ("OEF1X", "OEF1")
        elif self._category == "strain":
            table_names = ("OSTR1", "OSTR1X", "OSTR1C", "OSTR1ELC")
        elif self._category == "strain_energy":
            table_names = ("ONRGY1", "ONRGY2")
        else:
            table_names = ()

        names_to_try = [ename]
        if ename.startswith("C") and len(ename) > 1:
            names_to_try.append(ename[1:])
        else:
            names_to_try.append("C" + ename)

        for tbl_name in table_names:
            if tbl_name in self._op2:
                sub_tables = self._op2[tbl_name]
                for key, elem_map in sub_tables.items():
                    sc = key[0] if isinstance(key, tuple) else key
                    for target_name in names_to_try:
                        if target_name in elem_map:
                            if sc not in results:
                                results[sc] = elem_map[target_name]
                            if key not in results:
                                results[key] = elem_map[target_name]

        return results

    def get_table_types(self) -> list[str]:
        """Returns list of element result attribute names available in this category."""
        found = set()
        if self._category == "stress":
            tables = ("OES1", "OES1X1", "OES1X", "OES1C", "OESVM1", "OESVM1C")
        elif self._category == "force":
            tables = ("OEF1X", "OEF1")
        elif self._category == "strain":
            tables = ("OSTR1", "OSTR1X", "OSTR1C", "OSTR1ELC")
        elif self._category == "strain_energy":
            tables = ("ONRGY1", "ONRGY2")
        else:
            tables = ()

        for tbl in tables:
            if tbl in self._op2:
                for subcase, elem_map in self._op2[tbl].items():
                    for ename in elem_map.keys():
                        found.add(f"{self._category}.{ename.lower()}_{self._category}")
        return sorted(found)


class FastOP2Results:
    """Namespace mirroring model.op2_results in legacy pyNastran."""

    def __init__(self, op2: "FastOP2"):
        self.stress = ElementCategoryProxy(op2, "stress")
        self.force = ElementCategoryProxy(op2, "force")
        self.strain = ElementCategoryProxy(op2, "strain")
        self.strain_energy = ElementCategoryProxy(op2, "strain_energy")

    def get_table_types(self) -> list[str]:
        """Returns list of all available element result attributes across categories."""
        types = []
        types.extend(self.stress.get_table_types())
        types.extend(self.force.get_table_types())
        types.extend(self.strain.get_table_types())
        types.extend(self.strain_energy.get_table_types())
        return types
