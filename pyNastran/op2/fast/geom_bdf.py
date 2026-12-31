"""Gated BDF geometry loader for FastOP2 (FastOP2Geom).

This module is only imported when ``load_geometry=True`` so that
``FastOP2(..., load_geometry=False)`` does not import ``pyNastran.bdf``.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Iterable, Optional, Union

from pyNastran.bdf.bdf import BDF
from pyNastran.op2.fast.core import FastOP2, GEOMETRY_TABLES
from pyNastran.op2.fast.tables import _seek_read_op2_blocks
from pyNastran.op2.op2_geom import OP2Geom


_PARAM_TABLES = frozenset({"PVT", "PVT0", "PVTS"})


def _copy_bdf_state(src: BDF, dst: BDF) -> None:
    """Copies populated BDF attributes from ``src`` (OP2Geom) onto ``dst`` (FastOP2Geom)."""
    skip = set(src._properties) | {
        "_properties", "npoints", "is_geometry", "zona", "log", "debug",
    }
    for key in BDF.object_attributes(src, mode="both", keys_to_skip=list(skip)):
        if key in skip or key.startswith("reader_"):
            continue
        if key not in dst.__dict__ and not hasattr(type(dst), key):
            continue
        try:
            setattr(dst, key, getattr(src, key))
        except AttributeError:
            pass


class FastOP2Geom(BDF, FastOP2):
    """Memory-mapped FastOP2 reader with full BDF geometry support.

    Mirrors :class:`pyNastran.op2.op2_geom.OP2Geom` by inheriting from
    :class:`~pyNastran.bdf.bdf.BDF`, while keeping all result tables lazy and
    memory-mapped via :class:`FastOP2`.
    """

    def __init__(
        self,
        path: Union[str, Path, os.PathLike],
        subcases: Optional[Union[int, list[int], set[int]]] = None,
        include_results: Optional[list[str]] = None,
        exclude_results: Optional[list[str]] = None,
        load_geometry: bool = True,
        skip_tables: Optional[Iterable[str]] = None,
        debug: Optional[bool] = False,
        log: Any = None,
        mode: Optional[str] = None,
        encoding: Optional[str] = None,
        stop_on_unparsed_geom_card: bool = False,
        check_blocks: bool = False,
    ) -> None:
        BDF.__init__(self, debug=debug, log=log)
        FastOP2.__init__(
            self,
            path=path,
            subcases=subcases,
            include_results=include_results,
            exclude_results=exclude_results,
            load_geometry=True,
            skip_tables=skip_tables,
        )
        if check_blocks:
            try:
                self.check_blocks()
            except Exception:
                self.close()
                raise
        self._load_geometry(
            debug=debug,
            log=log,
            mode=mode,
            encoding=encoding,
            stop_on_unparsed_geom_card=stop_on_unparsed_geom_card,
        )

    # Override FastOP2 read-only geometry/param properties so BDF instance
    # attributes (nodes, elements, coords, properties, params) work natively.
    @property
    def nodes(self) -> dict[int, Any]:
        return self.__dict__["nodes"]

    @nodes.setter
    def nodes(self, value: dict[int, Any]) -> None:
        self.__dict__["nodes"] = value

    @property
    def elements(self) -> dict[int, Any]:
        return self.__dict__["elements"]

    @elements.setter
    def elements(self, value: dict[int, Any]) -> None:
        self.__dict__["elements"] = value

    @property
    def coords(self) -> dict[int, Any]:
        return self.__dict__["coords"]

    @coords.setter
    def coords(self, value: dict[int, Any]) -> None:
        self.__dict__["coords"] = value

    @property
    def properties(self) -> dict[int, Any]:
        return self.__dict__["properties"]

    @properties.setter
    def properties(self, value: dict[int, Any]) -> None:
        self.__dict__["properties"] = value

    @property
    def params(self) -> dict[str, Any]:
        return self.__dict__["params"]

    @params.setter
    def params(self, value: dict[str, Any]) -> None:
        self.__dict__["params"] = value

    @property
    def subcases(self) -> Optional[set[int]]:
        return self.__dict__.get("subcases")

    @subcases.setter
    def subcases(self, value: Optional[set[int]]) -> None:
        self.__dict__["subcases"] = value

    @property
    def is_geometry(self) -> bool:
        return True

    def _load_geometry(
        self,
        debug: Optional[bool] = False,
        log: Any = None,
        mode: Optional[str] = None,
        encoding: Optional[str] = None,
        stop_on_unparsed_geom_card: bool = False,
    ) -> None:
        """Loads BDF geometry and PARAM blocks via direct file seek using OP2Geom."""
        geom_blocks = [b for b in self.block_list if b.name.upper() in GEOMETRY_TABLES]
        param_blocks = [b for b in self.block_list if b.name.upper() in _PARAM_TABLES]

        if geom_blocks or param_blocks:
            helper = OP2Geom(make_geom=True, debug=debug, log=log, mode=mode)
            helper.stop_on_unparsed_geom_card = stop_on_unparsed_geom_card
            _seek_read_op2_blocks(
                helper, self.path, [],
                read_mode=2, mode=mode, encoding=encoding,
                passes=[(1, param_blocks), (2, geom_blocks)],
            )
            _copy_bdf_state(helper, self)

        if len(self.nodes) == 0:
            coords = self._get_primary_coords()
            if coords is not None:
                for idx, nid in enumerate(coords.node_ids):
                    self.add_grid(int(nid), coords.xyz[idx].tolist())


def read_fast_op2_geom(
    op2_filename: Union[str, Path, os.PathLike],
    subcases: Optional[Union[int, list[int], set[int]]] = None,
    include_results: Optional[list[str]] = None,
    exclude_results: Optional[list[str]] = None,
    skip_tables: Optional[Iterable[str]] = None,
    validate: bool = True,
    xref: bool = True,
    debug: Optional[bool] = False,
    log: Any = None,
    mode: Optional[str] = None,
    encoding: Optional[str] = None,
    stop_on_unparsed_geom_card: bool = False,
    check_blocks: bool = False,
) -> FastOP2Geom:
    """Creates a :class:`FastOP2Geom` instance, matching :func:`read_op2_geom`."""
    model = FastOP2Geom(
        op2_filename,
        subcases=subcases,
        include_results=include_results,
        exclude_results=exclude_results,
        skip_tables=skip_tables,
        debug=debug,
        log=log,
        mode=mode,
        encoding=encoding,
        stop_on_unparsed_geom_card=stop_on_unparsed_geom_card,
        check_blocks=check_blocks,
    )
    if validate:
        model.validate()
    if xref:
        model.cross_reference()
    return model
