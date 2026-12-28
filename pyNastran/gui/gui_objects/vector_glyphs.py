"""
defines:
 - VectorGlyphs
 - VectorGlyphProvider
 - get_vector_glyph_provider

A vector glyph is a shape drawn at a point along a vector (e.g., an
arrow).  A result's "Vector" checkbox doesn't require a one-headed arrow:
a principal stress direction has no sign, so it's drawn as a two-headed
arrow or a line centered on the point.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any, Optional, Protocol

import numpy as np

#: arrow : one head; the tail is at xyz
#: double_arrow : two heads; centered on xyz (an axis, e.g., a principal direction)
#: line : no heads; centered on xyz
GLYPH_STYLES = ('arrow', 'double_arrow', 'line')


@dataclass
class VectorGlyphs:
    """
    The shapes to draw for a result's Vector checkbox

    Attributes
    ----------
    xyz : (n, 3) float ndarray
        the anchor points in the basic frame; the tail ('arrow') or the
        center ('double_arrow', 'line')
    vectors : (n, 3) float ndarray
        the full glyph vectors in model units; the glyph is ``|vector|``
        long and points along ``vector``
    values : (n, ) float ndarray; default=None
        the value of each glyph; colors the glyphs when drawn with a
        lookup table (``build_vector_glyph_actor``)
    style : str; default='arrow'
        see GLYPH_STYLES
    """
    xyz: np.ndarray
    vectors: np.ndarray
    values: Optional[np.ndarray] = None
    style: str = 'arrow'

    def __post_init__(self) -> None:
        self.xyz = np.asarray(self.xyz, dtype='float64')
        self.vectors = np.asarray(self.vectors, dtype='float64')
        nglyph = len(self.xyz)
        assert self.xyz.shape == (nglyph, 3), self.xyz.shape
        assert self.vectors.shape == (nglyph, 3), self.vectors.shape
        if self.values is not None:
            self.values = np.asarray(self.values, dtype='float64')
            assert self.values.shape == (nglyph, ), self.values.shape
        assert self.style in GLYPH_STYLES, f'style={self.style!r}; expected {GLYPH_STYLES}'

    def finite(self) -> VectorGlyphs:
        """
        Drops the glyphs with a NaN/inf or zero-length vector

        Returns
        -------
        glyphs : VectorGlyphs
            the drawable glyphs (may be empty)
        """
        is_valid = np.isfinite(self.xyz).all(axis=1) & np.isfinite(self.vectors).all(axis=1)
        is_valid &= np.linalg.norm(np.nan_to_num(self.vectors), axis=1) > 0.
        if self.values is not None:
            is_valid &= np.isfinite(self.values)
        values = None if self.values is None else self.values[is_valid]
        return VectorGlyphs(self.xyz[is_valid], self.vectors[is_valid],
                            values=values, style=self.style)


class VectorGlyphProvider(Protocol):
    """
    Adds a Vector output to existing result cases (e.g., from a plugin)

    Append an instance to ``gui.vector_glyph_providers``.  When a result
    case is shown, the first provider that supports it enables the
    sidebar's Vector checkbox (unchecked by default); checking it draws
    ``get_vector_glyphs``.
    """
    def has_vector_glyphs(self, obj: Any, i: int, res_name: Any) -> bool:
        """
        Does this provider draw vectors for the case?  Must be fast (it's
        called every time a case is selected).
        """
        ...

    def get_vector_glyphs(self, obj: Any, i: int, res_name: Any,
                          length: float) -> Optional[VectorGlyphs]:
        """
        Gets the glyphs of the case

        Parameters
        ----------
        obj / i / res_name
            the result case (``gui.result_cases[icase]``); obj holds the
            current sidebar settings (layers, derivation, ...)
        length : float
            the model length scale (the mean element edge length); the
            longest glyph should be about this long

        Returns
        -------
        glyphs : VectorGlyphs or None
            None -> nothing to draw
        """
        ...


def get_vector_glyph_provider(providers: list[VectorGlyphProvider],
                              obj: Any, i: int, res_name: Any,
                              ) -> Optional[VectorGlyphProvider]:
    """
    Gets the first provider that draws vectors for the case

    Returns
    -------
    provider : VectorGlyphProvider or None
        None -> no provider supports the case
    """
    for provider in providers:
        if provider.has_vector_glyphs(obj, i, res_name):
            return provider
    return None
