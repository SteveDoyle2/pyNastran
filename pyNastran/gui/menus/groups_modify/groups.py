"""
defines:
 - Group

"""
# -*- coding: utf-8 -*-
import colorsys
import numpy as np

from pyNastran.bdf.utils import parse_patran_syntax  # parse_patran_syntax_dict
from pyNastran.bdf.cards.collpase_card import collapse_colon_packs

GROUP_REPRESENTATIONS = ('surface', 'wire', 'points')


class Group:
    def __init__(self, name: str,
                 element_str: str, elements_pound: int,
                 node_str: str, nodes_pound: int,
                 editable: bool=True) -> None:
        """
        Creates an element group

        Parameters
        ----------
        name : str
            the name of the group
        element_str / node_str: str
            a shortened form for storing ids
        elements_pound / nodes_pound: int
            the max id
        editable : bool; default=True
            not sure what this is used for

        """
        if len(name):
            assert len(name) > 0, name
            assert name[-1] != ' ', name
            assert '\n' not in name, name
            assert '\r' not in name, name
            assert '\t' not in name, name
        self.name = name
        #self.cids = [0]
        if isinstance(element_str, list):
            element_str = ' '.join(str(s) for s in element_str)
        else:
            assert isinstance(element_str, str), 'element_str=%r type=%s' % (element_str, type(element_str))

        if isinstance(node_str, list):
            node_str = ' '.join(str(s) for s in node_str)
        else:
            assert isinstance(node_str, str), 'node_str=%r type=%s' % (node_str, type(node_str))
        self._element_str = element_str
        self.elements_pound = elements_pound
        self._node_str = node_str
        self.nodes_pound = nodes_pound
        self.editable = editable
        self._element_ids_cache: np.ndarray | None = None
        self._node_ids_cache: np.ndarray | None = None

        # display properties; when is_visible=True the group is drawn as
        # its own actor (see group_actors.py) and its elements are removed
        # from the main actor
        self.is_visible: bool = False
        self.color: tuple[float, float, float] = (1.0, 0.5, 0.0)
        self.opacity: float = 1.0
        self.line_width: int = 2
        self.point_size: int = 5
        self.representation: str = 'surface'
        # color by the main model's fringe instead of color
        self.use_fringe: bool = False

    def set_display(self, is_visible: bool | None=None,
                    color: tuple[float, float, float] | None=None,
                    opacity: float | None=None,
                    line_width: int | None=None,
                    point_size: int | None=None,
                    representation: str | None=None,
                    use_fringe: bool | None=None) -> None:
        """
        Sets the display properties of the group; None leaves a value as is

        Parameters
        ----------
        is_visible : bool
            draw the group as its own actor
        color : (3, ) float tuple
            RGB color in [0, 1]
        opacity : float
            0.0 (transparent) to 1.0 (opaque)
        line_width : int
            the line width (wire)
        point_size : int
            the point size (points)
        representation : str
            'surface', 'wire', 'points'
        use_fringe : bool
            color by the main model's fringe (color is used when there's
            no fringe)
        """
        if is_visible is not None:
            self.is_visible = bool(is_visible)
        if color is not None:
            assert len(color) == 3, color
            self.color = tuple(float(colori) for colori in color)
            assert all(0.0 <= colori <= 1.0 for colori in self.color), self.color
        if opacity is not None:
            assert 0.0 <= opacity <= 1.0, opacity
            self.opacity = float(opacity)
        if line_width is not None:
            assert line_width >= 1, line_width
            self.line_width = int(line_width)
        if point_size is not None:
            assert point_size >= 1, point_size
            self.point_size = int(point_size)
        if representation is not None:
            assert representation in GROUP_REPRESENTATIONS, representation
            self.representation = representation
        if use_fringe is not None:
            self.use_fringe = bool(use_fringe)

    @property
    def element_str(self) -> str:
        if self._element_str is None:
            self._element_str = _get_collapsed_text(self._element_ids_cache).strip()
        return self._element_str

    @element_str.setter
    def element_str(self, value: str) -> None:
        self._element_str = value
        self._element_ids_cache = None

    @property
    def node_str(self) -> str:
        if self._node_str is None:
            self._node_str = _get_collapsed_text(self._node_ids_cache).strip()
        return self._node_str

    @node_str.setter
    def node_str(self, value: str) -> None:
        self._node_str = value
        self._node_ids_cache = None

    @property
    def element_ids(self) -> np.ndarray:
        if self._element_ids_cache is None:
            self._element_ids_cache = parse_patran_syntax(self._element_str, pound=self.elements_pound)
        return self._element_ids_cache

    @element_ids.setter
    def element_ids(self, eids: np.ndarray) -> None:
        assert isinstance(eids, np.ndarray), eids
        # a sorted copy (like the text); the caller's array isn't reordered
        self._element_ids_cache = np.sort(eids)
        self._element_str = None

    @property
    def node_ids(self) -> np.ndarray:
        if self._node_ids_cache is None:
            self._node_ids_cache = parse_patran_syntax(self._node_str, pound=self.nodes_pound)
        return self._node_ids_cache

    @node_ids.setter
    def node_ids(self, nids: np.ndarray) -> None:
        assert isinstance(nids, np.ndarray), nids
        # a sorted copy (like the text); the caller's array isn't reordered
        self._node_ids_cache = np.sort(nids)
        self._node_str = None

    def __repr__(self) -> str:
        msg = 'Group:\n'
        msg += '  name: %s\n' % self.name
        msg += '  editable: %s\n' % self.editable
        #msg += '  cids: [%s]\n' % _get_collapsed_text(self.cids).strip()
        msg += '  element_str: [%s]\n' % self.element_str
        #msg += '  elements: [%s]\n' % _get_collapsed_text(self.elements).strip()
        msg += '  elements_pound: %s\n' % self.elements_pound
        if self.is_visible:
            msg += (f'  display: representation={self.representation!r} color={self.color} '
                    f'opacity={self.opacity} line_width={self.line_width} '
                    f'point_size={self.point_size} use_fringe={self.use_fringe}\n')
        return msg


class NodeGroup:
    def __init__(self, name: str, node_str: str,
                 nodes_pound: int, editable: bool=True) -> None:
        """
        Creates a node group

        Parameters
        ----------
        name : str
            the name of the group
        node_str : str
            a shortened form for storing node ids
        nodes_pound : int
            the max id
        editable : bool; default=True
            not sure what this is used for
        """
        if len(name):
            assert len(name) > 0, name
            assert name[-1] != ' ', name
            assert '\n' not in name, name
            assert '\r' not in name, name
            assert '\t' not in name, name
        self.name = name
        #self.cids = [0]
        if isinstance(node_str, list):
            node_str = ' '.join(str(s) for s in node_str)
        else:
            assert isinstance(node_str, str), 'node_str=%r type=%s' % (node_str, type(node_str))
        self._node_str = node_str
        self.nodes_pound = nodes_pound
        self.editable = editable
        self._node_ids_cache: np.ndarray | None = None

    @property
    def node_str(self) -> str:
        if self._node_str is None:
            self._node_str = _get_collapsed_text(self._node_ids_cache).strip()
        return self._node_str

    @node_str.setter
    def node_str(self, value: str) -> None:
        self._node_str = value
        self._node_ids_cache = None

    @property
    def node_ids(self) -> np.ndarray:
        if self._node_ids_cache is None:
            self._node_ids_cache = parse_patran_syntax(self._node_str, pound=self.nodes_pound)
        return self._node_ids_cache

    @node_ids.setter
    def node_ids(self, nids: np.ndarray):
        assert isinstance(nids, np.ndarray), nids
        # a sorted copy (like the text); the caller's array isn't reordered
        self._node_ids_cache = np.sort(nids)
        self._node_str = None

    def __repr__(self) -> str:
        msg = 'NodeGroup:\n'
        msg += '  name: %s\n' % self.name
        msg += '  editable: %s\n' % self.editable
        msg += '  node_str: [%s]\n' % self.node_str
        msg += '  nodes_pound: %s\n' % self.nodes_pound
        return msg


def get_random_group_colors(ncolors: int,
                            rng: np.random.Generator | None=None,
                            avoid_colors: list[tuple[float, float, float]] | None=None,
                            min_contrast: float=1.6,
                            ) -> list[tuple[float, float, float]]:
    """
    Gets random, distinguishable RGB colors for groups

    Parameters
    ----------
    ncolors : int
        the number of colors
    rng : np.random.Generator; default=None
        the random generator (None -> np.random.default_rng())
    avoid_colors : list[(3, ) float tuple]; default=None
        colors (e.g., the background colors) the group colors must stand
        out against
    min_contrast : float; default=1.6
        the minimum luminance contrast ratio (WCAG 2; 1.0=same brightness,
        21.0=black on white) against each of the avoid_colors

    Returns
    -------
    colors : list[(3, ) float tuple]
        RGB colors in [0, 1]

    Notes
    -----
    Fully random RGB colors often come out muddy/gray or nearly identical,
    so the hue starts at a random value and steps by the golden ratio
    (~137.5 deg), which keeps neighboring groups far apart in hue for any
    count.  Saturation and value are randomized in a bright band.

    Contrast is checked on luminance, not on RGB/Lab distance: yellow is far
    from white in RGB and CIELAB (big chroma difference), but it's nearly
    invisible on a white background because the brightness is the same.
    A color that fails keeps its hue (so the groups stay distinguishable)
    and gets the nearest value/saturation that passes.  If none passes
    (e.g., a gradient from black to white), the one with the best worst-case
    contrast is used.
    """
    if rng is None:
        rng = np.random.default_rng()
    if avoid_colors is None:
        avoid_colors = []
    golden_ratio = 0.618033988749895
    hue0 = rng.random()
    colors = []
    for i in range(ncolors):
        hue = (hue0 + i * golden_ratio) % 1.0
        saturation = rng.uniform(0.55, 0.95)
        value = rng.uniform(0.75, 1.0)
        if avoid_colors:
            saturation, value = _get_contrasting_saturation_value(
                hue, saturation, value, avoid_colors, min_contrast)
        red, green, blue = colorsys.hsv_to_rgb(hue, saturation, value)
        colors.append((float(red), float(green), float(blue)))
    return colors


def _get_contrasting_saturation_value(hue: float, saturation: float, value: float,
                                      avoid_colors: list[tuple[float, float, float]],
                                      min_contrast: float) -> tuple[float, float]:
    """
    Gets the (saturation, value) nearest the given one, with the same hue,
    that has a luminance contrast >= min_contrast against all avoid_colors
    """
    def worst_contrast(sat: float, val: float) -> float:
        luminance = relative_luminance(colorsys.hsv_to_rgb(hue, sat, val))
        return min(contrast_ratio(luminance, relative_luminance(color))
                   for color in avoid_colors)

    if worst_contrast(saturation, value) >= min_contrast:
        return saturation, value

    best_passing = None
    best_distance = np.inf
    best_failing = (saturation, value)
    best_contrast = -np.inf
    for sat in np.linspace(0.3, 1.0, 15):
        for val in np.linspace(0.15, 1.0, 35):
            contrast = worst_contrast(sat, val)
            if contrast >= min_contrast:
                distance = abs(sat - saturation) + abs(val - value)
                if distance < best_distance:
                    best_distance = distance
                    best_passing = (float(sat), float(val))
            elif best_passing is None and contrast > best_contrast:
                best_contrast = contrast
                best_failing = (float(sat), float(val))
    return best_failing if best_passing is None else best_passing


def relative_luminance(color: tuple[float, float, float]) -> float:
    """
    Gets the WCAG 2 relative luminance of an sRGB color

    Parameters
    ----------
    color : (3, ) float tuple
        RGB color in [0, 1]

    Returns
    -------
    luminance : float
        0.0 (black) to 1.0 (white)
    """
    linear = [colori / 12.92 if colori <= 0.04045 else ((colori + 0.055) / 1.055) ** 2.4
              for colori in color]
    return 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2]


def contrast_ratio(luminance1: float, luminance2: float) -> float:
    """
    Gets the WCAG 2 contrast ratio of two relative luminances

    Returns
    -------
    ratio : float
        1.0 (same brightness) to 21.0 (black/white)
    """
    lmax = max(luminance1, luminance2)
    lmin = min(luminance1, luminance2)
    return (lmax + 0.05) / (lmin + 0.05)


def _get_collapsed_text(values: list[int]) -> str:
    """
    writes the collapsed text for ``Group`` and ``NodeGroup``

    Notes
    -----
    ``collapse_colon_packs`` sorts its input in place, so it gets a sorted
    copy; otherwise ``main_group.element_ids = gui.element_ids`` would
    reorder the GUI's element ids (nastranv adds the cells by card type, not
    by id), so they wouldn't match the vtk cells anymore.
    """
    singles, doubles = collapse_colon_packs(np.sort(values) if isinstance(values, np.ndarray)
                                            else sorted(values))
    text = ' '.join([str(s) for s in singles]) + ' '
    text += ' '.join([''.join([str(doublei) for doublei in double]) for double in doubles])
    return text
