"""
Result-case and model queries for the headless GUI (see ``headless.py``):
finding cases, probing values, region statistics, envelopes, calculator
expressions and differences (two results files), shell normal
consistency, and node/element/cell lookups.
"""
from __future__ import annotations
from typing import Any, Iterable, Optional, TYPE_CHECKING

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

from pyNastran.bdf.patran_utils.colon_syntax import parse_patran_syntax
from pyNastran.gui.gui_objects.gui_result import GuiResult, VectorGuiResult
from pyNastran.gui.utils.vtk.base_utils import get_cell_types_array
from pyNastran.gui.utils.vtk.vtk_utils import get_cell_point_ids
from pyNastran.gui.menus.clipping.clip_utils import keep_mask
from pyNastran.gui.utils.group_utils import (
    get_material_element_ids, get_element_type_element_ids,
    get_set_element_ids, get_spatial_element_ids, resolve_group_spec,
    _get_element_type_index_groups,
)

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow


# envelope_values(mode=...)
ENVELOPE_MODES = ('max', 'min', 'absmax')
# controlling_labels(by=...)
CONTROLLING_BY = ('auto', 'icase', 'subcase', 'index')


def get_case_titles(gui: MainWindow) -> dict[int, str]:
    """gets {icase: 'legend title (annotation)'} for the loaded results"""
    titles = {}
    for icase, (obj, (i, resname)) in sorted(gui.result_cases.items()):
        title = obj.get_legend_title(i, resname)
        try:
            annotation = obj.get_annotation(i, resname)
        except (AttributeError, NotImplementedError, KeyError, IndexError):
            # some result types don't support annotations
            annotation = ''
        titles[icase] = f'{title}; {annotation}' if annotation and annotation != title else str(title)
    return titles


def get_case_info(gui: MainWindow) -> dict[int, dict[str, Any]]:
    """
    Gets metadata for each result case.

    Returns
    -------
    info : dict[int, dict]
        {icase: {title, path, subcase_id, subtitle, label, location, vector_size,
        is_displacement, is_vector, is_gpforce}}
        - path : the results-sidebar path, e.g.
          'Subcase 1 / Static / Stress / Composite Plate Stress / Max Principal';
          it tells stress from strain when the titles are the same
        - location : 'node', 'centroid', or None (e.g., normals)
        - is_displacement : a nodal vector that deflects the model
          (usable as ``icase_disp``)
        - is_vector : a 3-component result that can be drawn as arrows
          (usable as ``icase_vector``)
        - is_gpforce : a GridPointForceResult usable for section-cut loads
          (``section_cut_loads``)
    """
    info = {}
    paths = _get_case_paths(gui)
    for icase, title in get_case_titles(gui).items():
        obj, (i, resname) = gui.result_cases[icase]
        vector_size = int(obj.get_vector_size(i, resname))
        location = obj.get_location(i, resname)
        is_vector = vector_size == 3 and location in {'node', 'centroid'}
        is_displacement = is_vector and location == 'node' and bool(obj.deflects(i, resname))
        subtitle, label = gui.get_subtitle_label(obj.subcase_id)
        info[icase] = {
            'title': title,
            'path': paths.get(icase, ''),
            'subcase_id': int(obj.subcase_id),
            'subtitle': subtitle,
            'label': label,
            'location': location,
            'vector_size': vector_size,
            'is_displacement': is_displacement,
            'is_vector': is_vector,
            'is_gpforce': hasattr(obj, 'gpforce_array'),
        }
    return info


def _get_case_paths(gui: MainWindow) -> dict[int, str]:
    """
    {icase: 'Subcase 1 / Static / Stress / ...'} from the results sidebar tree

    Notes
    -----
    The '<file>-Results' root is dropped when there's one results file;
    with several (``headless.load_results``) it's kept, so the paths say
    which file a case is from.  Geometry cases start with 'Geometry'.
    """
    paths: dict[int, str] = {}
    form = gui.get_form()
    nresults_roots = sum(1 for item in form if str(item[0]).endswith('-Results'))
    drop_root = nresults_roots < 2

    def walk(items: list, prefix: list[str]) -> None:
        for name, icase, children in items:
            is_root = drop_root and str(name).endswith('-Results')
            names = prefix if is_root else prefix + [str(name)]
            if icase is not None:
                paths[icase] = ' / '.join(names)
            if children:
                walk(children, names)
    walk(form, [])
    return paths


def find_case(gui: MainWindow, case: int | str,
              icases: Optional[Iterable[int]]=None) -> int:
    """
    Gets the icase of a result case from its number or text.

    Parameters
    ----------
    case : int or str
        int : the icase (checked)
        str : ';' separated, case-insensitive pieces that must all appear in
              '<title>; <path>; <subtitle>; <label>' (e.g., 'von Mises; Subcase 2',
              'Strain / Composite; Max Principal'); an exact title match wins;
              'Subcase N' matches subcase N exactly
    icases : list[int]; default=None -> every case
        only search these cases (e.g., the cases of one results file from
        ``headless.load_results``)

    Returns
    -------
    icase : int
        the result case

    Notes
    -----
    Raises ValueError (listing the candidates) when nothing or more than one
    case matches, so a picture never silently shows the wrong result.
    """
    allowed = None if icases is None else {int(icase) for icase in icases}
    if isinstance(case, (int, np.integer)):
        icase = int(case)
        if icase not in gui.result_cases:
            raise ValueError(f'icase={icase} not in {sorted(gui.result_cases)}')
        if allowed is not None and icase not in allowed:
            raise ValueError(f'icase={icase} is not one of the searched cases')
        return icase
    if not isinstance(case, str):
        raise TypeError(f'case={case!r} must be an int or str')

    info = get_case_info(gui)
    if allowed is not None:
        info = {icase: infoi for icase, infoi in info.items() if icase in allowed}
    text = case.strip().lower()
    exact = [icase for icase, infoi in info.items() if infoi['title'].lower() == text]
    if len(exact) == 1:
        return exact[0]

    matches = _match_cases(info, text)
    if len(matches) == 1:
        return matches[0]

    candidates = matches if matches else list(info)
    listing = '\n'.join(f"  {icase}: {info[icase]['path'] or info[icase]['title']}"
                        for icase in candidates[:30])
    more = f'\n  ... ({len(candidates)} total)' if len(candidates) > 30 else ''
    if matches:
        raise ValueError(f'case={case!r} matches {len(matches)} result cases; '
                         f'add text or use the icase:\n{listing}{more}')
    raise ValueError(f'case={case!r} matches no result case; the cases are:\n{listing}{more}')


def _match_cases(info: dict[int, dict[str, Any]], text: str) -> list[int]:
    """
    The cases whose '<title>; <path>; <subtitle>; <label>' has every ';'
    piece of text (lower case); 'subcase N' matches subcase N exactly.
    """
    subcase_id = None
    parts = []
    for part in text.split(';'):
        part = part.strip()
        words = part.split()
        if len(words) == 2 and words[0] == 'subcase' and words[1].isdigit():
            subcase_id = int(words[1])
        elif part:
            parts.append(part)

    matches = []
    for icase, infoi in info.items():
        if subcase_id is not None and infoi['subcase_id'] != subcase_id:
            continue
        searchable = (f"{infoi['title']}; {infoi['path']}; "
                      f"{infoi['subtitle']}; {infoi['label']}").lower()
        if all(part in searchable for part in parts):
            matches.append(icase)
    return matches


def find_cases(gui: MainWindow, cases: str | Iterable[int | str],
               icases: Optional[Iterable[int]]=None) -> list[int]:
    """
    Gets several result cases (e.g., every mode, or a result in every subcase).

    Parameters
    ----------
    cases : str or list[int or str]
        str : Patran syntax of icase numbers ('10:20,25') or the ';'
              separated text of ``find_case`` (e.g., 'Eigenvector',
              'von Mises; Composite'), which keeps every match instead of
              requiring one
        list : icases / case text (each must match one case)
    icases : list[int]; default=None -> every case
        only search these cases

    Returns
    -------
    icases : list[int]
        the matched cases in icase order (text) or the given order (list)

    Raises
    ------
    ValueError
        nothing matches (the cases are listed)
    """
    if not isinstance(cases, str):
        return [find_case(gui, case, icases=icases) for case in cases]
    text = cases.strip()
    if text and all(char.isdigit() or char in ':, ' for char in text):
        return [find_case(gui, int(icase), icases=icases)
                for icase in parse_patran_syntax(text.replace(',', ' '))]

    info = get_case_info(gui)
    if icases is not None:
        allowed = {int(icase) for icase in icases}
        info = {icase: infoi for icase, infoi in info.items() if icase in allowed}
    matches = _match_cases(info, text.lower())
    if not matches:
        listing = '\n'.join(f"  {icase}: {info[icase]['path'] or info[icase]['title']}"
                            for icase in list(info)[:30])
        raise ValueError(f'cases={cases!r} matches no result case; the cases are:\n{listing}')
    return sorted(matches)


def result_options(gui: MainWindow, icase: int | str,
                   transform: Optional[int | str]=None,
                   methods: Optional[list[int | str]]=None,
                   layers: Optional[Iterable[int]]=None,
                   derivation: Optional[str]=None,
                   nodal_combine: Optional[str]=None,
                   averaging_domain: Optional[str]=None,
                   averaging_method: Optional[str]=None) -> dict[str, Any]:
    """
    Checks the results-sidebar options of a case and turns them into the
    result object's ``set_sidebar_args`` keywords.

    Parameters
    ----------
    icase : int or str
        the case (see ``find_case``)
    transform : int or str; default=None -> the result's default
        the coordinate system of the components: a coord id (0 -> 'Global'),
        'Global', 'Material', 'Element', 'Ply', or 'Coord N' (cylindrical/
        spherical coords give R/theta/Z components, e.g. a radial deflection)
    methods : list[str]; default=None -> the result's default
        the rows of the methods table (case-insensitive), e.g. ['Tx'] for a
        displacement component, ['Top'] for plate stress, ['Corner'] for solids
    layers : list[int]; default=None
        composite ply ids ('Layer N' methods); plies the result doesn't have
        are skipped (e.g., 1:10 on a 5-ply model is plies 1-5)
    derivation : str; default=None -> the result's default
        how several values (layers, components) are reduced to one
        (e.g., 'Absolute Max', 'Max', 'Min', 'Mean'); a vector result
        with one component in ``methods`` defaults to 'Value' (signed)
    nodal_combine : str; default=None -> the result's default
        'Centroid' or a nodal averaging (e.g., 'Mean', 'Absolute Max')

    Returns
    -------
    sidebar_kwargs : dict[str, Any]
        {'transform', 'methods_keys', 'min_max_method', 'nodal_combine'}
        (only the given ones); {} -> the defaults

    Raises
    ------
    ValueError
        an option the result doesn't have (the choices are listed)

    Notes
    -----
    The sidebar's default derivation of a vector result is 'Magnitude', so
    picking only Tx shows |Tx|; here one component is signed ('Value')
    unless derivation is given.
    """
    icase = find_case(gui, icase)
    obj, (i, resname) = gui.result_cases[icase]
    title = get_case_titles(gui)[icase]
    kwargs: dict[str, Any] = {}
    if transform is not None:
        has_transform, transforms = obj.has_coord_transform(i, resname)
        if isinstance(transform, (int, np.integer)):
            transform = 'Global' if int(transform) == 0 else f'Coord {int(transform)}'
        elif isinstance(transform, str):
            lower_map = {t.lower(): t for t in transforms}
            transform = lower_map.get(transform.strip().lower(), transform)
        if not has_transform or transform not in transforms:
            raise ValueError(f'icase={icase} ({title!r}): transform={transform!r} not in '
                             f'{transforms if has_transform else []}')
        kwargs['transform'] = transform

    names = list(methods or [])
    if layers is not None:
        method_set = {str(method) for method in obj.get_methods(i, resname)}
        layer_names = [f'Layer {int(layer)}' for layer in layers]
        found = [name for name in layer_names if name in method_set]
        if not found:
            raise ValueError(f'icase={icase} ({title!r}): layers={list(layers)} not in '
                             f'{sorted(method_set)}')
        names.extend(found)
    if names:
        if not obj.has_methods_table(i, resname):
            raise ValueError(f'icase={icase} ({title!r}) has no methods (components/layers)')
        all_methods = [str(method).lower() for method in obj.get_methods(i, resname)]
        keys = []
        for name in names:
            if str(name).lower() not in all_methods:
                raise ValueError(f'icase={icase} ({title!r}): method={name!r} not in '
                                 f'{obj.get_methods(i, resname)}')
            keys.append(all_methods.index(str(name).lower()))
        kwargs['methods_keys'] = sorted(set(keys))
        is_derivation, derivations = obj.has_derivation_transform(i, resname)
        if (derivation is None and len(kwargs['methods_keys']) == 1 and is_derivation and
                'Value' in derivations.get('derivation', [])):
            # one component (e.g., Tx): signed, not the sidebar's default |Tx|
            derivation = 'Value'

    for key, value, method_name in (
            ('min_max_method', derivation, 'has_derivation_transform'),
            ('nodal_combine', nodal_combine, 'has_nodal_combine_transform'),
            ('averaging_domain', averaging_domain, 'has_averaging_domain'),
            ('averaging_method', averaging_method, 'has_averaging_method')):
        if value is None:
            continue
        is_option, options = getattr(obj, method_name)(i, resname)
        if isinstance(options, dict):
            options = options.get('derivation', [])
        if key == 'averaging_domain' and isinstance(value, str):
            from pyNastran.op2.tools.result_transforms import normalize_averaging_domain
            try:
                value = normalize_averaging_domain(value)
            except ValueError:
                pass
        elif key == 'averaging_method' and isinstance(value, str):
            from pyNastran.op2.tools.result_transforms import normalize_averaging_method
            try:
                value = normalize_averaging_method(value)
            except ValueError:
                pass
        if not is_option or value not in options:
            raise ValueError(f'icase={icase} ({title!r}): {key}={value!r} not in '
                             f'{options if is_option else []}')
        kwargs[key] = value
    return kwargs


def export_cases_csv(gui: MainWindow, csv_filename: str,
                     cases: int | str | Iterable[int | str],
                     transform: Optional[int | str]=None,
                     methods: Optional[list[int | str]]=None,
                     layers: Optional[Iterable[int]]=None,
                     derivation: Optional[str]=None,
                     nodal_combine: Optional[str]=None,
                     include_components: bool=True) -> list[int]:
    """
    Writes one or more result cases to a CSV (one row per node/element)

    Parameters
    ----------
    csv_filename : str
        the CSV to write
    cases : int, str, or list[int or str]
        the cases (see ``find_cases``); e.g., 'Displacement' is every
        displacement case (every mode/time/subcase), 'Eigenvector; Subcase 2'
    transform, methods, layers, derivation, nodal_combine : default=None
        the results-sidebar options applied to every case (see
        ``result_options``); e.g., transform=1, methods=['Tx', 'Ty'].
        If all are None, the case shown as the fringe uses its current
        sidebar settings and the other cases use their defaults.
    include_components : bool; default=True
        vector results (displacement, SPC/MPC forces, ...) also get one
        column per selected component in the transform frame

    Returns
    -------
    icases : list[int]
        the exported cases

    Raises
    ------
    ValueError
        no matching case, an unsupported option, or cases at different
        locations (node vs. centroid)

    Notes
    -----
    The file is written in the GUI's custom results format
    (``# NodeID(%i),<name>(%g),...``), so it loads back in with
    ``Load Custom Results`` / ``load_custom_results``.  Rows without a
    result (e.g., SPC forces away from the SPCs) are NaN.

    The sidebar options live on the result object (shared by several
    cases), so the defaults are put back afterwards and the shown fringe
    gets its sidebar settings back.
    """
    if isinstance(cases, (int, np.integer)):
        cases = [int(cases)]
    icases = find_cases(gui, cases)
    options = {'transform': transform, 'methods': methods, 'layers': layers,
               'derivation': derivation, 'nodal_combine': nodal_combine}
    is_options = any(value is not None for value in options.values())
    icase_current = gui.icase_fringe

    # check the locations before computing anything
    locations = {}
    for icase in icases:
        obj, (i, resname) = gui.result_cases[icase]
        locations[icase] = obj.get_location(i, resname)
    bad = {icase: loc for icase, loc in locations.items() if loc not in {'node', 'centroid'}}
    if bad:
        raise ValueError(f"only 'node' and 'centroid' results can be exported; {bad}")
    if len(set(locations.values())) > 1:
        raise ValueError(f'cases are at different locations (node vs. centroid); {locations}')
    word, ids = gui.get_mapping_for_location(locations[icases[0]])

    headers = [f'{word}(%i)']
    columns = []
    touched = []
    try:
        for icase in icases:
            obj, (i, resname) = gui.result_cases[icase]
            if is_options:
                sidebar_kwargs = result_options(gui, icase, **options)
            elif icase == icase_current:
                sidebar_kwargs = None  # keep the current settings
            else:
                sidebar_kwargs = {}  # the defaults
            if sidebar_kwargs is not None:
                touched.append((obj, i, resname))
                obj.set_sidebar_args(i, resname, **sidebar_kwargs)

            fringe = obj.get_fringe_vector_result(i, resname)[0]
            if fringe is None:
                gui.log.warning(f'icase={icase} has no fringe result; skipping')
                continue
            fringe = np.asarray(fringe).real.astype('float64')
            if len(fringe) != len(ids):
                raise ValueError(f'icase={icase}: nvalues={len(fringe)} != n{word}={len(ids)}')
            headers.append(_csv_name(f'{icase}: {obj.get_annotation(i, resname)}'))
            columns.append(fringe)

            if include_components and hasattr(obj, 'get_component_result_dense'):
                names, components = obj.get_component_result_dense(i, resname)
                for name, component in zip(names, components.T):
                    headers.append(_csv_name(f'{icase}: {name}'))
                    columns.append(component)
    finally:
        for obj, i, resname in touched:
            obj.set_sidebar_args(i, resname)
        if icase_current in gui.result_cases:
            obj, (i, resname) = gui.result_cases[icase_current]
            obj.set_sidebar_args(i, resname, **gui.active_sidebar_kwargs)

    if not columns:
        raise ValueError(f'cases={cases!r} have no fringe results to export')
    data = np.column_stack([np.asarray(ids, dtype='float64')] + columns)
    fmt = ['%d'] + ['%.8g'] * len(columns)
    np.savetxt(csv_filename, data, delimiter=',', fmt=fmt, header=','.join(headers),
               encoding='utf-8')
    gui.log.info(f'wrote {len(columns)} columns of icases={icases} to {csv_filename}')
    return icases


def _csv_name(name: str) -> str:
    """a CSV header column '<name>(%g)'; commas/newlines would split the column"""
    name = ' '.join(name.replace(',', ';').split())
    return f'{name}(%g)'


def get_group_cells(gui: MainWindow, element_ids: np.ndarray) -> np.ndarray:
    """gets the cell indices of the main grid for a set of element ids"""
    icells = np.where(np.isin(gui.element_ids, element_ids))[0]
    return icells


def get_property_element_ids(gui: MainWindow, property_ids: np.ndarray) -> np.ndarray:
    """gets the element ids with the given property ids (Nastran only)"""
    pids = gui.find_result_by_name('PropertyID', restype='fringe')
    return gui.element_ids[np.isin(pids, property_ids)]


def get_node_xyz(gui: MainWindow) -> np.ndarray:
    """
    Gets the undeformed (nnodes, 3) node locations in grid point order.

    Notes
    -----
    ``gui.xyz_cid0`` (Nastran: basic) is used when it matches the grid, so
    a deflected picture from an earlier ``save_views`` doesn't move the
    points; otherwise the (possibly displaced) grid points.
    """
    npoints = gui.grid.GetNumberOfPoints()
    xyz = getattr(gui, 'xyz_cid0', None)
    if xyz is None or len(xyz) != npoints:
        xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())
    return np.asarray(xyz, dtype='float64')


def get_element_centroids(gui: MainWindow,
                          xyz: Optional[np.ndarray]=None) -> np.ndarray:
    """
    Gets the (ncells, 3) centroids (mean of the cell points) of the main grid.

    Parameters
    ----------
    xyz : (nnodes, 3) float ndarray; default=None -> ``get_node_xyz``
        the point locations

    Notes
    -----
    The centroid is the average of the corner points (not the area
    centroid), so a mid-side node shifts it; NaN for a cell without points.
    """
    if xyz is None:
        xyz = get_node_xyz(gui)
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    counts = np.diff(offsets)
    centroids = np.full((len(counts), 3), np.nan)
    nonempty = counts > 0
    if nonempty.any():
        # empty cells share the next cell's offset, so skipping them keeps
        # each reduceat segment equal to one cell
        sums = np.add.reduceat(xyz[connectivity], offsets[:-1][nonempty], axis=0)
        centroids[nonempty] = sums / counts[nonempty, np.newaxis]
    return centroids


def _case_arrays(gui: MainWindow, icase: int,
                 transform: Optional[int | str]=None,
                 ) -> tuple[str, np.ndarray, Optional[np.ndarray]]:
    """(location, (n, ) fringe, (n, 3) vector or None) of a node/centroid case"""
    obj, (i, resname) = gui.result_cases[icase]
    sidebar_kwargs = (result_options(gui, icase, transform=transform)
                      if transform is not None else None)
    prev_transform = getattr(obj, 'transform', None) if sidebar_kwargs is not None else None
    try:
        if sidebar_kwargs is not None:
            obj.set_sidebar_args(i, resname, **sidebar_kwargs)
        location = obj.get_location(i, resname)
        if location not in {'node', 'centroid'}:
            raise ValueError(f'icase={icase} is at location={location!r}; '
                             "only 'node' and 'centroid' results have values")
        fringe, vector = obj.get_fringe_vector_result(i, resname)
        if fringe is None:
            raise ValueError(f'icase={icase} does not have a fringe result')
        fringe = np.asarray(fringe, dtype='float64')
        if vector is not None:
            vector = np.asarray(vector)
            if vector.ndim != 2 or vector.shape != (len(fringe), 3):
                vector = None
        return location, fringe, vector
    finally:
        if sidebar_kwargs is not None:
            if prev_transform is not None:
                obj.set_sidebar_args(i, resname, transform=prev_transform)
            else:
                obj.set_sidebar_args(i, resname)


def _float_or_none(value: float) -> Optional[float]:
    """NaN -> None (json-friendly)"""
    value = float(value)
    return None if np.isnan(value) else value


def probe_case(gui: MainWindow, icase: int | str,
               node_ids: Optional[np.ndarray]=None,
               element_ids: Optional[np.ndarray]=None,
               xyz: Optional[np.ndarray]=None,
               nnearest: int=1,
               transform: Optional[int | str]=None) -> list[dict[str, Any]]:
    """
    Gets the values of a result case at ids or near points.

    Parameters
    ----------
    icase : int or str
        the result case (see ``find_case``)
    node_ids : (n, ) int ndarray; default=None
        nodes to probe (nodal results only)
    element_ids : (n, ) int ndarray; default=None
        elements to probe; a nodal result gives the nodes of these elements
    xyz : (npoints, 3) float ndarray; default=None
        points (basic); the ``nnearest`` nodes (nodal result) or element
        centroids (centroidal result) closest to each point
    nnearest : int; default=1
        results per xyz point

    Returns
    -------
    rows : list[dict]
        {'node_id' or 'element_id', 'value', 'vector' (3 components, only
        for vector results), 'xyz' (undeformed node or centroid), and for xyz
        queries 'point' (the query index) and 'distance'}; NaN -> None

    Notes
    -----
    The values are the GUI's fringe values (e.g., the magnitude of a
    displacement, the von Mises of a stress case), at the GUI's current
    phase/time step for that case.  Ids that aren't in the model are
    skipped with a warning.
    """
    icase = find_case(gui, icase)
    location, fringe, vector = _case_arrays(gui, icase, transform=transform)
    node_xyz = get_node_xyz(gui)
    if location == 'node':
        ids, points, id_name = gui.node_ids, node_xyz, 'node_id'
    else:
        ids, points, id_name = gui.element_ids, get_element_centroids(gui, node_xyz), 'element_id'

    def row(index: int) -> dict[str, Any]:
        out: dict[str, Any] = {id_name: int(ids[index]),
                               'value': _float_or_none(fringe[index])}
        if vector is not None:
            out['vector'] = [_float_or_none(v) for v in vector[index]]
        out['xyz'] = [_float_or_none(v) for v in points[index]]
        return out

    rows: list[dict[str, Any]] = []
    id_indices = []
    if node_ids is not None and len(node_ids):
        if location != 'node':
            raise ValueError(f'icase={icase} is a centroidal (element) result; '
                             'use element_ids or xyz')
        node_ids = np.unique(np.asarray(node_ids, dtype='int64'))
        inodes = np.where(np.isin(gui.node_ids, node_ids))[0]
        _warn_missing(gui, 'node', node_ids, gui.node_ids[inodes])
        id_indices.append(inodes)
    if element_ids is not None and len(element_ids):
        element_ids = np.unique(np.asarray(element_ids, dtype='int64'))
        icells = get_group_cells(gui, element_ids)
        _warn_missing(gui, 'element', element_ids, gui.element_ids[icells])
        id_indices.append(icells if location == 'centroid'
                          else get_cell_point_ids(gui.grid, icells))
    if id_indices:
        # a node asked for directly and through an element is listed once
        rows.extend(row(index) for index in np.unique(np.concatenate(id_indices)))
    if xyz is not None:
        query = np.atleast_2d(np.asarray(xyz, dtype='float64'))
        if query.shape[1] != 3:
            raise ValueError(f'xyz must be (npoints, 3); shape={query.shape}')
        if nnearest < 1:
            raise ValueError(f'nnearest={nnearest} must be >= 1')
        valid = np.where(np.all(np.isfinite(points), axis=1))[0]
        nnear = min(nnearest, len(valid))
        for ipoint, point in enumerate(query):
            distance = np.linalg.norm(points[valid] - point, axis=1)
            near = np.argsort(distance, kind='stable')[:nnear]
            for inear in near:
                rowi = row(valid[inear])
                rowi['point'] = ipoint
                rowi['distance'] = float(distance[inear])
                rows.append(rowi)
    return rows


def case_stats(gui: MainWindow, icase: int | str,
               element_ids: Optional[np.ndarray]=None,
               property_ids: Optional[np.ndarray]=None,
               clips: Optional[list[str]]=None,
               percentiles: tuple[float, ...]=(50., 90., 99.),
               top: int=5,
               transform: Optional[int | str]=None) -> dict[str, Any]:
    """
    Statistics of a result case over the model or a region.

    Parameters
    ----------
    icase : int or str
        the result case (see ``find_case``)
    element_ids : (n, ) int ndarray; default=None -> all
        only these elements (a nodal result uses their nodes)
    property_ids : (n, ) int ndarray; default=None -> all
        only elements with these properties (Nastran); with element_ids,
        the elements in both
    clips : list[str]; default=None
        only the side kept by these planes (see ``parse_clip``), e.g.
        ['y>0']; tested on the nodes (nodal result) or the element
        centroids (centroidal result)
    percentiles : tuple[float, ...]; default=(50, 90, 99)
        percentiles of the values (NaN ignored)
    top : int; default=5
        the ids of the largest/smallest values

    Returns
    -------
    stats : dict
        location, n (values in the region), nnan, min/max ({'value', 'id'}),
        mean, std, abs_max, percentiles ({'p50': ...}), largest/smallest
        ([{'id', 'value'}]), id_name ('node_id'/'element_id')

    Notes
    -----
    Values are the fringe values (one per node or element; plies/corners
    are already reduced by the GUI case), unweighted by area/volume.
    """
    icase = find_case(gui, icase)
    location, fringe, unused_vector = _case_arrays(gui, icase, transform=transform)
    ncells = gui.grid.GetNumberOfCells()
    is_cell = np.ones(ncells, dtype='bool')
    if element_ids is not None:
        is_cell &= np.isin(gui.element_ids, np.asarray(element_ids, dtype='int64'))
    if property_ids is not None:
        is_cell &= np.isin(gui.element_ids, get_property_element_ids(
            gui, np.asarray(property_ids, dtype='int64')))
    node_xyz = get_node_xyz(gui)
    if location == 'node':
        ids, id_name = gui.node_ids, 'node_id'
        is_filtered = element_ids is not None or property_ids is not None
        index = (get_cell_point_ids(gui.grid, np.where(is_cell)[0]) if is_filtered
                 else np.arange(len(fringe)))
        points = node_xyz[index]
    else:
        ids, id_name = gui.element_ids, 'element_id'
        index = np.where(is_cell)[0]
        points = get_element_centroids(gui, node_xyz)[index]
    if clips:
        index = index[keep_mask(points, clips)]

    values = fringe[index]
    finite = np.isfinite(values)
    out: dict[str, Any] = {'icase': icase, 'location': location, 'id_name': id_name,
                           'n': int(len(values)), 'nnan': int((~finite).sum())}
    if not finite.any():
        out['note'] = 'no finite values in the region'
        return out
    index, values = index[finite], values[finite]
    order = np.argsort(values, kind='stable')
    imin, imax = order[0], order[-1]
    out.update({
        'min': {'value': float(values[imin]), 'id': int(ids[index[imin]])},
        'max': {'value': float(values[imax]), 'id': int(ids[index[imax]])},
        'mean': float(values.mean()),
        'std': float(values.std()),
        'abs_max': float(np.abs(values).max()),
        'percentiles': {f'p{pct:g}': float(np.percentile(values, pct)) for pct in percentiles},
        'largest': [{'id': int(ids[index[i]]), 'value': float(values[i])}
                    for i in order[::-1][:top]],
        'smallest': [{'id': int(ids[index[i]]), 'value': float(values[i])}
                     for i in order[:top]],
    })
    return out


def get_neighbor_cells(gui: MainWindow, icells: np.ndarray, rings: int=1) -> np.ndarray:
    """
    Gets the cells that share a point with ``icells``, ``rings`` times over.

    Parameters
    ----------
    icells : (n, ) int ndarray
        0-based cell indices of the main grid
    rings : int; default=1
        0 : icells only; 1 : + the cells touching them; 2 : + the next ring

    Returns
    -------
    icells : (m, ) int ndarray
        sorted cell indices, including the input cells
    """
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    cell_of_point = np.repeat(np.arange(len(offsets) - 1), np.diff(offsets))
    current = np.unique(np.asarray(icells, dtype='int64'))
    for unused_ring in range(rings):
        points = np.unique(connectivity[np.isin(cell_of_point, current)])
        current = np.unique(cell_of_point[np.isin(connectivity, points)])
    return current


def get_point_cells(gui: MainWindow, ipoints: np.ndarray) -> np.ndarray:
    """gets the sorted 0-based cells that use any of the 0-based points"""
    cells = gui.grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    cell_of_point = np.repeat(np.arange(len(offsets) - 1), np.diff(offsets))
    return np.unique(cell_of_point[np.isin(connectivity, np.asarray(ipoints, dtype='int64'))])


def _map_sparse_values(gui: MainWindow, location: str,
                       values: np.ndarray,
                       ids: Optional[Iterable[int]],
                       fill_value: Any=np.nan) -> np.ndarray:
    """Maps ``values`` onto the full GUI node or element array when ``ids`` is given."""
    if location not in {'node', 'centroid'}:
        raise ValueError(f"location={location!r}; use 'node' or 'centroid'")
    all_ids = gui.node_ids if location == 'node' else gui.element_ids
    nexpected = len(all_ids)
    arr = np.asarray(values)
    if ids is None:
        if arr.shape[0] != nexpected:
            raise ValueError(f'values has shape {arr.shape}; expected leading dimension '
                             f'{nexpected} for location={location!r}')
        return arr
    id_arr = np.asarray(list(ids), dtype='int64').ravel()
    if len(id_arr) != arr.shape[0]:
        raise ValueError(f'len(ids)={len(id_arr)} != len(values)={arr.shape[0]}')
    out_shape = (nexpected, ) + arr.shape[1:]
    out = np.full(out_shape, fill_value, dtype=arr.dtype)
    id_to_idx = {int(gid): idx for idx, gid in enumerate(all_ids)}
    for k, gid in enumerate(id_arr):
        idx = id_to_idx.get(int(gid))
        if idx is not None:
            out[idx] = arr[k]
    return out


def add_fringe_case(gui: MainWindow, title: str, values: np.ndarray, location: str,
                    data_format: Optional[str]=None, folder: str='Custom',
                    ids: Optional[Iterable[int]]=None,
                    colormap: str='', subcase_id: int=0) -> int:
    """
    Adds a fringe result case (e.g., a derived or envelope value).

    Parameters
    ----------
    title : str
        the sidebar name and legend title
    values : (n, ) float ndarray
        one value per node (location='node', ``gui.node_ids`` order) or per
        element (location='centroid', ``gui.element_ids`` order), or one per
        entry in ``ids`` when ``ids`` is given; NaN for none
    location : str
        'node' or 'centroid'
    data_format : str; default=None -> GUI default
        legend format, e.g. '%.3g'; use '%.0f' for whole numbers ('%d' on
        the float values aborts the process when the legend is drawn)
    folder : str; default='Custom'
        the results sidebar folder
    ids : iterable[int]; default=None
        optional node/element ids corresponding to ``values`` (unlisted ids
        are filled with NaN)
    colormap : str; default=''
        optional colormap name
    subcase_id : int; default=0
        subcase id metadata

    Returns
    -------
    icase : int
        the new case (use with ``save_views(icase=...)``/``find_case``)
    """
    values = _map_sparse_values(gui, location, np.asarray(values, dtype='float64'),
                                ids, fill_value=np.nan)
    if values.ndim != 1:
        raise ValueError(f'values must be 1D; got shape {values.shape}')
    res = GuiResult(subcase_id, header=title, title=title, location=location, scalar=values,
                    data_format=data_format, colormap=colormap)
    icases = gui.load_actions.add_results([(folder, [(title, res)])])
    return icases[0]


def add_categorical_case(gui: MainWindow, title: str,
                         values: Iterable[Any], location: str,
                         labels: Optional[dict[int, str]]=None,
                         ids: Optional[Iterable[int]]=None,
                         mask_value: int=-1,
                         colormap: str='',
                         folder: str='Custom',
                         subcase_id: int=0) -> int:
    """
    Adds a categorical (name-in-legend) fringe result case.

    Parameters
    ----------
    title : str
        sidebar name and legend title
    values : (n, ) int or str sequence/ndarray
        integer codes (with ``labels={code: name}``) or string/object category
        names (mapped automatically to 0..K-1; ``None``/``''`` become ``mask_value``)
    location : str
        'node' or 'centroid'
    labels : dict[int, str]; default=None
        code -> label mapping (required when ``values`` are ints; auto-built
        when ``values`` are strings)
    ids : iterable[int]; default=None
        optional node/element ids corresponding to ``values`` (unlisted ids
        get ``mask_value``)
    mask_value : int; default=-1
        integer code for missing/blank entries
    colormap : str; default=''
        optional colormap name
    folder : str; default='Custom'
        results sidebar folder
    subcase_id : int; default=0
        subcase id metadata

    Returns
    -------
    icase : int
        the new case id
    """
    raw = np.asarray(list(values))
    if raw.dtype.kind in 'iu':
        codes = raw.astype('int64')
        if labels is None:
            unique_codes = [int(c) for c in np.unique(codes) if int(c) != int(mask_value)]
            labels = {c: str(c) for c in unique_codes}
    else:
        name_to_code: dict[str, int] = {}
        codes = np.full(len(raw), int(mask_value), dtype='int64')
        for k, val in enumerate(raw):
            if val is None:
                continue
            sval = str(val)
            if sval == '' or sval.lower() == 'nan':
                continue
            if sval not in name_to_code:
                code = len(name_to_code)
                if code == int(mask_value):
                    code += 1
                name_to_code[sval] = code
            codes[k] = name_to_code[sval]
        labels = {code: name for name, code in name_to_code.items()}

    full_codes = _map_sparse_values(gui, location, codes, ids, fill_value=int(mask_value))
    res = GuiResult(subcase_id, header=title, title=title, location=location,
                    scalar=full_codes, mask_value=int(mask_value),
                    data_format='%i', colormap=colormap, labels=labels)
    icases = gui.load_actions.add_results([(folder, [(title, res)])])
    return icases[0]


def add_vector_case(gui: MainWindow, title: str, vectors: np.ndarray,
                    location: str='node',
                    scalar: Optional[np.ndarray]=None,
                    deflects: bool=False,
                    ids: Optional[Iterable[int]]=None,
                    data_format: Optional[str]=None,
                    colormap: str='',
                    folder: str='Custom',
                    subcase_id: int=0,
                    dim_max: Optional[float]=None) -> int:
    """
    Adds a 3-component vector result case (usable as ``icase_vector`` and,
    when ``deflects=True`` on ``location='node'``, as ``icase_disp``).

    Parameters
    ----------
    title : str
        sidebar name and legend title
    vectors : (n, 3) float ndarray
        vector components in basic coordinates
    location : str; default='node'
        'node' or 'centroid'
    scalar : (n, ) float ndarray; default=None -> vector magnitude
        optional scalar fringe paired with the vectors
    deflects : bool; default=False
        allow this case to deflect the mesh (nodal cases only)
    ids : iterable[int]; default=None
        optional node/element ids corresponding to ``vectors``
    data_format : str; default=None
        legend format string
    colormap : str; default=''
        optional colormap name
    folder : str; default='Custom'
        results sidebar folder
    subcase_id : int; default=0
        subcase id metadata
    dim_max : float; default=None -> model bounding-box diagonal
        reference length used to compute default arrow/deflection scale

    Returns
    -------
    icase : int
        the new case id
    """
    vec_arr = np.asarray(vectors, dtype='float64')
    if vec_arr.ndim != 2 or vec_arr.shape[1] != 3:
        raise ValueError(f'vectors must have shape (n, 3); got {vec_arr.shape}')
    full_vec = _map_sparse_values(gui, location, vec_arr, ids, fill_value=np.nan)
    full_scalar = None
    if scalar is not None:
        full_scalar = _map_sparse_values(
            gui, location, np.asarray(scalar, dtype='float64'), ids, fill_value=np.nan)
    node_xyz = get_node_xyz(gui)
    xyz = node_xyz if location == 'node' else get_element_centroids(gui, node_xyz)
    if dim_max is None:
        dim_max = float(np.linalg.norm(node_xyz.max(axis=0) - node_xyz.min(axis=0))) if len(node_xyz) else 1.0
    res = VectorGuiResult(
        subcase_id, header=title, title=title, location=location,
        vectors=full_vec, scalar=full_scalar, xyz=xyz, deflects=deflects,
        dim_max=dim_max, data_format=data_format, colormap=colormap)
    icases = gui.load_actions.add_results([(folder, [(title, res)])])
    return icases[0]


def add_multi_step_cases(gui: MainWindow, folder: str,
                         steps: dict[str, np.ndarray] | Iterable[tuple[str, np.ndarray]],
                         location: str,
                         title_prefix: str='',
                         data_format: Optional[str]=None,
                         colormap: str='',
                         ids: Optional[Iterable[int]]=None,
                         subcase_id: int=0) -> list[int]:
    """
    Adds a sequence of step/band/frequency fringe cases into one sidebar folder
    in a single ``add_results`` call.

    Parameters
    ----------
    folder : str
        sidebar folder name (e.g., 'SEA / g rms' or 'Zonal Random')
    steps : dict[str, ndarray] or iterable of (step_label, values)
        ordered step labels and 1D value arrays
    location : str
        'node' or 'centroid'
    title_prefix : str; default=''
        optional prefix prepended to each legend title (e.g., ``'SPL; '``)
    data_format : str; default=None
        legend format string
    colormap : str; default=''
        optional colormap name
    ids : iterable[int]; default=None
        optional node/element ids shared by every step
    subcase_id : int; default=0
        subcase id metadata

    Returns
    -------
    icases : list[int]
        the added case ids in step order
    """
    items = list(steps.items()) if isinstance(steps, dict) else list(steps)
    if not items:
        raise ValueError('steps must be non-empty')
    children: list[tuple[str, GuiResult]] = []
    for label, vals in items:
        full_vals = _map_sparse_values(
            gui, location, np.asarray(vals, dtype='float64'), ids, fill_value=np.nan)
        title = f'{title_prefix}{label}' if title_prefix else str(label)
        res = GuiResult(subcase_id, header=title, title=title, location=location,
                        scalar=full_vals, data_format=data_format, colormap=colormap)
        children.append((str(label), res))
    return gui.load_actions.add_results([(folder, children)])


def envelope_values(gui: MainWindow, icases: list[int | str],
                    mode: str='absmax') -> tuple[str, np.ndarray, np.ndarray]:
    """
    The envelope of several result cases at each node or element.

    Parameters
    ----------
    icases : list[int or str]
        the cases (see ``find_case``); all at the same location (all nodal or
        all centroidal) and usually the same quantity (e.g., von Mises of
        every load case)
    mode : str; default='absmax'
        'max', 'min', or 'absmax' (the signed value with the largest |value|)

    Returns
    -------
    location : str
        'node' or 'centroid'
    values : (n, ) float ndarray
        the envelope (NaN where every case is NaN)
    icase_controlling : (n, ) int ndarray
        the case that sets each value (-1 where every case is NaN)
    """
    if mode not in ENVELOPE_MODES:
        raise ValueError(f'mode={mode!r} not in {ENVELOPE_MODES}')
    if len(icases) < 1:
        raise ValueError('icases is empty')
    icases2 = [find_case(gui, icase) for icase in icases]
    locations = set()
    columns = []
    for icase in icases2:
        location, fringe, unused_vector = _case_arrays(gui, icase)
        locations.add(location)
        columns.append(fringe)
    if len(locations) > 1:
        raise ValueError(f'the cases are at different locations {sorted(locations)}; '
                         'use all nodal or all centroidal cases')
    location = locations.pop()
    stack = np.column_stack(columns)
    all_nan = np.isnan(stack).all(axis=1)
    if mode == 'max':
        key = np.where(np.isnan(stack), -np.inf, stack)
        icolumn = key.argmax(axis=1)
    elif mode == 'min':
        key = np.where(np.isnan(stack), np.inf, stack)
        icolumn = key.argmin(axis=1)
    else:
        key = np.where(np.isnan(stack), -1., np.abs(stack))
        icolumn = key.argmax(axis=1)
    values = stack[np.arange(len(stack)), icolumn]
    icase_controlling = np.asarray(icases2)[icolumn]
    values[all_nan] = np.nan
    icase_controlling[all_nan] = -1
    return location, values, icase_controlling


def controlling_labels(gui: MainWindow, icases: list[int | str],
                       by: str='auto') -> tuple[str, dict[int, int]]:
    """
    The number that stands for each enveloped case in the controlling-case
    fringe.

    Parameters
    ----------
    icases : list[int or str]
        the enveloped cases (see ``find_case``)
    by : str; default='auto'
        'icase' : the icase number
        'subcase' : the subcase id (the cases must be in different subcases)
        'index' : the 1-based position in icases (e.g., the mode number when
                  icases are modes 1-n)
        'auto' : 'subcase' if the subcases differ, else 'index'

    Returns
    -------
    by : str
        the resolved choice
    labels : dict[int, int]
        {icase: the fringe value}
    """
    if by not in CONTROLLING_BY:
        raise ValueError(f'by={by!r} not in {CONTROLLING_BY}')
    icases2 = [find_case(gui, icase) for icase in icases]
    info = get_case_info(gui)
    subcase_ids = [info[icase]['subcase_id'] for icase in icases2]
    is_unique_subcase = len(set(subcase_ids)) == len(subcase_ids)
    if by == 'auto':
        by = 'subcase' if is_unique_subcase else 'index'
    if by == 'subcase' and not is_unique_subcase:
        raise ValueError(f'by=subcase: the cases share subcases {subcase_ids}; '
                         "use 'index' or 'icase'")
    if by == 'icase':
        labels = {icase: icase for icase in icases2}
    elif by == 'subcase':
        labels = dict(zip(icases2, subcase_ids))
    else:
        labels = {icase: index + 1 for index, icase in enumerate(icases2)}
    return by, labels


def envelope_summary(gui: MainWindow, icases: list[int | str], mode: str='absmax',
                     element_ids: Optional[np.ndarray]=None,
                     by: str='auto') -> list[dict[str, Any]]:
    """
    Which case governs the envelope where, as a table (e.g., which load case
    sizes how much of the structure).

    Parameters
    ----------
    icases : list[int or str]
        the cases to envelope (see ``envelope_values``)
    mode : str; default='absmax'
        'max', 'min', or 'absmax'
    element_ids : (n, ) int ndarray; default=None -> all
        only count these elements (centroidal results; a nodal result
        counts the nodes of these elements)
    by : str; default='auto'
        the label column (see ``controlling_labels``)

    Returns
    -------
    rows : list[dict]
        one per case that governs somewhere, sorted by count (largest
        first): {label, icase, subcase_id, title, path, count, fraction,
        max_abs (the largest |envelope| it sets), id (the node/element
        id of max_abs)}
    """
    location, values, controlling = envelope_values(gui, icases, mode=mode)
    by, labels = controlling_labels(gui, icases, by=by)
    ids = np.asarray(gui.node_ids if location == 'node' else gui.element_ids)
    keep = np.ones(len(values), dtype=bool)
    if element_ids is not None:
        icells = get_group_cells(gui, np.asarray(element_ids))
        if location == 'node':
            keep[:] = False
            keep[get_cell_point_ids(gui.grid, icells)] = True
        else:
            keep[:] = False
            keep[icells] = True
    keep &= controlling >= 0
    nkeep = int(keep.sum())
    info = get_case_info(gui)
    rows = []
    for icase in np.unique(controlling[keep]):
        mask = keep & (controlling == icase)
        abs_values = np.abs(values[mask])
        imax = int(np.argmax(abs_values))
        icase = int(icase)
        rows.append({
            'label': labels[icase], 'icase': icase,
            'subcase_id': info[icase]['subcase_id'],
            'title': info[icase]['title'], 'path': info[icase]['path'],
            'count': int(mask.sum()), 'fraction': float(mask.sum() / max(nkeep, 1)),
            'max_abs': float(abs_values[imax]), 'id': int(ids[mask][imax]),
        })
    rows.sort(key=lambda row: -row['count'])
    return rows


def envelope_case(gui: MainWindow, icases: list[int | str], mode: str='absmax',
                  title: Optional[str]=None, data_format: Optional[str]=None,
                  folder: str='Custom', controlling_by: str='icase') -> tuple[int, int]:
    """
    Adds the envelope of several cases as a fringe case, plus a case with the
    controlling case at each node/element (``envelope_values``).

    Parameters
    ----------
    icases : list[int or str]
        the cases to envelope (see ``envelope_values``)
    mode : str; default='absmax'
        'max', 'min', or 'absmax'
    title : str; default=None -> '<mode> of <legend title of the first case> (n cases)'
        the sidebar name and legend title of the envelope
    data_format : str; default=None -> GUI default
        legend format of the envelope, e.g. '%.3g'
    folder : str; default='Custom'
        the results sidebar folder
    controlling_by : str; default='icase'
        the number shown in the controlling-case fringe: 'icase',
        'subcase', 'index' (1-based position in icases), or 'auto' (see
        ``controlling_labels``)

    Returns
    -------
    icase_envelope : int
        the envelope case
    icase_controlling : int
        the controlling-case case (NaN where every case is NaN)

    Notes
    -----
    With controlling_by='icase', ``get_case_titles`` turns the fringe values
    into names; ``envelope_summary`` tabulates them.
    """
    location, values, controlling = envelope_values(gui, icases, mode=mode)
    by, labels = controlling_labels(gui, icases, by=controlling_by)
    if title is None:
        obj, (i, resname) = gui.result_cases[find_case(gui, icases[0])]
        title = f'{mode} of {obj.get_legend_title(i, resname)} ({len(icases)} cases)'
    icase_envelope = add_fringe_case(gui, title, values, location,
                                     data_format=data_format, folder=folder)
    controlling_values = np.full(len(controlling), np.nan)
    for icase, label in labels.items():
        controlling_values[controlling == icase] = label
    icase_controlling = add_fringe_case(
        gui, f'{title}: controlling {by}', controlling_values, location,
        data_format='%.0f', folder=folder)
    return icase_envelope, icase_controlling


def match_case(gui: MainWindow, icase: int | str, icases: Iterable[int]) -> int:
    """
    Finds the same result (title and sidebar path) among other cases, e.g.
    the rev B case that matches a rev A case.

    Parameters
    ----------
    icase : int or str
        the case to match (see ``find_case``)
    icases : list[int]
        the cases to search (e.g., from ``headless.load_results``)

    Returns
    -------
    icase_match : int
        the case in icases with the same title and path (the
        '<file>-Results' root of the path is ignored); else the one with the
        same title and subcase at the same position among the cases of its
        file with that title and subcase

    Raises
    ------
    ValueError
        no case or several cases match

    Notes
    -----
    The fallback handles labels that differ between the files, e.g. an
    op2 without the eigenvalue table shows 'freq = 0 Hz' in its paths.
    """
    def split_root(icasei: int) -> tuple[str, str]:
        parts = info[icasei]['path'].split(' / ')
        if parts and parts[0].endswith('-Results'):
            return parts[0], ' / '.join(parts[1:])
        return '', ' / '.join(parts)

    def peers(icases_search: Iterable[int], icase_ref: int) -> list[int]:
        """cases with the same title and subcase as icase_ref, in order"""
        ref = info[icase_ref]
        return sorted(int(icasei) for icasei in icases_search
                      if info[icasei]['title'] == ref['title'] and
                      info[icasei]['subcase_id'] == ref['subcase_id'])

    info = get_case_info(gui)
    icase = find_case(gui, icase)
    searched = [int(icasei) for icasei in icases if icasei in info and icasei != icase]
    root0, path0 = split_root(icase)
    matches = [icasei for icasei in searched
               if info[icasei]['title'] == info[icase]['title'] and split_root(icasei)[1] == path0]
    if len(matches) == 1:
        return matches[0]

    # same title/subcase at the same position within its own results file
    same_file = [icasei for icasei in info if split_root(icasei)[0] == root0]
    peers_a = peers(same_file, icase)
    peers_b = peers(searched, icase)
    if len(peers_a) == len(peers_b) and peers_b:
        return peers_b[peers_a.index(icase)]
    raise ValueError(f'icase={icase} ({info[icase]["path"] or info[icase]["title"]}) matches '
                     f'{len(matches)} cases by path and {len(peers_b)} (vs {len(peers_a)}) by '
                     'title/subcase in the searched cases; pass the case explicitly')


def calculator_case(gui: MainWindow, expression: str, title: str,
                    variables: Optional[dict[str, int | str]]=None,
                    default_location: str='node',
                    data_format: Optional[str]=None) -> int:
    """
    Adds a fringe case from an expression of other cases using the GUI's
    Result Calculator (``gui.calculator_obj``; menu Tools > Result Calculator).

    Parameters
    ----------
    expression : str
        a calculator expression of results (``r<icase>``), the model
        variables (x, y, z, nid, eid, pid, mid), the names in ``variables``, and the
        calculator functions (sqrt, abs, maximum, where, max, ...); lines of
        'name = expr' may come first, e.g. 'sqrt(oxx**2 + oyy**2)'
    title : str
        the sidebar name and legend title
    variables : dict[name, case]; default=None
        names for result cases (icase or text, see ``find_case``), e.g.
        {'a': 'von Mises; Subcase 1', 'b': 25}; they're local to this
        expression (not added to the calculator's user variables)
    default_location : str; default='node'
        the location when the expression only has constants
        ('node', 'centroid')
    data_format : str; default=None -> '%.2f' ('%i' for ints)
        legend format, e.g. '%.4g'

    Returns
    -------
    icase : int
        the new case, in the 'Calculator' results folder

    Raises
    ------
    ValueError
        a bad expression/variable name, unknown case, nodal and elemental
        results mixed, or a complex/wrong-size result

    Notes
    -----
    A result is its fringe: a vector result (displacement, forces) is its
    magnitude, so ``b - a`` of two displacements is the change in the
    magnitude, not the magnitude of the change.  Each call adds a case.
    """
    lines = []
    for name, case in (variables or {}).items():
        lines.append(f'{name} = r{find_case(gui, case)}')
    lines.append(expression.strip())
    return gui.calculator_obj.calculate(
        '\n'.join(lines), title, default_location=default_location,
        data_format=data_format, show=False, show_msg=False,
        fringe_only=True)


def difference_case(gui: MainWindow, case_a: int | str, case_b: int | str,
                    title: Optional[str]=None, relative: bool=False,
                    data_format: Optional[str]=None) -> int:
    """
    Adds the difference B - A of two fringe cases (e.g., the same result
    from two results files; see ``headless.load_results`` and
    ``match_case``) through the GUI's Result Calculator.

    Parameters
    ----------
    case_a / case_b : int or str
        the cases (see ``find_case``); both nodal or both elemental
    title : str; default=None -> 'B - A: <legend title of A>'
        the sidebar name and legend title
    relative : bool; default=False
        False : B - A
        True : 100 * (B - A) / max(|A|), a percent of the largest |A|
               (dividing by A at each node/element blows up where A ~ 0)
    data_format : str; default=None -> GUI default
        legend format, e.g. '%.4g'

    Returns
    -------
    icase : int
        the difference case, in the 'Calculator' results folder

    Notes
    -----
    A vector result is its magnitude (see ``calculator_case``).
    """
    icase_a = find_case(gui, case_a)
    icase_b = find_case(gui, case_b)
    expression = '100. * (b - a) / max(abs(a))' if relative else 'b - a'
    if title is None:
        obj, (i, resname) = gui.result_cases[icase_a]
        title_a = obj.get_legend_title(i, resname)
        title =f"B - A{' (% of max |A|)' if relative else ''}: {title_a}"
    return calculator_case(gui, expression, title, variables={'a': icase_a, 'b': icase_b},
                           data_format=data_format)


def get_id_groups(gui: MainWindow, by: str) -> dict[str, np.ndarray]:
    """
    Element groups by 'property', 'material', or 'element_type'.

    Parameters
    ----------
    by : str
        'property', 'material', or 'element_type'

    Returns
    -------
    groups : dict[str, (n, ) int ndarray]
        - ``by='property'``: ``{'property 10': element ids, ...}`` sorted by id
        - ``by='material'``: ``{'material 1': element ids, ...}`` sorted by id
          (includes every layer of multi-layer composites / PSHELL MID1-4)
        - ``by='element_type'``: ``{'CQUAD4': element ids, ...}`` sorted by type
        Elements without an id (0 or NaN) are left out.
    """
    if by == 'element_type':
        et_groups = _get_element_type_index_groups(gui)
        all_eids = np.asarray(gui.element_ids, dtype='int64')
        return {
            str(etype): np.unique(all_eids[ielements]).astype('int64')
            for etype, ielements in sorted(et_groups.items())
            if len(ielements)
        }

    if by == 'material':
        group_actions = getattr(gui, 'group_actions', None)
        if group_actions is not None and hasattr(group_actions, '_get_element_property_material_ids'):
            element_ids, unused_pids, mids = group_actions._get_element_property_material_ids()
            if mids.size > 0:
                element_ids = np.asarray(element_ids, dtype='int64')
                groups: dict[str, np.ndarray] = {}
                for mid in np.unique(mids):
                    if mid <= 0:
                        continue
                    mask = (mids == mid).any(axis=1)
                    groups[f'material {int(mid)}'] = np.unique(element_ids[mask]).astype('int64')
                return groups

    result_names = {'property': ('PropertyID', 'property'), 'material': ('MaterialID', 'material')}
    if by not in result_names:
        raise ValueError(f"by={by!r}; use 'property', 'material', or 'element_type'")
    result_name, label = result_names[by]
    try:
        ids = np.asarray(gui.find_result_by_name(result_name, restype='fringe'))
    except RuntimeError:
        raise ValueError(f'the model has no {result_name!r} result') from None
    if ids.ndim == 2:
        groups = {}
        for idi in np.unique(ids):
            if idi == 0 or not np.isfinite(idi):
                continue
            groups[f'{label} {int(idi)}'] = gui.element_ids[(ids == idi).any(axis=1)]
        return groups
    groups = {}
    for idi in np.unique(ids):
        if idi == 0 or not np.isfinite(idi):
            continue
        groups[f'{label} {int(idi)}'] = gui.element_ids[ids == idi]
    return groups


def _warn_missing(gui: MainWindow, name: str, ids: np.ndarray, found_ids: np.ndarray) -> None:
    """logs the ids that aren't in the model"""
    missing = np.setdiff1d(ids, found_ids)
    if len(missing):
        gui.log.warning(f'{len(missing)} {name} ids are not in the model; '
                        f'skipping {missing[:20].tolist()}')


def get_current_fringe_case(gui: MainWindow) -> Optional[int]:
    """the result case the GUI shows as a fringe (None: plain geometry)"""
    icase = gui.icase_fringe
    if icase is None or icase not in gui.result_cases:
        return None
    if not gui.grid_mapper.GetScalarVisibility():
        return None
    return icase


# VTK shell cell types -> number of corner points (the first points of the cell)
_SHELL_CORNERS = {5: 3, 9: 4, 22: 3, 23: 4, 28: 4, 34: 3}  # tri, quad, quadratic, biquadratic


def shell_normal_check(gui: MainWindow,
                       element_ids: Optional[np.ndarray]=None) -> dict[str, Any]:
    """
    Finds shell elements whose normal is flipped relative to their
    neighbors (topologically: two shells sharing an edge traverse it in the
    same direction).

    Parameters
    ----------
    element_ids : (n, ) int ndarray; default=None -> every shell
        only check these elements

    Returns
    -------
    check : dict
        - nshells : the shells checked
        - npatches : connected patches (shells joined by edges on exactly 2
          shells)
        - flipped_element_ids : (m, ) int ndarray; the minority orientation
          of each patch (a tie flags the side without the patch's lowest
          element id)
        - patch : (ncells, ) float ndarray; the patch number of each cell
          (NaN for non-shells), for a fringe
        - is_flipped : (ncells, ) float ndarray; 1 flipped, 0 not, NaN
          non-shell, for a fringe (``add_fringe_case``)
        - nconflicts : shared edges that can't be made consistent
          (a non-orientable patch, e.g. a Mobius strip; 0 normally)
        - patches : [{'patch', 'nshells', 'nflipped', 'min_element_id'}]
          largest first

    Notes
    -----
    - Edges on 3+ shells (T-joints, e.g. a spar web on a skin) separate the
      patches: there's no "right" relative normal there.
    - The check is topological, so it works across folds and curvature;
      it doesn't say which way a patch should point (e.g. outward).
    - A flipped normal reverses PLOAD4 pressure and swaps composite
      top/bottom (Z1/Z2) results.
    - Mid-side nodes are ignored (the corners define the normal).
    """
    grid = gui.grid
    ncells = grid.GetNumberOfCells()
    cell_types = vtk_to_numpy(get_cell_types_array(grid)).astype('int64')
    cells = grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    ncorners = np.array([_SHELL_CORNERS.get(int(cell_type), 0) for cell_type in cell_types])
    is_shell = ncorners > 0
    if element_ids is not None:
        is_shell &= np.isin(gui.element_ids, np.asarray(element_ids, dtype='int64'))
    ishells = np.where(is_shell)[0]

    patch = np.full(ncells, np.nan)
    is_flipped = np.full(ncells, np.nan)
    out: dict[str, Any] = {'nshells': int(len(ishells)), 'npatches': 0,
                           'flipped_element_ids': np.zeros(0, dtype='int64'),
                           'patch': patch, 'is_flipped': is_flipped,
                           'nconflicts': 0, 'patches': []}
    if not len(ishells):
        return out

    # directed corner edges (a -> b) of each shell
    edge_cells = []
    edge_a = []
    edge_b = []
    for ncorner in (3, 4):
        icells = ishells[ncorners[ishells] == ncorner]
        if not len(icells):
            continue
        corners = connectivity[offsets[icells][:, np.newaxis] + np.arange(ncorner)]
        for icorner in range(ncorner):
            edge_cells.append(icells)
            edge_a.append(corners[:, icorner])
            edge_b.append(corners[:, (icorner + 1) % ncorner])
    edge_cells = np.concatenate(edge_cells)
    edge_a = np.concatenate(edge_a)
    edge_b = np.concatenate(edge_b)
    forward = edge_a < edge_b  # traversed low -> high
    low = np.minimum(edge_a, edge_b)
    high = np.maximum(edge_a, edge_b)

    # manifold edges: exactly 2 shells
    order = np.lexsort((high, low))
    low, high, forward, edge_cells = low[order], high[order], forward[order], edge_cells[order]
    is_new = np.ones(len(low), dtype='bool')
    is_new[1:] = (low[1:] != low[:-1]) | (high[1:] != high[:-1])
    starts = np.where(is_new)[0]
    counts = np.diff(np.append(starts, len(low)))
    pairs = starts[counts == 2]
    cell1 = edge_cells[pairs]
    cell2 = edge_cells[pairs + 1]
    # the same direction on both shells = opposite normals
    differ = forward[pairs] == forward[pairs + 1]
    keep = cell1 != cell2  # a degenerate shell can repeat an edge
    cell1, cell2, differ = cell1[keep], cell2[keep], differ[keep]

    # local shell numbering for the graph
    local = np.full(ncells, -1, dtype='int64')
    local[ishells] = np.arange(len(ishells))
    row = local[cell1]
    col = local[cell2]
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import breadth_first_order, connected_components

    nshells = len(ishells)
    graph = coo_matrix((np.ones(2 * len(row)), (np.concatenate([row, col]),
                                                 np.concatenate([col, row]))),
                       shape=(nshells, nshells)).tocsr()
    npatches, labels = connected_components(graph, directed=False)

    # one BFS from a virtual root joined to the first shell of each patch
    first = np.unique(labels, return_index=True)[1]
    root = nshells
    rows2 = np.concatenate([row, col, np.full(npatches, root)])
    cols2 = np.concatenate([col, row, first])
    tree_graph = coo_matrix((np.ones(len(rows2)), (rows2, cols2)),
                            shape=(nshells + 1, nshells + 1)).tocsr()
    bfs_order, predecessors = breadth_first_order(tree_graph, root, directed=True,
                                                  return_predecessors=True)
    # does the tree edge (predecessor -> shell) flip the orientation?
    nkey = nshells + 1
    edge_keys = np.concatenate([row * nkey + col, col * nkey + row])
    edge_differ = np.concatenate([differ, differ])
    key_order = np.argsort(edge_keys)
    edge_keys, edge_differ = edge_keys[key_order], edge_differ[key_order]
    tree_nodes = bfs_order[1:]
    tree_preds = predecessors[tree_nodes]
    flip = np.zeros(nshells + 1, dtype='int64')
    is_edge = tree_preds != root
    tree_keys = tree_preds[is_edge] * nkey + tree_nodes[is_edge]
    flip[tree_nodes[is_edge]] = edge_differ[np.searchsorted(edge_keys, tree_keys)]
    parity = np.zeros(nshells + 1, dtype='int64')
    for node, pred in zip(tree_nodes.tolist(), tree_preds.tolist()):
        parity[node] = parity[pred] ^ flip[node]
    parity = parity[:nshells]
    nconflicts = int(((parity[row] ^ parity[col]) != differ.astype('int64')).sum())

    eids = np.asarray(gui.element_ids)[ishells]
    flipped_local = np.zeros(nshells, dtype='bool')
    patch_rows = []
    for ipatch in range(npatches):
        members = np.where(labels == ipatch)[0]
        nodd = int(parity[members].sum())
        neven = len(members) - nodd
        if nodd != neven:
            minority = 1 if nodd < neven else 0
        else:  # tie: flag the side without the lowest element id
            minority = 1 - parity[members[np.argmin(eids[members])]]
        is_minority = parity[members] == minority
        flipped_local[members[is_minority]] = True
        patch_rows.append({'patch': ipatch, 'nshells': int(len(members)),
                           'nflipped': int(is_minority.sum()),
                           'min_element_id': int(eids[members].min())})
    patch[ishells] = labels
    is_flipped[ishells] = flipped_local
    out.update({
        'npatches': int(npatches),
        'flipped_element_ids': np.sort(eids[flipped_local]),
        'nconflicts': nconflicts,
        'patches': sorted(patch_rows, key=lambda row: -row['nshells']),
    })
    return out


HOTSPOT_MODES = ('abs', 'max', 'min')
HOTSPOT_CLUSTER_MODES = ('radius', 'property', 'connected')


def _candidate_connected_components(gui: MainWindow, location: str,
                                    cand_idx: np.ndarray) -> list[np.ndarray]:
    """
    Groups candidate node or cell indices into mesh-connected components
    (two cells are connected if they share a node; two nodes are connected
    if they belong to a common cell).
    """
    if len(cand_idx) == 0:
        return []
    cand_set = {int(idx): pos for pos, idx in enumerate(cand_idx.tolist())}
    ncand = len(cand_idx)
    adj: list[list[int]] = [[] for _ in range(ncand)]

    grid = gui.grid
    if location == 'centroid':
        node_to_cands: dict[int, list[int]] = {}
        for pos, icell in enumerate(cand_idx.tolist()):
            cell = grid.GetCell(icell)
            for j in range(cell.GetNumberOfPoints()):
                pid = int(cell.GetPointId(j))
                node_to_cands.setdefault(pid, []).append(pos)
        for positions in node_to_cands.values():
            if len(positions) > 1:
                first = positions[0]
                for other in positions[1:]:
                    adj[first].append(other)
                    adj[other].append(first)
    else:
        ncells = grid.GetNumberOfCells()
        for icell in range(ncells):
            cell = grid.GetCell(icell)
            hit = []
            for j in range(cell.GetNumberOfPoints()):
                pos = cand_set.get(int(cell.GetPointId(j)))
                if pos is not None:
                    hit.append(pos)
            if len(hit) > 1:
                first = hit[0]
                for other in hit[1:]:
                    adj[first].append(other)
                    adj[other].append(first)

    visited = np.zeros(ncand, dtype='bool')
    components: list[np.ndarray] = []
    for start in range(ncand):
        if visited[start]:
            continue
        stack = [start]
        visited[start] = True
        comp = []
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nxt in adj[cur]:
                if not visited[nxt]:
                    visited[nxt] = True
                    stack.append(nxt)
        components.append(np.asarray(comp, dtype='int64'))
    return components


def find_hotspots(
    gui: MainWindow,
    icase: int | str,
    n_hotspots: int=5,
    *,
    mode: str='abs',
    cluster_by: str='radius',
    radius: Optional[float]=None,
    radius_fraction: float=0.05,
    threshold: Optional[float]=None,
    threshold_fraction: Optional[float]=None,
    element_ids: Optional[np.ndarray]=None,
    property_ids: Optional[list[int]]=None,
    clips: Optional[list[str]]=None,
    max_member_ids: int=20,
) -> dict[str, Any]:
    """
    Finds the top-N spatially or topologically distinct hotspots of a fringe
    result (avoiding piling every label onto a single stress concentration).

    Parameters
    ----------
    gui : MainWindow
        the headless GUI with a model and results loaded
    icase : int or str
        result case id or search text (see ``find_case``)
    n_hotspots : int; default=5
        maximum number of distinct hotspots to return
    mode : str; default='abs'
        ranking direction:
        - ``'abs'`` : largest ``|value|`` (stresses, displacements)
        - ``'max'`` : largest signed value
        - ``'min'`` : smallest / most negative value (e.g., Margin of Safety)
    cluster_by : str; default='radius'
        - ``'radius'`` : greedy 3D non-maximum suppression within ``radius``
          (defaults to ``radius_fraction`` of the model/region diagonal)
        - ``'property'`` : peak per distinct Property ID (centroidal cases)
        - ``'connected'`` : mesh-connected components above threshold
          (defaults to ``threshold_fraction=0.7`` when no threshold is given)
    radius : float; default=None
        suppression radius in model units (for ``cluster_by='radius'``;
        optional secondary suppression for ``cluster_by='property'``)
    radius_fraction : float; default=0.05
        auto-radius fraction of the candidate bounding-box diagonal when
        ``radius is None`` and ``cluster_by='radius'``
    threshold : float; default=None
        keep only values meeting the threshold (``|v| >= t`` for ``'abs'``,
        ``v >= t`` for ``'max'``, ``v <= t`` for ``'min'``)
    threshold_fraction : float; default=None
        keep only scores in the top fraction of the candidate score range
        (in ``(0, 1]``); ignored if ``threshold`` is given
    element_ids / property_ids / clips : optional filters
        restrict the search to these elements, properties, or clipped region
    max_member_ids : int; default=20
        maximum number of ranked member IDs stored per hotspot

    Returns
    -------
    result : dict[str, Any]
        ``icase``, ``title``, ``location``, ``mode``, ``cluster_by``,
        ``radius``, ``n_candidates``, and ``hotspots`` (list of ranked dicts
        with ``rank``, ``id``, ``value``, ``xyz``, ``pid``, ``n_members``,
        ``mean_value``, ``cluster_bounds``, ``member_ids``)
    """
    if mode not in HOTSPOT_MODES:
        raise ValueError(f'mode={mode!r}; use one of {HOTSPOT_MODES}')
    if cluster_by not in HOTSPOT_CLUSTER_MODES:
        raise ValueError(f'cluster_by={cluster_by!r}; use one of {HOTSPOT_CLUSTER_MODES}')
    if n_hotspots < 1:
        raise ValueError(f'n_hotspots={n_hotspots} must be >= 1')
    if radius is not None and (not np.isfinite(radius) or radius < 0.):
        raise ValueError(f'radius={radius!r} must be >= 0')
    if threshold_fraction is not None and not (0. < threshold_fraction <= 1.):
        raise ValueError(f'threshold_fraction={threshold_fraction!r} must be in (0, 1]')

    icase_id = find_case(gui, icase)
    obj, (i, resname) = gui.result_cases[icase_id]
    location = obj.get_location(i, resname)
    fringe = obj.get_fringe_result(i, resname)
    if fringe is None:
        raise ValueError(f'icase={icase_id} does not have a fringe result')
    fringe = np.asarray(fringe, dtype='float64')

    grid = gui.grid
    xyz_nodes = vtk_to_numpy(grid.GetPoints().GetData()).astype('float64', copy=False)
    icells_filter: Optional[np.ndarray] = None
    if element_ids is not None or property_ids is not None:
        eids = np.asarray(gui.element_ids)
        mask_e = np.ones(len(eids), dtype='bool')
        if element_ids is not None:
            mask_e &= np.isin(eids, np.asarray(element_ids))
        if property_ids is not None:
            prop_eids = get_property_element_ids(gui, property_ids)
            mask_e &= np.isin(eids, prop_eids)
        icells_filter = np.where(mask_e)[0]

    if location == 'node':
        ids = np.asarray(gui.node_ids)
        xyz_all = xyz_nodes
        ivalid = (np.arange(len(fringe)) if icells_filter is None
                  else get_cell_point_ids(grid, icells_filter))
    elif location == 'centroid':
        ids = np.asarray(gui.element_ids)
        xyz_all = get_element_centroids(gui)
        ivalid = (np.arange(len(fringe)) if icells_filter is None
                  else icells_filter)
    else:  # pragma: no cover
        raise NotImplementedError(f'location={location!r}')

    if clips and len(ivalid):
        ivalid = ivalid[keep_mask(xyz_all[ivalid], clips)]

    # drop NaN / Inf
    if len(ivalid):
        vals = fringe[ivalid]
        finite = np.isfinite(vals)
        ivalid = ivalid[finite]

    title = obj.get_legend_title(i, resname)
    if len(ivalid) == 0:
        return {
            'icase': int(icase_id),
            'title': str(title),
            'location': location,
            'mode': mode,
            'cluster_by': cluster_by,
            'radius': float(radius) if radius is not None else None,
            'n_candidates': 0,
            'hotspots': [],
        }

    vals = fringe[ivalid]
    xyz_cand = xyz_all[ivalid]
    if mode == 'abs':
        scores = np.abs(vals)
    elif mode == 'max':
        scores = vals.copy()
    else:
        scores = -vals

    eff_threshold_fraction = threshold_fraction
    if cluster_by == 'connected' and threshold is None and eff_threshold_fraction is None:
        eff_threshold_fraction = 0.7

    if threshold is not None:
        if mode == 'abs':
            tmask = np.abs(vals) >= threshold
        elif mode == 'max':
            tmask = vals >= threshold
        else:
            tmask = vals <= threshold
        ivalid = ivalid[tmask]
        vals = vals[tmask]
        xyz_cand = xyz_cand[tmask]
        scores = scores[tmask]
    elif eff_threshold_fraction is not None:
        smin = float(scores.min())
        smax = float(scores.max())
        cutoff = smin + eff_threshold_fraction * (smax - smin)
        tmask = scores >= cutoff
        ivalid = ivalid[tmask]
        vals = vals[tmask]
        xyz_cand = xyz_cand[tmask]
        scores = scores[tmask]

    if len(ivalid) == 0:
        return {
            'icase': int(icase_id),
            'title': str(title),
            'location': location,
            'mode': mode,
            'cluster_by': cluster_by,
            'radius': float(radius) if radius is not None else None,
            'n_candidates': 0,
            'hotspots': [],
        }

    # optional PropertyID lookup (centroidal results)
    pids_all: Optional[np.ndarray] = None
    if location == 'centroid':
        try:
            pid_arr = np.asarray(gui.find_result_by_name('PropertyID', restype='fringe'))
            if pid_arr.ndim == 1 and len(pid_arr) == len(ids):
                pids_all = pid_arr
        except RuntimeError:
            pids_all = None

    def _make_hotspot(rank: int, member_positions: np.ndarray) -> dict[str, Any]:
        # order members by descending score
        order_local = member_positions[np.argsort(-scores[member_positions])]
        peak_pos = int(order_local[0])
        peak_idx = int(ivalid[peak_pos])
        member_xyz = xyz_cand[order_local]
        bmin = member_xyz.min(axis=0)
        bmax = member_xyz.max(axis=0)
        pid_val: Optional[int] = None
        if pids_all is not None and np.isfinite(pids_all[peak_idx]) and int(pids_all[peak_idx]) > 0:
            pid_val = int(pids_all[peak_idx])
        return {
            'rank': rank,
            'id': int(ids[peak_idx]),
            'value': float(vals[peak_pos]),
            'xyz': [float(v) for v in xyz_cand[peak_pos]],
            'pid': pid_val,
            'n_members': int(len(order_local)),
            'mean_value': float(np.mean(vals[order_local])),
            'cluster_bounds': [
                float(bmin[0]), float(bmax[0]),
                float(bmin[1]), float(bmax[1]),
                float(bmin[2]), float(bmax[2]),
            ],
            'member_ids': [int(ids[ivalid[pos]]) for pos in order_local[:max_member_ids]],
        }

    eff_radius = radius
    clusters: list[np.ndarray] = []

    if cluster_by == 'radius':
        if eff_radius is None:
            diag = float(np.linalg.norm(xyz_cand.max(axis=0) - xyz_cand.min(axis=0)))
            eff_radius = max(radius_fraction * diag, 1e-12)
        r2 = eff_radius * eff_radius
        order = np.argsort(-scores)
        suppressed = np.zeros(len(ivalid), dtype='bool')
        for pos in order.tolist():
            if suppressed[pos]:
                continue
            diff = xyz_cand - xyz_cand[pos]
            dist2 = np.einsum('ij,ij->i', diff, diff)
            members = np.where((~suppressed) & (dist2 <= r2))[0]
            suppressed[members] = True
            clusters.append(members)
            if len(clusters) >= n_hotspots:
                break

    elif cluster_by == 'property':
        if location != 'centroid' or pids_all is None:
            raise ValueError("cluster_by='property' requires a centroidal case with PropertyID")
        cand_pids = pids_all[ivalid]
        pid_groups: list[tuple[float, np.ndarray]] = []
        for pid in np.unique(cand_pids):
            if not np.isfinite(pid) or int(pid) <= 0:
                continue
            members = np.where(cand_pids == pid)[0]
            pid_groups.append((float(scores[members].max()), members))
        pid_groups.sort(key=lambda item: -item[0])
        if eff_radius is not None:
            r2 = eff_radius * eff_radius
            kept_peaks: list[np.ndarray] = []
            for unused_score, members in pid_groups:
                peak_pos = members[int(np.argmax(scores[members]))]
                peak_xyz = xyz_cand[peak_pos]
                if any(float(np.sum((peak_xyz - kp) ** 2)) <= r2 for kp in kept_peaks):
                    continue
                kept_peaks.append(peak_xyz)
                clusters.append(members)
                if len(clusters) >= n_hotspots:
                    break
        else:
            clusters = [members for unused_score, members in pid_groups[:n_hotspots]]

    else:  # cluster_by == 'connected'
        comps = _candidate_connected_components(gui, location, ivalid)
        comps.sort(key=lambda comp: -float(scores[comp].max()))
        clusters = comps[:n_hotspots]

    hotspots = [_make_hotspot(rank, members) for rank, members in enumerate(clusters, start=1)]
    return {
        'icase': int(icase_id),
        'title': str(title),
        'location': location,
        'mode': mode,
        'cluster_by': cluster_by,
        'radius': float(eff_radius) if eff_radius is not None else None,
        'n_candidates': int(len(ivalid)),
        'hotspots': hotspots,
    }


def db_case(gui: MainWindow, icase: int | str,
            ref: float=2.0e-5,
            power: bool=False,
            title: Optional[str]=None,
            floor_db: Optional[float]=None,
            folder: str='Acoustic',
            colormap: str='') -> int:
    """
    Converts a fringe case to decibels (dB / SPL):
    - ``power=False`` (default, amplitude e.g. pressure |p|): ``20 * log10(|v| / ref)``
    - ``power=True`` (power / PSD e.g. G(f)): ``10 * log10(|v| / ref)``

    Zero/non-positive values become NaN (or ``floor_db`` if provided).
    """
    if ref <= 0.0:
        raise ValueError(f'ref must be > 0; got {ref}')
    icase_id = find_case(gui, icase)
    location, values, _ = _case_arrays(gui, icase_id)
    mag = np.abs(values)
    mult = 10.0 if power else 20.0
    out = np.full_like(mag, np.nan, dtype='float64')
    pos = np.isfinite(mag) & (mag > 0.0)
    out[pos] = mult * np.log10(mag[pos] / float(ref))
    if floor_db is not None:
        out = np.where(np.isfinite(out), np.maximum(out, float(floor_db)), float(floor_db))
    if title is None:
        base_title = get_case_titles(gui).get(icase_id, f'Case {icase_id}')
        title = f'{base_title} (dB re {ref:g})'
    return add_fringe_case(gui, title, out, location,
                           data_format='%.1f', folder=folder, colormap=colormap)


def _integrate_band_matrix(freqs: np.ndarray,
                           matrix: np.ndarray,
                           fmin: float, fmax: float) -> np.ndarray:
    """Trapezoidally integrates ``matrix`` (nfreq, nitems) over ``[fmin, fmax]``
    with linear interpolation at the band edges."""
    order = np.argsort(freqs)
    f = np.asarray(freqs, dtype='float64')[order]
    y = np.asarray(matrix, dtype='float64')[order]
    f0 = max(float(fmin), float(f[0]))
    f1 = min(float(fmax), float(f[-1]))
    if f1 <= f0:
        return np.full(y.shape[1], np.nan, dtype='float64')

    inside = (f > f0) & (f < f1)
    f_sub = np.concatenate(([f0], f[inside], [f1]))
    # Linear interpolation at f0 and f1 across all columns
    def _interp_row(fx: float) -> np.ndarray:
        idx = int(np.searchsorted(f, fx))
        if idx <= 0:
            return y[0]
        if idx >= len(f):
            return y[-1]
        if f[idx] == fx:
            return y[idx]
        t = (fx - f[idx - 1]) / (f[idx] - f[idx - 1])
        return (1.0 - t) * y[idx - 1] + t * y[idx]

    y_sub = np.vstack((_interp_row(f0)[np.newaxis, :], y[inside], _interp_row(f1)[np.newaxis, :]))
    df = np.diff(f_sub)[:, np.newaxis]
    return np.sum(0.5 * (y_sub[:-1] + y_sub[1:]) * df, axis=0)


def band_integrated_case(gui: MainWindow,
                         icases: list[int | str],
                         freqs: Iterable[float],
                         fmin: float, fmax: float,
                         is_psd: bool=True,
                         ref: Optional[float]=None,
                         title: Optional[str]=None,
                         folder: str='Acoustic',
                         colormap: str='') -> int:
    """
    Integrates a sequence of frequency-domain cases over ``[fmin, fmax]`` into
    a band RMS (or band SPL / dB when ``ref`` is given) fringe case.

    Parameters
    ----------
    icases : list[int or str]
        frequency-step result cases (same location)
    freqs : iterable[float]
        corresponding frequencies (Hz), same length as ``icases``
    fmin, fmax : float
        band limits (Hz)
    is_psd : bool; default=True
        True if cases are PSD values ``G(f)``; False if amplitude/FRF ``|H(f)|``
        (squared before integration)
    ref : float; default=None
        if None, returns RMS ``sqrt(int df)``; if > 0 (e.g. ``2e-5`` Pa),
        returns ``10 * log10(int / ref**2)`` dB
    """
    freq_arr = np.asarray(list(freqs), dtype='float64')
    if len(freq_arr) != len(icases) or len(freq_arr) < 2:
        raise ValueError('freqs and icases must have the same length (>= 2)')
    case_ids = [find_case(gui, c) for c in icases]
    loc0, arr0, _ = _case_arrays(gui, case_ids[0])
    mat = np.empty((len(case_ids), len(arr0)), dtype='float64')
    mat[0] = arr0
    for k, cid in enumerate(case_ids[1:], start=1):
        lock, arrk, _ = _case_arrays(gui, cid)
        if lock != loc0:
            raise ValueError(f'icase={cid} location={lock!r} != {loc0!r}')
        mat[k] = arrk
    if not is_psd:
        mat = mat * mat
    integral = _integrate_band_matrix(freq_arr, mat, fmin, fmax)
    if ref is not None:
        if ref <= 0.0:
            raise ValueError(f'ref must be > 0; got {ref}')
        out = np.full_like(integral, np.nan)
        pos = np.isfinite(integral) & (integral > 0.0)
        out[pos] = 10.0 * np.log10(integral[pos] / (float(ref) ** 2))
        fmt = '%.1f'
        default_title = f'Band SPL [{fmin:g}, {fmax:g}] Hz (dB)'
    else:
        out = np.sqrt(np.maximum(integral, 0.0))
        out = np.where(np.isfinite(integral), out, np.nan)
        fmt = '%.3g'
        default_title = f'Band RMS [{fmin:g}, {fmax:g}] Hz'
    return add_fringe_case(gui, title or default_title, out, loc0,
                           data_format=fmt, folder=folder, colormap=colormap)


def one_third_octave_cases(gui: MainWindow,
                           icases: list[int | str],
                           freqs: Iterable[float],
                           is_psd: bool=True,
                           ref: Optional[float]=None,
                           folder: str='1/3-Octave Bands',
                           fmin: Optional[float]=None,
                           fmax: Optional[float]=None,
                           colormap: str='') -> dict[float, int]:
    """
    Computes IEC 1/3-octave band RMS (or SPL when ``ref`` is given) fringes
    across the analysis frequency range and registers them in one sidebar folder.

    Returns ``{center_freq_hz: icase}``.
    """
    freq_arr = np.asarray(list(freqs), dtype='float64')
    if len(freq_arr) != len(icases) or len(freq_arr) < 2:
        raise ValueError('freqs and icases must have the same length (>= 2)')
    case_ids = [find_case(gui, c) for c in icases]
    loc0, arr0, _ = _case_arrays(gui, case_ids[0])
    mat = np.empty((len(case_ids), len(arr0)), dtype='float64')
    mat[0] = arr0
    for k, cid in enumerate(case_ids[1:], start=1):
        lock, arrk, _ = _case_arrays(gui, cid)
        if lock != loc0:
            raise ValueError(f'icase={cid} location={lock!r} != {loc0!r}')
        mat[k] = arrk
    if not is_psd:
        mat = mat * mat

    lo = float(fmin) if fmin is not None else float(freq_arr.min())
    hi = float(fmax) if fmax is not None else float(freq_arr.max())
    if lo <= 0.0:
        pos_f = freq_arr[freq_arr > 0.0]
        lo = float(pos_f.min()) if pos_f.size else 1.0
    factor = 2.0 ** (1.0 / 6.0)
    # Standard IEC base-10 1/3-octave center frequencies: 1000 * 10^(n/10)
    n_lo = int(np.floor(10.0 * np.log10(lo / 1000.0)))
    n_hi = int(np.ceil(10.0 * np.log10(hi / 1000.0)))

    steps: list[tuple[str, np.ndarray]] = []
    centers: list[float] = []
    for n in range(n_lo, n_hi + 1):
        fc = 1000.0 * (10.0 ** (n / 10.0))
        b_lo = fc / factor
        b_hi = fc * factor
        if b_hi <= lo or b_lo >= hi:
            continue
        integral = _integrate_band_matrix(freq_arr, mat, b_lo, b_hi)
        if ref is not None:
            out = np.full_like(integral, np.nan)
            pos = np.isfinite(integral) & (integral > 0.0)
            out[pos] = 10.0 * np.log10(integral[pos] / (float(ref) ** 2))
        else:
            out = np.where(np.isfinite(integral), np.sqrt(np.maximum(integral, 0.0)), np.nan)
        fc_round = float(f'{fc:.3g}')
        steps.append((f'{fc_round:g} Hz', out))
        centers.append(fc_round)

    if not steps:
        raise ValueError(f'no 1/3-octave bands overlap [{lo:g}, {hi:g}] Hz')
    fmt = '%.1f' if ref is not None else '%.3g'
    prefix = 'Band SPL; ' if ref is not None else 'Band RMS; '
    added = add_multi_step_cases(gui, folder, steps, loc0,
                                 title_prefix=prefix, data_format=fmt, colormap=colormap)
    return dict(zip(centers, added))
