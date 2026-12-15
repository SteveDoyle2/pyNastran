"""
Model checks: disconnected parts, coincident nodes (+ equivalencing), and free nodes.

defines:
 - get_cell_edges(grid, icells)
 - label_parts(...)
 - find_coincident_node_groups(xyz, node_ids, tol)
 - find_free_node_ids(grid, node_ids, node_links)
 - PartInfo
 - ModelCheckObject
 - ModelCheckWindow

+--------------------------------------------------+
| Parts (shown elements)            [Find Parts]   |
| +----------------------------------------------+ |
| | Part | Elements | Nodes | Constrained         | |
| |   1  |   1200   |  1300 |  yes                | |
| |   2  |     12   |    20 |  NO (mechanism?)    | |
| +----------------------------------------------+ |
| Tolerance: [0.001]       [Find Coincident Nodes] |
| +----------------------------------------------+ |
| | Nodes          | Distance                     | |
| | 10, 2010       | 0.0                          | |
| +----------------------------------------------+ |
|                     [Equivalence -> New Deck...] |
| Free nodes: 3 (30, 31, 45)     [Find Free Nodes] |
|                                         [Close]  |
+--------------------------------------------------+

The checks are format independent: they use the VTK cells of the main
model.  The loader (e.g., nastran/nastran3) supplies what isn't in the cells
with ``ModelCheckObject.set_model``:

 - the node xyz in the basic frame
 - the constrained nodes (SPC/SPC1/GRID PS/SUPORT)
 - node links that aren't cells (rigid elements, MPC equations)

Notes
-----
- A part is a set of shown elements connected through shared nodes or a
  link.  A link connects its nodes even if they aren't on a shown element,
  so two shown pieces joined by an RBE2 are one part.
- A part is constrained if any node of it (including link-only nodes) is
  constrained.  An unconstrained part is a likely mechanism for a static
  analysis (it's fine for free-free modes).
- Free nodes are the nodes that aren't on any element (shown or hidden) or
  link.  A mass-only node (CONM2) is free (it's not a cell of the model),
  which matches ``pyNastran.bdf.mesh_utils.extract_bodies.get_free_node_ids``.
- Equivalence (Nastran decks only) runs ``bdf_equivalence_nodes`` on the
  coincident nodes found with the same tolerance, writes ``<deck>_equiv.bdf``
  next to the deck, and loads it.  The kept node is the lowest id.
- TODO: grounded springs/dampers (CELAS1 with a blank node) and CBUSH to
  ground aren't counted as constraints.
- TODO: the MPC/SPC sets aren't filtered by the subcase; every set is used.
"""
from __future__ import annotations
import os
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QPushButton, QTableWidget, QTableWidgetItem,
    QHBoxLayout, QVBoxLayout, QHeaderView, QAbstractItemView)

from pyNastran.bdf.mesh_utils.bdf_equivalence import _get_tree, bdf_equivalence_nodes
from pyNastran.bdf.mesh_utils.extract_bodies import _connected_components
from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.headless_cases import add_fringe_case
from pyNastran.gui.headless_draw import highlight_ids
if TYPE_CHECKING:  # pragma: no cover
    from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
    from pyNastran.gui.main_window import MainWindow

#: the highlight set names
PARTS_HIGHLIGHT_NAME = 'model_check_parts'
COINCIDENT_HIGHLIGHT_NAME = 'model_check_coincident'
FREE_HIGHLIGHT_NAME = 'model_check_free'
#: the formats that can be equivalenced (a Nastran deck)
EQUIVALENCE_FORMATS = ('nastran', 'nastran3')


class PartInfo:
    """a connected piece of the shown model"""
    def __init__(self, part_id: int, element_ids: np.ndarray, node_ids: np.ndarray,
                 is_constrained: bool):
        #: 1-based; part 1 has the most elements
        self.part_id = part_id
        #: the shown elements of the part
        self.element_ids = element_ids
        #: the nodes of the part's shown elements
        self.node_ids = node_ids
        #: any node of the part (or linked to it) is constrained
        self.is_constrained = is_constrained

    def __repr__(self) -> str:
        return (f'PartInfo(part_id={self.part_id}, nelements={len(self.element_ids)}, '
                f'nnodes={len(self.node_ids)}, is_constrained={self.is_constrained})')


def get_cell_edges(grid: vtkUnstructuredGrid,
                   icells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets graph edges that connect the points of each cell (a star from the
    cell's 1st point), which is enough for connectivity.

    Parameters
    ----------
    grid : vtkUnstructuredGrid
        the grid (VTK 9 offsets/connectivity arrays)
    icells : (n, ) int ndarray
        the 0-based cells to use

    Returns
    -------
    ipoint1, ipoint2 : (nedges, ) int ndarray
        the 0-based points at the ends of each edge
    """
    cells = grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray()).astype('int64')
    icells = np.asarray(icells, dtype='int64')
    starts = offsets[icells]
    npoints = offsets[icells + 1] - starts
    starts = starts[npoints > 0]
    npoints = npoints[npoints > 0]
    if len(starts) == 0:
        empty = np.zeros(0, dtype='int64')
        return empty, empty
    # index of every connectivity entry of the cells
    first = np.repeat(starts, npoints)
    ilocal = np.arange(npoints.sum()) - np.repeat(np.cumsum(npoints) - npoints, npoints)
    ipoint1 = connectivity[first]
    ipoint2 = connectivity[first + ilocal]
    return ipoint1, ipoint2


def _links_to_edges(links: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """each link (a set of 0-based node indices) -> a star of edges"""
    links = [link for link in links if len(link) > 1]
    if not links:
        empty = np.zeros(0, dtype='int64')
        return empty, empty
    ipoint1 = np.hstack([np.full(len(link) - 1, link[0]) for link in links])
    ipoint2 = np.hstack([link[1:] for link in links])
    return ipoint1.astype('int64'), ipoint2.astype('int64')


def node_ids_to_index(all_node_ids: np.ndarray, node_ids: np.ndarray) -> np.ndarray:
    """
    Maps node ids to 0-based indices of all_node_ids; ids that aren't in
    all_node_ids (e.g., an SPOINT on an MPC) are dropped
    """
    node_ids = np.asarray(node_ids, dtype='int64').ravel()
    if len(all_node_ids) == 0:
        return np.zeros(0, dtype='int64')
    isort = np.argsort(all_node_ids)
    sorted_ids = np.asarray(all_node_ids)[isort]
    i = np.searchsorted(sorted_ids, node_ids)
    i[i == len(sorted_ids)] = 0
    is_found = (sorted_ids[i] == node_ids)
    return isort[i[is_found]]


def label_parts(grid: vtkUnstructuredGrid, icells: np.ndarray,
                node_ids: np.ndarray, element_ids: np.ndarray,
                constrained_node_ids: np.ndarray,
                node_links: list[np.ndarray]) -> tuple[np.ndarray, list[PartInfo]]:
    """
    Finds the connected parts of the shown cells.

    Parameters
    ----------
    grid : vtkUnstructuredGrid
        point i is node_ids[i] (points past len(node_ids) are separate)
    icells : (n, ) int ndarray
        the shown cells (0-based)
    node_ids : (nnodes, ) int ndarray
        the node id of each point
    element_ids : (ncells, ) int ndarray
        the element id of each cell
    constrained_node_ids : (m, ) int ndarray
        nodes with an SPC/SUPORT/...
    node_links : list[(k, ) int ndarray]
        node ids connected by a rigid element/MPC/...

    Returns
    -------
    cell_part : (ncells, ) float ndarray
        the 1-based part id of each cell; NaN for hidden cells
    parts : list[PartInfo]
        sorted by number of elements (largest first)
    """
    icells = np.unique(np.asarray(icells, dtype='int64'))
    ncells = grid.GetNumberOfCells()
    npoints = grid.GetNumberOfPoints()
    cell_part = np.full(ncells, np.nan)
    if len(icells) == 0 or npoints == 0:
        return cell_part, []

    ipoint1, ipoint2 = get_cell_edges(grid, icells)
    links = [node_ids_to_index(node_ids, link) for link in node_links]
    ilink1, ilink2 = _links_to_edges(links)
    irow = np.hstack([ipoint1, ilink1])
    icol = np.hstack([ipoint2, ilink2])
    labels = _connected_components(npoints, irow, icol)

    # the 1st point of each shown cell gives the cell's component
    cells = grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
    connectivity = vtk_to_numpy(cells.GetConnectivityArray())
    has_points = offsets[icells + 1] > offsets[icells]
    icells = icells[has_points]
    cell_label = labels[connectivity[offsets[icells]]]

    iconstrained = node_ids_to_index(node_ids, constrained_node_ids)
    constrained_labels = set(labels[iconstrained].tolist())

    # most elements first; ties -> lowest element id first
    unique_labels, cell_count = np.unique(cell_label, return_counts=True)
    eids = np.asarray(element_ids)[icells]
    min_eid = np.array([eids[cell_label == label].min() for label in unique_labels])
    order = np.lexsort((min_eid, -cell_count))
    parts = []
    nnodes = len(node_ids)
    for part_id, iorder in enumerate(order, start=1):
        label = unique_labels[iorder]
        icells_part = icells[cell_label == label]
        cell_part[icells_part] = part_id
        ipoints = np.unique(ipoint2[labels[ipoint2] == label])
        ipoints = ipoints[ipoints < nnodes]
        parts.append(PartInfo(part_id, np.asarray(element_ids)[icells_part],
                              np.asarray(node_ids)[ipoints], label in constrained_labels))
    return cell_part, parts


def find_coincident_node_groups(xyz: np.ndarray, node_ids: np.ndarray,
                                tol: float) -> list[np.ndarray]:
    """
    Finds groups of nodes that are within tol of each other.

    Parameters
    ----------
    xyz : (n, 3) float ndarray
        the node locations (one frame)
    node_ids : (n, ) int ndarray
        the node ids
    tol : float
        nodes closer than or equal to tol are coincident

    Returns
    -------
    groups : list[(m, ) int ndarray]
        the sorted node ids of each group (m >= 2), sorted by the 1st id

    Notes
    -----
    Groups are chained: a-b and b-c within tol gives [a, b, c] even if
    a-c is farther than tol.
    """
    node_ids = np.asarray(node_ids)
    if len(node_ids) < 2:
        return []
    kdt = _get_tree(np.asarray(xyz, dtype='float64'))
    pairs = kdt.query_pairs(tol, output_type='ndarray')
    if len(pairs) == 0:
        return []
    labels = _connected_components(len(node_ids), pairs[:, 0], pairs[:, 1])
    inodes = np.unique(pairs)
    groups = [np.sort(node_ids[inodes[labels[inodes] == label]])
              for label in np.unique(labels[inodes])]
    groups.sort(key=lambda group: group[0])
    return groups


def find_free_node_ids(grid: vtkUnstructuredGrid, node_ids: np.ndarray,
                       node_links: list[np.ndarray]) -> np.ndarray:
    """
    Finds the nodes that aren't on any cell of the grid or in a link.

    Parameters
    ----------
    grid : vtkUnstructuredGrid
        point i is node_ids[i] (points past len(node_ids) are ignored)
    node_ids : (nnodes, ) int ndarray
        the node id of each point
    node_links : list[(k, ) int ndarray]
        node ids connected by a rigid element/MPC/...

    Returns
    -------
    free_node_ids : (nfree, ) int ndarray
        the sorted free node ids
    """
    node_ids = np.asarray(node_ids)
    nnodes = len(node_ids)
    is_used = np.zeros(nnodes, dtype='bool')
    if grid.GetNumberOfCells():
        connectivity = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).astype('int64')
        connectivity = connectivity[connectivity < nnodes]
        is_used[connectivity] = True
    for link in node_links:
        is_used[node_ids_to_index(node_ids, link)] = True
    return np.sort(node_ids[~is_used])


class ModelCheckObject:
    """runs the model checks on the shown elements of the main model"""
    def __init__(self, gui: MainWindow):
        self.gui: MainWindow = gui
        #: the node ids that go with xyz_cid0 (set by the loader)
        self.node_ids = np.zeros(0, dtype='int64')
        #: the undeformed node locations in the basic frame (set by the loader)
        self.xyz_cid0 = np.zeros((0, 3), dtype='float64')
        #: nodes with an SPC/SPC1/GRID PS/SUPORT
        self.constrained_node_ids = np.zeros(0, dtype='int64')
        #: node ids joined by a rigid element/MPC
        self.node_links: list[np.ndarray] = []
        #: the result of the last ``find_parts``
        self.parts: list[PartInfo] = []
        #: the result of the last ``find_coincident_nodes``
        self.coincident_groups: list[np.ndarray] = []
        #: the result of the last ``find_free_nodes``
        self.free_node_ids = np.zeros(0, dtype='int64')
        self.window: Optional[ModelCheckWindow] = None

    def clear(self) -> None:
        """called before a new main model is loaded"""
        self.node_ids = np.zeros(0, dtype='int64')
        self.xyz_cid0 = np.zeros((0, 3), dtype='float64')
        self.constrained_node_ids = np.zeros(0, dtype='int64')
        self.node_links = []
        self.parts = []
        self.coincident_groups = []
        self.free_node_ids = np.zeros(0, dtype='int64')
        if self.window is not None:
            self.window.clear_tables()

    def set_model(self, node_ids: np.ndarray, xyz_cid0: np.ndarray,
                  constrained_node_ids: np.ndarray,
                  node_links: list[np.ndarray]) -> None:
        """the loader's model data (see the module docstring)"""
        self.node_ids = np.asarray(node_ids)
        self.xyz_cid0 = np.asarray(xyz_cid0, dtype='float64')
        self.constrained_node_ids = np.unique(np.asarray(constrained_node_ids, dtype='int64'))
        self.node_links = [np.asarray(link, dtype='int64') for link in node_links]

    def _get_node_ids(self) -> np.ndarray:
        if len(self.node_ids):
            return self.node_ids
        return np.asarray(self.gui.node_ids)

    def _is_model_loaded(self) -> bool:
        """logs an error when no model is loaded"""
        if self.gui.element_ids is None:
            self.gui.log_error('Model Check: no model is loaded')
            return False
        return True

    def find_parts(self, add_fringe: bool=True) -> list[PartInfo]:
        """
        Labels the connected parts of the shown elements

        Parameters
        ----------
        add_fringe : bool; default=True
            adds a 'Part ID' centroidal result (NaN for hidden elements)
            and highlights the unconstrained parts
        """
        gui = self.gui
        if not self._is_model_loaded():
            return []
        icells = gui.visibility_actions.get_shown_cells()
        cell_part, parts = label_parts(
            gui.grid, icells, self._get_node_ids(), np.asarray(gui.element_ids),
            self.constrained_node_ids, self.node_links)
        self.parts = parts
        nfree = sum(not part.is_constrained for part in parts)
        gui.log_info(f'model check: {len(parts)} parts; {nfree} unconstrained')
        for part in parts:
            if not part.is_constrained:
                gui.log_warning(f'part {part.part_id} ({len(part.element_ids)} elements) '
                                f'has no constraint; a likely mechanism')

        gui.mark_actions.clear_highlight(PARTS_HIGHLIGHT_NAME)
        if add_fringe and parts:
            icase = add_fringe_case(gui, 'Part ID', cell_part, 'centroid',
                                    data_format='%.0f', folder='Model Check')
            gui.cycle_results(icase)
            free_eids = [part.element_ids for part in parts if not part.is_constrained]
            if free_eids:
                highlight_ids(gui, element_ids=np.hstack(free_eids), color=(1., 0., 0.),
                              label=False, name=PARTS_HIGHLIGHT_NAME)
        gui.log_command('self.model_check_obj.find_parts()')
        return parts

    def find_coincident_nodes(self, tol: float, highlight: bool=True) -> list[np.ndarray]:
        """
        Finds coincident nodes of the shown elements

        Parameters
        ----------
        tol : float
            nodes within tol (model units) are coincident
        highlight : bool; default=True
            highlights/labels the coincident nodes
        """
        gui = self.gui
        if tol < 0.0:
            raise ValueError(f'tol={tol} must be >= 0')
        if not self._is_model_loaded():
            return []
        icells = gui.visibility_actions.get_shown_cells()
        node_ids = self._get_node_ids()
        cells = gui.grid.GetCells()
        offsets = vtk_to_numpy(cells.GetOffsetsArray()).astype('int64')
        connectivity = vtk_to_numpy(cells.GetConnectivityArray())
        is_cell = np.zeros(len(offsets) - 1, dtype='bool')
        is_cell[icells] = True
        ipoints = np.unique(connectivity[np.repeat(is_cell, np.diff(offsets))])
        ipoints = ipoints[ipoints < len(node_ids)]

        xyz = self.xyz_cid0 if len(self.xyz_cid0) == len(node_ids) else (
            vtk_to_numpy(gui.grid.GetPoints().GetData()))
        groups = find_coincident_node_groups(xyz[ipoints], node_ids[ipoints], tol)
        self.coincident_groups = groups
        gui.log_info(f'model check: {len(groups)} groups of coincident nodes (tol={tol:g})')

        gui.mark_actions.clear_highlight(COINCIDENT_HIGHLIGHT_NAME)
        if highlight and groups:
            highlight_ids(gui, node_ids=np.hstack(groups), color=(1., 0., 1.),
                          name=COINCIDENT_HIGHLIGHT_NAME)
        gui.log_command(f'self.model_check_obj.find_coincident_nodes(tol={tol!r})')
        return groups

    def find_free_nodes(self, highlight: bool=True) -> np.ndarray:
        """
        Finds the nodes that aren't on an element (shown or hidden), rigid element, or MPC

        Parameters
        ----------
        highlight : bool; default=True
            highlights/labels the free nodes
        """
        gui = self.gui
        if not self._is_model_loaded():
            return np.zeros(0, dtype='int64')
        free_node_ids = find_free_node_ids(gui.grid, self._get_node_ids(), self.node_links)
        self.free_node_ids = free_node_ids
        gui.log_info(f'model check: {len(free_node_ids)} free nodes')
        gui.mark_actions.clear_highlight(FREE_HIGHLIGHT_NAME)
        if highlight and len(free_node_ids):
            highlight_ids(gui, node_ids=free_node_ids, color=(1., 0.5, 0.),
                          name=FREE_HIGHLIGHT_NAME)
        gui.log_command('self.model_check_obj.find_free_nodes()')
        return free_node_ids

    def equivalence(self, tol: float, bdf_filename_out: Optional[str]=None,
                    load: bool=True) -> Optional[str]:
        """
        Equivalences the coincident nodes of the shown elements and writes a new deck

        Parameters
        ----------
        tol : float
            the coincident node tolerance (see ``find_coincident_nodes``)
        bdf_filename_out : str; default=None -> <deck>_equiv.bdf
            the deck to write
        load : bool; default=True
            loads the new deck (same format)

        Returns
        -------
        bdf_filename_out : str or None
            None if the model isn't a Nastran deck or nothing is coincident
        """
        gui = self.gui
        bdf_filename = gui.infile_name
        if (gui.format not in EQUIVALENCE_FORMATS or not isinstance(bdf_filename, str) or
                bdf_filename.lower().endswith(('.op2', '.h5'))):
            gui.log_error('Model Check: equivalencing needs a Nastran deck '
                          f'(format={gui.format!r}, file={bdf_filename!r})')
            return None
        groups = self.find_coincident_nodes(tol, highlight=False)
        if not groups:
            gui.log_info('Model Check: there are no coincident nodes to equivalence')
            return None
        if bdf_filename_out is None:
            base, ext = os.path.splitext(bdf_filename)
            bdf_filename_out = f'{base}_equiv{ext}'
        node_set = np.hstack(groups)
        nmerged = len(node_set) - len(groups)
        # neq_max: a group can have more than the default 4 nodes
        neq_max = max(4, max(len(group) for group in groups) + 1)
        model = bdf_equivalence_nodes(bdf_filename, None, tol, node_set=node_set,
                                      neq_max=neq_max, log=gui.log, debug=False)
        # bdf_equivalence_nodes renumbers the merged GRID in place (2 GRIDs with the
        # same id); the vectorized (nastran3) reader rejects that, so drop them
        for nid in [nid for nid, node in model.nodes.items() if node.nid != nid]:
            del model.nodes[nid]
        model.write_bdf(bdf_filename_out)
        gui.log_info(f'Model Check: equivalenced {nmerged} nodes (tol={tol:g}); '
                     f'wrote {bdf_filename_out}')
        gui.log_command(f'self.model_check_obj.equivalence({tol!r}, {bdf_filename_out!r})')
        if load:
            gui.on_load_geometry(bdf_filename_out, geometry_format=gui.format)
        return bdf_filename_out

    def get_group_distance(self, group: np.ndarray) -> float:
        """the largest distance between the nodes of a coincident group"""
        inodes = node_ids_to_index(self._get_node_ids(), group)
        if len(self.xyz_cid0) != len(self._get_node_ids()) or len(inodes) < 2:
            return np.nan
        xyz = self.xyz_cid0[inodes]
        return float(np.linalg.norm(xyz.max(axis=0) - xyz.min(axis=0)))

    def show_menu(self) -> ModelCheckWindow:
        """shows the Model Check dialog (made on first use)"""
        if self.window is None:
            self.window = ModelCheckWindow(self)
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


class ModelCheckWindow(QDialog):
    """the Model Check dialog (non-modal)"""
    def __init__(self, model_check: ModelCheckObject):
        super().__init__(model_check.gui)
        self.model_check = model_check
        self.setWindowTitle('Model Check (shown elements)')

        self.parts_button = QPushButton('Find Parts', self)
        self.parts_table = _make_table(self, ['Part', 'Elements', 'Nodes', 'Constrained'])
        self.tol_edit = QLineEdit('0.001', self)
        self.coincident_button = QPushButton('Find Coincident Nodes', self)
        self.coincident_table = _make_table(self, ['Nodes', 'Distance'])
        self.equivalence_button = QPushButton('Equivalence -> New Deck', self)
        self.equivalence_button.setToolTip(
            'merges the coincident nodes (Tolerance) of the shown elements into '
            '<deck>_equiv.bdf and loads it')
        self.free_label = QLabel('Free nodes:', self)
        self.free_button = QPushButton('Find Free Nodes', self)
        self.free_button.setToolTip('nodes not on any element, rigid element, or MPC')
        self.close_button = QPushButton('Close', self)

        parts_row = QHBoxLayout()
        parts_row.addWidget(QLabel('Disconnected parts:', self))
        parts_row.addStretch()
        parts_row.addWidget(self.parts_button)
        tol_row = QHBoxLayout()
        tol_row.addWidget(QLabel('Tolerance:', self))
        tol_row.addWidget(self.tol_edit)
        tol_row.addStretch()
        tol_row.addWidget(self.coincident_button)
        equivalence_row = QHBoxLayout()
        equivalence_row.addStretch()
        equivalence_row.addWidget(self.equivalence_button)
        free_row = QHBoxLayout()
        free_row.addWidget(self.free_label, stretch=1)
        free_row.addWidget(self.free_button)
        buttons = QHBoxLayout()
        buttons.addStretch()
        buttons.addWidget(self.close_button)
        vbox = QVBoxLayout(self)
        vbox.addLayout(parts_row)
        vbox.addWidget(self.parts_table, stretch=1)
        vbox.addLayout(tol_row)
        vbox.addWidget(self.coincident_table, stretch=1)
        vbox.addLayout(equivalence_row)
        vbox.addLayout(free_row)
        vbox.addLayout(buttons)
        self.resize(460, 540)

        self.parts_button.clicked.connect(self.on_find_parts)
        self.coincident_button.clicked.connect(self.on_find_coincident)
        self.equivalence_button.clicked.connect(self.on_equivalence)
        self.free_button.clicked.connect(self.on_find_free)
        self.parts_table.cellDoubleClicked.connect(self.on_part_double_clicked)
        self.coincident_table.cellDoubleClicked.connect(self.on_coincident_double_clicked)
        self.close_button.clicked.connect(self.close)

    def clear_tables(self) -> None:
        self.parts_table.setRowCount(0)
        self.coincident_table.setRowCount(0)
        self.free_label.setText('Free nodes:')

    def on_find_parts(self) -> list[PartInfo]:
        parts = self.model_check.find_parts()
        self.parts_table.setRowCount(len(parts))
        for irow, part in enumerate(parts):
            constrained = 'yes' if part.is_constrained else 'NO (mechanism?)'
            for icol, value in enumerate([part.part_id, len(part.element_ids),
                                          len(part.node_ids), constrained]):
                self.parts_table.setItem(irow, icol, _read_only_item(str(value)))
        return parts

    def on_find_coincident(self) -> Optional[list[np.ndarray]]:
        """returns None for a bad tolerance"""
        gui = self.model_check.gui
        try:
            tol = float(self.tol_edit.text())
            groups = self.model_check.find_coincident_nodes(tol)
        except ValueError as error:
            gui.log_error(f'Model Check: {error}')
            return None
        self.coincident_table.setRowCount(len(groups))
        for irow, group in enumerate(groups):
            distance = self.model_check.get_group_distance(group)
            self.coincident_table.setItem(irow, 0, _read_only_item(', '.join(map(str, group))))
            self.coincident_table.setItem(irow, 1, _read_only_item(f'{distance:g}'))
        return groups

    def on_equivalence(self) -> Optional[str]:
        """returns the new deck or None"""
        gui = self.model_check.gui
        try:
            tol = float(self.tol_edit.text())
            return self.model_check.equivalence(tol)
        except ValueError as error:
            gui.log_error(f'Model Check: {error}')
            return None

    def on_find_free(self) -> np.ndarray:
        free_node_ids = self.model_check.find_free_nodes()
        text = ', '.join(map(str, free_node_ids[:10]))
        if len(free_node_ids) > 10:
            text += ', ...'
        self.free_label.setText(f'Free nodes: {len(free_node_ids)}' +
                                (f' ({text})' if text else ''))
        return free_node_ids

    def on_part_double_clicked(self, irow: int, unused_icol: int) -> None:
        """isolates a part"""
        parts = self.model_check.parts
        if irow < len(parts):
            self.model_check.gui.visibility_actions.isolate_elements(parts[irow].element_ids)

    def on_coincident_double_clicked(self, irow: int, unused_icol: int) -> None:
        """zooms to a coincident group"""
        groups = self.model_check.coincident_groups
        if irow < len(groups):
            self.model_check.gui.visibility_actions.goto_ids(groups[irow], kind='node')


def _make_table(parent: QDialog, headers: list[str]) -> QTableWidget:
    table = QTableWidget(0, len(headers), parent)
    table.setHorizontalHeaderLabels(headers)
    table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
    table.verticalHeader().setVisible(False)
    table.setSelectionBehavior(QAbstractItemView.SelectRows)
    return table


def _read_only_item(text: str) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
    return item


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('model_check', 'Model Check...',
             default_input=os.path.join(MODEL_PATH, 'solid_bending', 'solid_bending.bdf'),
             default_results='',
             default_format='nastran')
