"""
defines:
 - MarkActions

"""
from __future__ import annotations
import re
from typing import Optional, Any, TYPE_CHECKING
import numpy as np
from vtkmodules.vtkCommonCore import vtkStringArray
from vtkmodules.vtkCommonDataModel import vtkSelection, vtkPolyData
from vtkmodules.vtkFiltersExtraction import vtkExtractSelection
from vtkmodules.vtkRenderingLabel import vtkPointSetToLabelHierarchy
try:
    from vtkmodules.vtkRenderingOpenGL2 import vtkOpenGLBatchedLabeledDataMapper
except ImportError:
    # VTK < 9.7; use the label hierarchy.  vtkFastLabeledDataMapper (9.4-9.6,
    # deprecated in 9.7) isn't used: in the 9.6.2/9.7.2 wheels it draws
    # nothing (no vertex cells) or crashes (vertex cells / LabelIds mode)
    vtkOpenGLBatchedLabeledDataMapper = None

from pyNastran.gui.vtk_rendering_core import vtkBillboardTextActor3D, vtkActor2D

from pyNastran.utils.numpy_utils import integer_types, index_of
from pyNastran.gui.vtk_common_core import vtkMath
from pyNastran.gui.utils.vtk.vtk_utils import (
    numpy_to_vtk_points, create_unstructured_point_grid, create_vtk_selection_node_by_cell_ids)
from pyNastran.gui.menus.highlight.vtk_utils import (
    create_highlighted_actor, create_label_hierarchy_actor)
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow
    from vtkmodules.vtkRenderingAnnotation import vtkBillboardTextActor3D


# once a case has more than this many individual (billboard) labels, they're
# merged into one label actor; see add_labels
MAX_INDIVIDUAL_LABELS = 500


class MergedLabelActor(vtkActor2D):
    """
    One actor for many mark/probe labels
    (replaces > MAX_INDIVIDUAL_LABELS vtkBillboardTextActor3D)

    Notes
    -----
    VTK >= 9.7: vtkOpenGLBatchedLabeledDataMapper draws every label in one
    pass (500k labels: ~1 s to build); labels may overlap when zoomed out.
    VTK < 9.7: the labels are decluttered by a vtkPointSetToLabelHierarchy;
    only the labels that fit on the screen without overlapping are drawn
    (500k labels: ~3.5 s to build, ~0.25 s per frame).  Zoomed in, all the
    labels in view are drawn either way.
    GetTextProperty mimics vtkBillboardTextActor3D, so the annotation
    size/color settings work on both.
    """
    def __init__(self) -> None:
        super().__init__()
        self.texts: list[str] = []
        self.xyz = np.zeros((0, 3), dtype='float64')
        # VTK >= 9.7
        self.batched_mapper: Optional[vtkOpenGLBatchedLabeledDataMapper] = None
        # VTK < 9.7
        self.hierarchy: Optional[vtkPointSetToLabelHierarchy] = None

    def GetTextProperty(self):
        """the text property of all the labels"""
        if self.batched_mapper is not None:
            return self.batched_mapper.GetLabelTextProperty()
        return self.hierarchy.GetTextProperty()

    def Modified(self) -> None:
        """rebuilds the labels (e.g., a new font size)"""
        super().Modified()
        if self.batched_mapper is not None:
            self.batched_mapper.Modified()
        else:
            self.hierarchy.Modified()


class MarkActions:
    """defines MarkActions"""
    def __init__(self, gui):
        """creates MarkActions"""
        self.gui = gui
        # see add_labels
        self.max_individual_labels = MAX_INDIVIDUAL_LABELS
        # named highlight sets: {name: [actor, ...]}; see clear_highlight
        self.highlights: dict[str, list[Any]] = {}

    @property
    def log(self):
        return self.gui.log

    def create_annotation(self, text: str,
                          x: float, y: float, z: float) -> vtkBillboardTextActor3D:
        """
        Creates the actual annotation and appends it to slot

        Parameters
        ----------
        text : str
            the text to display
        x, y, z : float
            the position of the label

        Returns
        -------
        annotation : vtkBillboardTextActor3D
            the annotation object

        """
        annotation = create_annotation(self.gui, text, x, y, z)
        return annotation

    def get_result_by_xyz_cell_id(self, node_xyz: np.ndarray,
                                  cell_id: int,
                                  icase: Optional[int]=None):
        """won't handle multiple cell_ids/node_xyz"""
        if icase is None:
            icase = self.gui.icase_fringe
        case_key = icase
        result_name = self.gui.result_name

        grid = self.gui.grid
        cell = grid.GetCell(cell_id)
        if cell is None:
            return
        #if cell is None:
            #print('cell_id = %s' % cell)
            #self.log.error('cell_id = %s' % cell)
            #return
        nnodes = cell.GetNumberOfPoints()
        points = cell.GetPoints()

        #node_xyz = array(node_xyz, dtype='float32')
        #point0 = array(points.GetPoint(0), dtype='float32')
        #dist_min = norm(point0 - node_xyz)

        try:
            point0 = points.GetPoint(0)
        except ValueError:
            #ValueError: expects 0 <= id && id < GetNumberOfPoints()
            return None
        dist_min = vtkMath.Distance2BetweenPoints(point0, node_xyz)

        point_min = point0
        imin = 0
        for ipoint in range(1, nnodes):
            #point = array(points.GetPoint(ipoint), dtype='float32')
            #dist = norm(point - node_xyz)
            point = points.GetPoint(ipoint)
            dist = vtkMath.Distance2BetweenPoints(point, node_xyz)
            if dist < dist_min:
                dist_min = dist
                imin = ipoint
                point_min = point

        node_id = cell.GetPointId(imin)
        xyz = np.array(point_min, dtype='float32')
        case = self.gui.result_cases[case_key]
        assert isinstance(case_key, integer_types), case_key
        (obj, (i, res_name)) = case
        unused_subcase_id = obj.subcase_id
        #method = obj.get_methods(i, res_name)[0]

        is_value, values = get_plottable_values(obj, i, res_name)
        if not is_value:
            return None
        result_values = label_values(obj, i, res_name, values[node_id])
        assert not isinstance(xyz, int), xyz
        return result_name, result_values, node_id, xyz

    def mark_elements_by_different_case(self, eids, icase_result: int, icase_to_apply: int,
                                        stop_on_failure: bool=False, show_command: bool=True):
        """
        Marks a series of elements with custom text labels

        Parameters
        ----------
        eids : int, list[int]
            the elements to apply a message to
        icase_result : int
            the case to draw the result from
        icase_to_apply : int
            the key in label_actors to slot the result into
        show_command : bool; default=True
            should the command be shown

        TODO: fix the following
        correct   : applies to the icase_to_apply
        incorrect : applies to the icase_result

        Examples
        --------
        .. code-block::

          eids = [16563, 16564, 8916703, 16499, 16500, 8916699,
                  16565, 16566, 8916706, 16502, 16503, 8916701]
          icase_result = 22
          icase_to_apply = 25
          self.mark_elements_by_different_case(eids, icase_result, icase_to_apply)

        """
        if icase_result not in self.gui.label_actors:
            actorsi = list(self.gui.label_actors.keys())
            msg = 'icase_result=%r not in label_actors=%s' % (icase_result, actorsi)
            if stop_on_failure:
                raise RuntimeError(msg)
            self.gui.log_error(msg)
            return
        if icase_to_apply not in self.gui.label_actors:
            actorsi = list(self.gui.label_actors.keys())
            msg = 'icase_to_apply=%r not in label_actors=%s' % (icase_to_apply, actorsi)
            if stop_on_failure:
                raise RuntimeError(msg)
            self.gui.log.error(msg)
            return
        label_actors = self.gui.label_actors[icase_to_apply]

        eids = np.unique(eids)
        unused_neids = len(eids)
        # element_ids may be unsorted (e.g., nastranv)
        ieids = index_of(self.gui.element_ids, eids, name='element')
        #print('ieids = ', ieids)

        cell_ids = ieids
        #cell_centroids
        unused_result_name, result_values = self.get_result_by_cell_ids(
            cell_ids, icase=icase_result)
        texts = [str(result_value) for result_value in result_values]
        xyz = np.array([self.gui.cell_centroid(cell_id) for cell_id in cell_ids],
                       dtype='float64').reshape(len(cell_ids), 3)
        self.add_labels(label_actors, texts, xyz)
        if show_command:
            self.gui.log_command('self.mark_elements_by_different_case(%s, %s, %s)' % (
                eids, icase_result, icase_to_apply))
        self.gui.vtk_interactor.Render()

    def get_result_by_cell_id(self, cell_id: int,
                              world_position: np.ndarray,
                              icase: Optional[int]=None) -> tuple[str, Any, np.ndarray]:
        """should handle multiple cell_ids"""
        if icase is None:
            icase = self.gui.icase_fringe
        case_key = icase # int for object
        case = self.gui.result_cases[case_key]

        (obj, (i, res_name)) = case
        unused_subcase_id = obj.subcase_id
        #method = obj.get_methods(i, res_name)[0]
        is_value, values = get_plottable_values(obj, i, res_name)
        if not is_value:
            return None

        try:
            result_values = label_values(obj, i, res_name, values[cell_id])
        except IndexError:
            msg = ('values[cell_id] is out of bounds; length=%s\n'
                   'result_name=%r cell_id=%r case_key=%r\n' % (
                       len(values), res_name, cell_id, case_key))
            raise IndexError(msg)

        grid = self.gui.grid
        cell = grid.GetCell(cell_id)
        if cell is None:
            return None
        nnodes = cell.GetNumberOfPoints()
        points = cell.GetPoints()
        cell_type = cell.GetCellType()
        if cell_type in {5, 9, 22, 23, 28}:  # CTRIA3, CQUAD4, CTRIA6, CQUAD8, CQUAD
            node_xyz = np.zeros((nnodes, 3), dtype='float32')
            for ipoint in range(nnodes):
                point = points.GetPoint(ipoint)
                node_xyz[ipoint, :] = point
            xyz = node_xyz.mean(axis=0)
        elif cell_type in {10, 12, 13, 14}: # CTETRA4, CHEXA8, CPENTA6, CPYRAM5
            # TODO: No idea how to get the center of the face
            #       vs. a point on a face that's not exposed
            #faces = cell.GetFaces()
            #nfaces = cell.GetNumberOfFaces()
            #for iface in range(nfaces):
                #face = cell.GetFace(iface)
                #points = face.GetPoints()
            #faces
            xyz = world_position
        elif cell_type in {24, 25, 26, 27}: # CTETRA10, CHEXA20, CPENTA15, CPYRAM13
            xyz = world_position
        elif cell_type == 3: # CBAR, CBEAM, CELASx, CDAMPx, CBUSHx
            node_xyz = np.zeros((nnodes, 3), dtype='float32')
            for ipoint in range(nnodes):
                point = points.GetPoint(ipoint)
                node_xyz[ipoint, :] = point
            xyz = node_xyz.mean(axis=0)
        elif cell_type == 21: # CBEND
            # 21-QuadraticEdge
            node_xyz = np.zeros((nnodes, 3), dtype='float32')
            for ipoint in range(nnodes):
                point = points.GetPoint(ipoint)
                node_xyz[ipoint, :] = point
            xyz = node_xyz.mean(axis=0)
        else:
            #self.log.error(msg)
            msg = 'cell_type=%s nnodes=%s; icase=%s result_values=%s' % (
                cell_type, nnodes, icase, result_values)
            self.gui.log.error(msg)
            #VTK_LINE = 3

            #VTK_TRIANGLE = 5
            #VTK_QUADRATIC_TRIANGLE = 22

            #VTK_QUAD = 9
            #VTK_QUADRATIC_QUAD = 23

            #VTK_TETRA = 10
            #VTK_QUADRATIC_TETRA = 24

            #VTK_WEDGE = 13
            #VTK_QUADRATIC_WEDGE = 26

            #VTK_HEXAHEDRON = 12
            #VTK_QUADRATIC_HEXAHEDRON = 25

            #VTK_PYRAMID = 14
            #VTK_QUADRATIC_PYRAMID = 27
            raise NotImplementedError(msg)
        return res_name, result_values, xyz

    def get_result_by_cell_ids(self, cell_ids, icase: Optional[int]=None):
        """should handle multiple cell_ids"""
        if icase is None:
            icase = self.gui.icase_fringe
        case_key = icase # int for object
        case = self.gui.result_cases[case_key]

        (obj, (i, res_name)) = case
        unused_subcase_id = obj.subcase_id
        #method = obj.get_methods(i, res_name)
        is_value, values = get_plottable_values(obj, i, res_name)
        if not is_value:
            return None

        try:
            result_values = label_values(obj, i, res_name, values[cell_ids])
        except IndexError:
            msg = (
                f'values[cell_id] is out of bounds; length={len(values)}\n'
                f'result_name={res_name!r} cell_id={cell_ids} case_key={case_key}\n')
            raise IndexError(msg)

        return res_name, result_values

    def highlight_nodes_elements(self, nids=None, eids=None,
                                 representation: str='wire',
                                 model_name=None,
                                 #callback=self.on_focus_callback,
                                 force: bool=True):
        """
        Highlights a series of nodes/elements

        Parameters
        ----------
        nids / eids : int, list[int]
            the nodes/elements to highlight
        representation : str; default='wire'
            representation for elements
            allowed = {'wire', 'surface'}
        model_name : str, list[str]
            the name of the actor to highlight the nodes for

        """
        actors = []
        if eids and representation in {'wire', 'surface'}:
            actor = self.highlight_elements(eids, model_name=model_name, add_actor=True)
            actors.append(actor)
        if nids and representation == 'points':
            actor = self.highlight_nodes(nids, model_name=model_name, add_actor=True)
            actors.append(actor)
        return actors

    def highlight_nodes(self, nids, model_name: str='', add_actor: bool=True,
                        name: Optional[str]=None):
        """
        Highlights a series of nodes

        Parameters
        ----------
        nids : int, list[int]
            the nodes to apply a message to
        model_name : str, list[str]
            the name of the actor to highlight the nodes for
        name : str; default=None
            adds the actor to the named highlight set (see ``clear_highlight``)

        """
        npoints = len(nids)
        all_nids = self.gui.get_node_ids(model_name=model_name, ids=None)
        all_xyz = self.gui.get_xyz_cid0(model_name=model_name)
        i = np.searchsorted(all_nids, nids)
        xyz = all_xyz[i, :]

        #ugrid = vtkUnstrucuturedGrid()
        points = numpy_to_vtk_points(xyz, points=None, dtype='<f', deep=1)
        ugrid = create_unstructured_point_grid(points, npoints)
        actor = self.gui.mouse_actions.create_highlighted_actor(
            ugrid, representation='points', add_actor=add_actor)
        self.add_highlight(name, [actor])
        self.gui.vtk_interactor.Render()
        return actor

    def highlight_elements(self, eids, model_name: str='', add_actor: bool=True,
                           color: Optional[tuple[float, float, float]]=None,
                           representation: str='wire',
                           opacity: Optional[float]=None,
                           line_width: Optional[float]=None,
                           name: Optional[str]=None):
        """
        Highlights a series of elements

        Parameters
        ----------
        eids : int, list[int]
            the elements to highlight
        model_name : str, list[str]
            the name of the actor to highlight the elements for
        add_actor : bool; default=True
            add the actor to the renderer (and render)
        color : (r, g, b) floats in [0, 1]; default=None -> settings.highlight_color
            the highlight color
        representation : str; default='wire'
            'wire' (outlines; the fringe stays visible) or 'surface'
        opacity / line_width : float; default=None -> the highlight settings
            overrides
        name : str; default=None
            adds the actor to the named highlight set, so it can be removed
            with ``clear_highlight(name)``; None: the caller owns the actor

        Returns
        -------
        actor : vtkLODActor or None
            the highlight actor (``gui.rend.RemoveActor(actor)`` removes it);
            None if none of the elements are in the model

        Notes
        -----
        The cells are extracted from the active (possibly displaced) grid.
        """
        if representation not in {'wire', 'surface'}:
            raise ValueError(f"representation={representation!r} not in ['wire', 'surface']")
        gui = self.gui
        eids = np.atleast_1d(np.asarray(eids, dtype='int64'))
        all_eids = gui.get_element_ids(model_name=model_name, ids=None)
        cell_ids = np.flatnonzero(np.isin(all_eids, eids))
        nmissing = len(np.unique(eids)) - len(cell_ids)
        if nmissing:
            self.log.warning(f'{nmissing} element ids are not in the model')
        if len(cell_ids) == 0:
            return None
        selection_node = create_vtk_selection_node_by_cell_ids(cell_ids)
        selection = vtkSelection()
        selection.AddNode(selection_node)
        extract_selection = vtkExtractSelection()
        extract_selection.SetInputData(0, gui.grid)
        extract_selection.SetInputData(1, selection)
        extract_selection.Update()
        actor = create_highlighted_actor(
            gui, extract_selection.GetOutput(), representation=representation,
            add_actor=False)
        prop = actor.GetProperty()
        if color is not None:
            prop.SetColor(*color)
        if opacity is not None:
            prop.SetOpacity(opacity)
        if line_width is not None:
            prop.SetLineWidth(line_width)
        if representation == 'wire':
            prop.LightingOff()
        self.add_highlight(name, [actor])
        if add_actor:
            gui.rend.AddActor(actor)
            gui.vtk_interactor.Render()
        return actor

    def add_highlight(self, name: Optional[str], actors: list[Any]) -> None:
        """
        Adds actors to the named highlight set ``name`` (created if needed)

        Parameters
        ----------
        name : str
            the highlight set; None: do nothing
        actors : list[vtkProp]
            actors that are (or will be) in ``gui.rend``; None entries are skipped
        """
        if name is None:
            return
        self.highlights.setdefault(name, []).extend(
            actor for actor in actors if actor is not None)

    def clear_highlight(self, pattern: str='.*', render: bool=True) -> list[str]:
        """
        Removes the named highlight sets that match a regex

        Parameters
        ----------
        pattern : str; default='.*' (all of them)
            a regular expression matched against the start of the set names
            (``re.match``), e.g., 'sea*' clears 'sea' and 'sea_walls'
        render : bool; default=True
            re-render after removing the actors

        Returns
        -------
        names : list[str]
            the cleared highlight sets

        Notes
        -----
        The match is anchored only at the start, so 'sea' also clears
        'sea_walls'; use 'sea$' for just 'sea'.  'sea*' is a regex, not a
        glob: it also matches 'se'.
        """
        regex = re.compile(pattern)
        names = [name for name in self.highlights if regex.match(name)]
        for name in names:
            for actor in self.highlights.pop(name):
                self.gui.rend.RemoveActor(actor)
        if names and render:
            self.gui.vtk_interactor.Render()
        return names

    def set_highlight_layer(self, name: str,
                            nids: Optional[Any]=None,
                            eids: Optional[Any]=None,
                            color: Optional[tuple[float, float, float]]=None,
                            point_size: Optional[float]=None,
                            line_width: Optional[float]=None,
                            representation: str='wire',
                            opacity: Optional[float]=None,
                            render: bool=True) -> list[Any]:
        """Atomically replaces the named highlight layer ``name`` with nodes and/or elements."""
        self.clear_highlight(f'{re.escape(name)}$', render=False)
        actors: list[Any] = []
        if nids is not None and len(nids):
            actor = self.highlight_nodes(nids, add_actor=True, name=name)
            if actor is not None:
                prop = actor.GetProperty()
                if color is not None:
                    prop.SetColor(*color)
                if point_size is not None:
                    prop.SetPointSize(float(point_size))
                if opacity is not None:
                    prop.SetOpacity(float(opacity))
                actors.append(actor)
        if eids is not None and len(eids):
            actor = self.highlight_elements(
                eids, add_actor=True, name=name,
                color=color, line_width=line_width,
                representation=representation, opacity=opacity)
            if actor is not None:
                actors.append(actor)
        if render:
            self.gui.vtk_interactor.Render()
        return actors

    def _highlight_picker_by_selection_node(self, grid, selection_node,
                                            representation: str='surface',
                                            add_actor: bool=True):
        """
        helper method for:
            - _highlight_picker_cell
            #- _highlight_picker_node

        """
        selection = vtkSelection()
        selection.AddNode(selection_node)

        extract_selection = vtkExtractSelection()
        extract_selection.SetInputData(0, grid)
        extract_selection.SetInputData(1, selection)
        extract_selection.Update()

        ugrid = extract_selection.GetOutput()
        actor = self.gui.mouse_actions.create_highlighted_actor(
            ugrid, representation=representation, add_actor=add_actor)
        return actor

    def mark_nodes(self, nids: list[int], icase: int, text: list[str] | str) -> None:
        """
        Marks a series of nodes with custom text labels

        Parameters
        ----------
        nids : int, list[int]
            the nodes to apply a message to
        icase : int
            the key in label_actors to slot the result into
        text : str, list[str]
            the text to display

        0 corresponds to the NodeID result
        self.mark_nodes(1, 0, 'max')
        self.mark_nodes(6, 0, 'min')
        self.mark_nodes([1, 6], 0, 'max')
        self.mark_nodes([1, 6], 0, ['max', 'min'])

        """
        if icase not in self.gui.label_actors:
            names = ', '.join(self.gui.label_actors)
            msg = f'icase={icase} not in label_actors=[{names}]'
            self.gui.log_error(msg)
            return
        slot = self.gui.label_actors[icase]
        texts, xyz = get_marked_node_labels(
            self.gui.node_ids, nids, text, self.gui.xyz_cid0)
        self.add_labels(slot, texts, xyz)
        self.gui.vtk_interactor.Render()

    def add_labels(self, slot: list[Any], texts: list[str],
                   xyz: np.ndarray) -> None:
        """
        Adds labels to a label_actors slot (e.g., ``gui.label_actors[icase]``)

        Parameters
        ----------
        slot : list[vtkBillboardTextActor3D | MergedLabelActor]
            the label actors for a case; updated in place
        texts : list[str]
            the labels
        xyz : (n, 3) float np.ndarray
            the label positions

        Notes
        -----
        Labels are individual vtkBillboardTextActor3D until the slot would
        have more than ``max_individual_labels`` of them.  Then the
        individual labels, the new labels, and the existing merged labels
        are merged into one MergedLabelActor (one actor scales to ~1M labels;
        ~5000 individual actors is ~2.5 s).  Labels added after that are
        individual again until the next time the count goes over the cap.
        """
        add_labels(self.gui, slot, texts, xyz,
                   max_individual_labels=self.max_individual_labels)

    #def __mark_nodes_by_result(self, nids, icases):
        #"""
        ## mark the node 1 with the NodeID (0) result
        #self.mark_nodes_by_result_case(1, 0)

        ## mark the nodes 1 and 2 with the NodeID (0) result
        #self.mark_nodes_by_result_case([1, 2], 0)

        ## mark the nodes with the NodeID (0) and ElementID (1) result
        #self.mark_nodes_by_result_case([1, 2], [0, 1])
        #"""
        #i = np.searchsorted(self.gui.node_ids, nids)
        #if isinstance(icases, int):
            #icases = [icases]

        #for icase in icases:
            #if icase not in self.gui.label_actors:
                #msg = 'icase=%r not in label_actors=[%s]' % (
                    #icase, ', '.join(self.gui.label_actors))
                #self.gui.log_error(msg)
                #continue

            #for node_id in i:
                #jnid = np.where(node_id == self.gui.node_ids)[0]
                #world_position = self.gui.xyz_cid0[jnid, :]
                #out = self.get_result_by_xyz_node_id(world_position, node_id)
                #_result_name, unused_result_value, node_id, node_xyz = out
                #xi, yi, zi = node_xyz
                #texti = 'test'
                #self.gui.label_actors[icase].append(self.create_annotation(texti, xi, yi, zi))
        #self.gui.vtk_interactor.Render()

def get_marked_node_labels(node_ids: np.ndarray, nids: list[int] | int,
                           text: list[str] | str,
                           xyz_cid0: np.ndarray) -> tuple[list[str], np.ndarray]:
    """
    Gets the custom text labels and positions for a series of nodes

    Parameters
    ----------
    node_ids : (nnodes, ) int ndarray
        all the nodes
    nids : int, list[int]
        the nodes to apply a message to
    text : str, list[str]
        the text to display
    xyz_cid0 : (nnodes, 3) float ndarray
        the xyz locations of node_ids

    Returns
    -------
    texts : list[str]
        the labels
    xyz : (n, 3) float ndarray
        the label positions

    0 corresponds to the NodeID result
    self.mark_nodes(1, 0, 'max')
    self.mark_nodes(6, 0, 'min')
    self.mark_nodes([1, 6], 0, 'max')
    self.mark_nodes([1, 6], 0, ['max', 'min'])

    """
    i = np.atleast_1d(np.searchsorted(node_ids, nids))
    if isinstance(text, str):
        texts = [text] * len(i)
    else:
        assert len(text) == len(i)
        texts = [str(texti) for texti in text]
    xyz = xyz_cid0[i, :]
    return texts, xyz


def add_labels(gui: MainWindow, slot: list[Any], texts: list[str],
               xyz: np.ndarray,
               max_individual_labels: int=MAX_INDIVIDUAL_LABELS) -> None:
    """
    Adds labels to a label_actors slot; see ``MarkActions.add_labels``

    Parameters
    ----------
    gui : MainWindow
        has the renderer and the annotation settings
    slot : list[vtkBillboardTextActor3D | MergedLabelActor]
        the label actors for a case; updated in place
    texts : list[str]
        the labels
    xyz : (n, 3) float np.ndarray
        the label positions
    max_individual_labels : int; default=MAX_INDIVIDUAL_LABELS
        merge everything into one MergedLabelActor when the slot would have
        more individual labels than this
    """
    xyz = np.asarray(xyz, dtype='float64').reshape(len(texts), 3)
    individual = [actor for actor in slot if not isinstance(actor, MergedLabelActor)]
    if len(individual) + len(texts) <= max_individual_labels:
        for (xi, yi, zi), texti in zip(xyz, texts):
            slot.append(create_annotation(gui, texti, xi, yi, zi))
        return

    merged = [actor for actor in slot if isinstance(actor, MergedLabelActor)]
    all_texts = []
    all_xyz = []
    for actor in merged:
        all_texts.extend(actor.texts)
        all_xyz.append(actor.xyz)
    for actor in individual:
        all_texts.append(actor.GetInput())
        all_xyz.append(np.array(actor.GetPosition(), dtype='float64').reshape(1, 3))
    all_texts.extend(texts)
    all_xyz.append(xyz)

    for actor in slot:
        gui.rend.RemoveActor(actor)
    merged_actor = create_merged_label_actor(gui, all_texts, np.vstack(all_xyz))
    slot[:] = [merged_actor]


def create_merged_label_actor(gui: MainWindow, texts: list[str],
                              xyz: np.ndarray) -> MergedLabelActor:
    """
    Creates one label actor for many labels and adds it to the renderer;
    the text style matches ``create_annotation``.  See MergedLabelActor for
    the VTK >= 9.7 (batched) vs older (decluttered) behavior.

    Parameters
    ----------
    gui : MainWindow
        has the renderer and the annotation settings
    texts : list[str]
        the labels
    xyz : (n, 3) float np.ndarray
        the label positions

    Returns
    -------
    actor : MergedLabelActor
        the label actor
    """
    nlabels = len(texts)
    assert xyz.shape == (nlabels, 3), (xyz.shape, nlabels)
    points = vtkPolyData()
    points.SetPoints(numpy_to_vtk_points(xyz))
    labels = vtkStringArray()
    labels.SetName('labels')
    labels.SetNumberOfValues(nlabels)
    for i, text in enumerate(texts):
        labels.SetValue(i, text)
    points.GetPointData().AddArray(labels)

    settings = gui.settings
    actor = MergedLabelActor()
    if vtkOpenGLBatchedLabeledDataMapper is not None:
        label_mapper = vtkOpenGLBatchedLabeledDataMapper()
        label_mapper.SetInputData(points)
        label_mapper.SetLabelModeToLabelFieldData()
        label_mapper.SetFieldDataName('labels')
        actor.batched_mapper = label_mapper
    else:
        template = create_label_hierarchy_actor(
            points, label_size=settings.annotation_size, label_array_name='labels')
        label_mapper = template.GetMapper()
        actor.hierarchy = label_mapper.GetInputAlgorithm()

    actor.SetMapper(label_mapper)
    actor.PickableOff()
    actor.DragableOff()
    actor.texts = list(texts)
    actor.xyz = xyz

    text_prop = actor.GetTextProperty()
    text_prop.SetFontSize(settings.annotation_size)
    text_prop.SetFontFamilyToArial()
    text_prop.BoldOn()
    text_prop.ShadowOn()
    text_prop.SetColor(settings.annotation_color)
    text_prop.SetJustificationToCentered()
    gui.rend.AddActor(actor)
    return actor


def create_annotation(gui: MainWindow,
                      text: str,
                      x: float, y: float, z: float) -> vtkBillboardTextActor3D:
    """
    Creates the actual annotation and appends it to slot

    Parameters
    ----------
    gui : MainWindow
       has access to the settings
    text : str
        the text to display
    x, y, z : float
        the position of the label

    Returns
    -------
    annotation : vtkBillboardTextActor3D
        the annotation object

    """
    # http://nullege.com/codes/show/src%40p%40y%40pymatgen-2.9.6%40pymatgen%40vis%40structure_vtk.py/395/vtk.vtkVectorText/python

    #self.convert_units(icase, result_value, x, y, z)

    settings = gui.settings
    text_actor = vtkBillboardTextActor3D()
    text_actor.SetPosition(x, y, z)
    text_actor.SetInput(str(text))
    text_actor.PickableOff()
    text_actor.DragableOff()
    text_actor.UseBoundsOff()
    #text_actor.SetPickable(False)

    #text_actor.SetPosition(actor.GetPosition())
    text_prop = text_actor.GetTextProperty()
    text_prop.SetFontSize(settings.annotation_size)
    text_prop.SetFontFamilyToArial()
    text_prop.BoldOn()
    text_prop.ShadowOn()
    text_prop.SetColor(settings.annotation_color)
    text_prop.SetJustificationToCentered()

    # finish adding the actor
    gui.rend.AddActor(text_actor)

    #self.label_actors[icase].append(text_actor)

    #print('added label actor %r; icase=%s' % (text, icase))
    #print(self.label_actors)

    #self.picker_textMapper.SetInput("(%.6f, %.6f, %.6f)"% pickPos)
    #camera.GetPosition()
    #camera.GetClippingRange()
    #camera.GetFocalPoint()
    return text_actor

def label_values(obj, i: int, res_name: str, values):
    """
    Replaces the integer codes of a string (categorical) result with their
    labels for the probe/markers; numeric results are returned unchanged.
    """
    labels = obj.get_labels(i, res_name) if hasattr(obj, 'get_labels') else None
    if not labels:
        return values

    def _label(value) -> str:
        if not np.isfinite(value):   # masked
            return str(value)
        return labels.get(int(value), str(value))

    if np.ndim(values) == 0:
        return _label(values)
    return np.array([_label(value) for value in np.ravel(values)], dtype=object)


def get_plottable_values(obj, i, res_name) -> tuple[bool, Optional[np.ndarray]]:
    """returns a vector -> fringe depending on what's available"""
    is_value = False
    fringe, vector = obj.get_fringe_vector_result(i, res_name)

    if vector is None:
        if fringe is not None:
            vector = fringe
        else:
            return is_value, None
    is_values = True
    return is_values, vector
