"""
Simple split-view manager for the pyNastran GUI.

Supports 4 layouts:
- ``'1'``  : Single view (View 1)
- ``'2v'`` : 2 vertical views side-by-side (View 1 | View 2)
- ``'2h'`` : 2 horizontal views stacked (View 1 / View 2)
- ``'4'``  : 4 views in a 2x2 grid in clockwise order:
             Top-Left=1, Top-Right=2, Bottom-Right=3, Bottom-Left=4

All views share ``gui.result_cases`` directly (no shallow copy of
``GuiResult``), while each view maintains its own VTK renderer,
interactor, unstructured grid (with copied ``vtkPoints`` and
``xyz_cid0`` so deformations are independent), scalar bar, corner text,
and label/highlight actors.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional, Any, TYPE_CHECKING

import numpy as np
from qtpy import QtCore
from qtpy.QtWidgets import QFrame, QVBoxLayout, QHBoxLayout, QSplitter, QWidget

from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkRenderingLOD import vtkLODActor
from vtkmodules.vtkRenderingCore import (
    vtkCellPicker, vtkPointPicker, vtkAreaPicker, vtkDataSetMapper,
)
from vtkmodules.vtkFiltersCore import vtkGlyph3D

from pyNastran.gui.vtk_rendering_core import vtkRenderer, vtkPolyDataMapper
from pyNastran.gui.vtk_interface import vtkUnstructuredGrid
from pyNastran.gui.qt_files.QVTKRenderWindowInteractor import QVTKRenderWindowInteractor
from pyNastran.gui.qt_files.scalar_bar import ScalarBar
from pyNastran.gui.qt_files.mark_actions import create_annotation
from pyNastran.gui.utils.vtk.vtk_vector import build_glyph
from pyNastran.gui.utils.vtk.vtk_edges import create_edges_from_grid
from pyNastran.gui.utils.vtk.lighting import install_lighting_observer
from pyNastran.gui.utils.vtk.screen_scale import install_screen_scale_observer

if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.gui_common import GuiCommon


SPLIT_LAYOUT_ALIASES: dict[Any, str] = {
    1: '1',
    '1': '1',
    'single': '1',
    '1_view': '1',
    '2v': '2v',
    '2_vertical': '2v',
    'vertical': '2v',
    '2h': '2h',
    '2_horizontal': '2h',
    'horizontal': '2h',
    4: '4',
    '4': '4',
    '4_views': '4',
    'quad': '4',
}

# Views in clockwise order for each layout
SPLIT_LAYOUT_VIEWS: dict[str, tuple[int, ...]] = {
    '1': (1,),
    '2v': (1, 2),
    '2h': (1, 2),
    '4': (1, 2, 3, 4),
}

_ACTIVE_FRAME_STYLE = 'QFrame#split_view_pane { border: 2px solid #2a82da; }'
_INACTIVE_FRAME_STYLE = 'QFrame#split_view_pane { border: 1px solid #888888; }'
_SINGLE_FRAME_STYLE = 'QFrame#split_view_pane { border: none; }'


class _PaneFocusFilter(QtCore.QObject):
    """Selects a split-view pane when the user clicks inside its VTK widget."""
    def __init__(self, manager: SplitViewManager, view_id: int, parent=None):
        super().__init__(parent)
        self.manager = manager
        self.view_id = view_id

    def eventFilter(self, obj, event) -> bool:
        if event.type() == QtCore.QEvent.MouseButtonPress:
            if (self.manager.layout_mode != '1'
                    and self.view_id != self.manager.active_view_id
                    and self.view_id in self.manager.visible_view_ids):
                self.manager.set_active_view(self.view_id)
        return False


@dataclass
class ViewportPane:
    """Per-view VTK, display, result-selection, and label state."""
    view_id: int
    frame: QFrame
    vtk_interactor: QVTKRenderWindowInteractor
    rend: vtkRenderer

    grid: vtkUnstructuredGrid = None
    grid_selected: Any = None
    selection: Any = None
    _mask_key: Any = None
    _mask_ids: Any = None
    _mask_point_ids: Any = None
    _glyph_point_extract: Any = None

    grid_mapper: vtkDataSetMapper = None
    geom_actor: vtkLODActor = None
    edge_mapper: vtkPolyDataMapper = None
    edge_actor: vtkLODActor = None

    glyph_source: Any = None
    glyphs: Any = None
    glyph_mapper: Any = None
    arrow_actor: Any = None
    glyphs_centroid: Any = None
    glyph_mapper_centroid: Any = None
    arrow_actor_centroid: Any = None

    normal_arrow_actor: Any = None
    face_fringe_actor: Any = None
    face_vector_actor: Any = None
    vector_glyph_actor: Any = None

    scalar_bar: ScalarBar = None
    corner_text_actors: dict[int, Any] = field(default_factory=dict)
    min_max_actors: list[Any] = field(default_factory=list)
    label_actors: dict[int, list[Any]] = field(default_factory=lambda: {-1: []})
    label_ids: dict[Any, Any] = field(default_factory=dict)
    highlights: dict[str, list[Any]] = field(default_factory=dict)

    cell_picker: vtkCellPicker = None
    node_picker: vtkPointPicker = None
    area_picker: vtkAreaPicker = None

    icase: int = 0
    icase_fringe: Optional[int] = None
    icase_disp: Optional[int] = None
    icase_vector: Optional[int] = None
    _is_displaced: bool = False
    _is_forces: bool = False
    _is_fringe: bool = False
    _xyz_nominal: Any = None
    xyz_cid0: Any = None
    result_location: Any = None
    title: Any = None
    min_value: Any = None
    max_value: Any = None

    focus_filter: Optional[_PaneFocusFilter] = None
    camera_observer_tag: Optional[int] = None


def normalize_split_layout(layout: Any) -> str:
    """Normalizes a split-view layout specification to '1', '2v', '2h', or '4'."""
    key = layout.lower().strip() if isinstance(layout, str) else layout
    if key not in SPLIT_LAYOUT_ALIASES:
        valid = sorted(str(k) for k in SPLIT_LAYOUT_VIEWS)
        raise ValueError(f'Unknown split view layout={layout!r}; expected one of {valid}')
    return SPLIT_LAYOUT_ALIASES[key]


def _copy_grid_geometry(src_grid: vtkUnstructuredGrid,
                        dst_grid: vtkUnstructuredGrid) -> None:
    """
    Copies mesh structure from ``src_grid`` into ``dst_grid`` with an
    independent ``vtkPoints`` copy and clean scalar/vector arrays.
    """
    dst_grid.Reset()
    if src_grid is None:
        return
    dst_grid.CopyStructure(src_grid)
    src_points = src_grid.GetPoints()
    if src_points is not None:
        pts_copy = vtkPoints()
        pts_copy.DeepCopy(src_points)
        dst_grid.SetPoints(pts_copy)
    dst_grid.GetPointData().SetActiveScalars(None)
    dst_grid.GetCellData().SetActiveScalars(None)
    dst_grid.GetPointData().SetActiveVectors(None)
    dst_grid.GetCellData().SetActiveVectors(None)
    dst_grid.Modified()


def _copy_array_or_none(arr: Any) -> Any:
    if arr is None:
        return None
    if isinstance(arr, np.ndarray):
        return arr.copy()
    return arr


class SplitViewManager:
    """
    Manages 1, 2 (vertical or horizontal), or 4 (clockwise) VTK viewports
    inside ``gui.vtk_frame``.
    """
    def __init__(self, gui: GuiCommon):
        self.gui = gui
        self.layout_mode: str = '1'
        self.active_view_id: int = 1
        self.panes: dict[int, ViewportPane] = {}
        self.sync_cameras: bool = False
        self._syncing_camera: bool = False
        self._syncing_splitters: bool = False
        self._splitters: list[QSplitter] = []
        self._initialized: bool = False

    @property
    def visible_view_ids(self) -> tuple[int, ...]:
        """The view IDs visible in the current layout, in clockwise order."""
        return SPLIT_LAYOUT_VIEWS[self.layout_mode]

    @property
    def nviews(self) -> int:
        return len(self.visible_view_ids)

    def _ensure_primary_pane(self) -> None:
        """Wraps View 1 (the GUI's original VTK interactor/renderer) on first use."""
        if self._initialized:
            return
        gui = self.gui
        frame = QFrame(gui.vtk_frame)
        frame.setObjectName('split_view_pane')
        frame.setFrameStyle(QFrame.NoFrame | QFrame.Plain)
        frame.setStyleSheet(_SINGLE_FRAME_STYLE)
        vbox = QVBoxLayout(frame)
        vbox.setContentsMargins(0, 0, 0, 0)
        vbox.setSpacing(0)

        # Move existing vtk_interactor into View 1's frame
        old_layout = gui.vtk_frame.layout()
        if old_layout is not None:
            old_layout.removeWidget(gui.vtk_interactor)
        gui.vtk_interactor.setParent(frame)
        vbox.addWidget(gui.vtk_interactor)
        if old_layout is not None:
            old_layout.addWidget(frame)

        pane1 = ViewportPane(
            view_id=1,
            frame=frame,
            vtk_interactor=gui.vtk_interactor,
            rend=gui.rend,
        )
        focus_filter = _PaneFocusFilter(self, 1, parent=frame)
        gui.vtk_interactor.installEventFilter(focus_filter)
        pane1.focus_filter = focus_filter

        self.panes[1] = pane1
        self._capture_from_gui(pane1)
        self._initialized = True

    def _capture_from_gui(self, pane: ViewportPane) -> None:
        """Snapshots the GUI's current active-view attributes into ``pane``."""
        gui = self.gui
        pane.vtk_interactor = gui.vtk_interactor
        pane.rend = gui.rend
        pane.grid = gui.grid
        pane.grid_selected = gui.grid_selected
        pane.selection = gui.selection
        pane._mask_key = gui._mask_key
        pane._mask_ids = gui._mask_ids
        pane._mask_point_ids = gui._mask_point_ids
        pane._glyph_point_extract = gui._glyph_point_extract

        pane.grid_mapper = gui.grid_mapper
        pane.geom_actor = gui.geom_actor
        pane.edge_mapper = gui.edge_mapper
        pane.edge_actor = gui.edge_actor

        pane.glyph_source = gui.glyph_source
        pane.glyphs = gui.glyphs
        pane.glyph_mapper = gui.glyph_mapper
        pane.arrow_actor = gui.arrow_actor
        pane.glyphs_centroid = gui.glyphs_centroid
        pane.glyph_mapper_centroid = gui.glyph_mapper_centroid
        pane.arrow_actor_centroid = gui.arrow_actor_centroid

        pane.normal_arrow_actor = getattr(gui, 'normal_arrow_actor', None)
        pane.face_fringe_actor = getattr(gui, 'face_fringe_actor', None)
        pane.face_vector_actor = getattr(gui, 'face_vector_actor', None)
        pane.vector_glyph_actor = getattr(gui, 'vector_glyph_actor', None)

        pane.scalar_bar = gui.scalar_bar
        pane.corner_text_actors = gui.corner_text_actors
        pane.min_max_actors = gui.min_max_actors
        pane.label_actors = gui.model_data.label_actors
        pane.label_ids = gui.model_data.label_ids
        pane.highlights = gui.mark_actions.highlights

        pane.cell_picker = gui.cell_picker
        pane.node_picker = gui.node_picker
        pane.area_picker = gui.area_picker

        pane.icase = gui.icase
        pane.icase_fringe = gui.icase_fringe
        pane.icase_disp = gui.icase_disp
        pane.icase_vector = gui.icase_vector
        pane._is_displaced = gui._is_displaced
        pane._is_forces = gui._is_forces
        pane._is_fringe = gui._is_fringe
        pane._xyz_nominal = gui._xyz_nominal
        pane.xyz_cid0 = getattr(gui, 'xyz_cid0', None)
        pane.result_location = gui.result_location
        pane.title = gui.title
        pane.min_value = gui.min_value
        pane.max_value = gui.max_value

    def _apply_to_gui(self, pane: ViewportPane) -> None:
        """Restores ``pane``'s attributes onto ``gui`` so all commands target it."""
        gui = self.gui
        gui.vtk_interactor = pane.vtk_interactor
        gui.rend = pane.rend
        gui.grid = pane.grid
        gui.grid_selected = pane.grid_selected
        gui.selection = pane.selection
        gui._mask_key = pane._mask_key
        gui._mask_ids = pane._mask_ids
        gui._mask_point_ids = pane._mask_point_ids
        gui._glyph_point_extract = pane._glyph_point_extract

        gui.grid_mapper = pane.grid_mapper
        gui.geom_actor = pane.geom_actor
        gui.geometry_actors['main'] = pane.geom_actor
        gui.edge_mapper = pane.edge_mapper
        gui.edge_actor = pane.edge_actor

        gui.glyph_source = pane.glyph_source
        gui.glyphs = pane.glyphs
        gui.glyph_mapper = pane.glyph_mapper
        gui.arrow_actor = pane.arrow_actor
        gui.glyphs_centroid = pane.glyphs_centroid
        gui.glyph_mapper_centroid = pane.glyph_mapper_centroid
        gui.arrow_actor_centroid = pane.arrow_actor_centroid

        gui.normal_arrow_actor = pane.normal_arrow_actor
        gui.face_fringe_actor = pane.face_fringe_actor
        gui.face_vector_actor = pane.face_vector_actor
        gui.vector_glyph_actor = pane.vector_glyph_actor

        gui.scalar_bar = pane.scalar_bar
        gui.corner_text_actors = pane.corner_text_actors
        gui.min_max_actors = pane.min_max_actors
        gui.model_data.label_actors = pane.label_actors
        gui.model_data.label_ids = pane.label_ids
        gui.mark_actions.highlights = pane.highlights

        gui.cell_picker = pane.cell_picker
        gui.node_picker = pane.node_picker
        gui.area_picker = pane.area_picker

        gui.icase = pane.icase
        gui.icase_fringe = pane.icase_fringe
        gui.icase_disp = pane.icase_disp
        gui.icase_vector = pane.icase_vector
        gui._is_displaced = pane._is_displaced
        gui._is_forces = pane._is_forces
        gui._is_fringe = pane._is_fringe
        gui._xyz_nominal = pane._xyz_nominal
        if pane.xyz_cid0 is not None or hasattr(gui, 'xyz_cid0'):
            gui.xyz_cid0 = pane.xyz_cid0
        gui.result_location = pane.result_location
        gui.title = pane.title
        gui.min_value = pane.min_value
        gui.max_value = pane.max_value

    def _create_secondary_pane(self, view_id: int) -> ViewportPane:
        """Creates a new VTK viewport pane (2, 3, or 4) cloned from View 1."""
        gui = self.gui
        src_pane = self.panes[1]
        prev_active_id = self.active_view_id
        self._capture_from_gui(self.panes[prev_active_id])

        frame = QFrame(gui.vtk_frame)
        frame.setObjectName('split_view_pane')
        frame.setStyleSheet(_INACTIVE_FRAME_STYLE)
        vbox = QVBoxLayout(frame)
        vbox.setContentsMargins(0, 0, 0, 0)
        vbox.setSpacing(0)

        interactor = QVTKRenderWindowInteractor(parent=frame)
        vbox.addWidget(interactor)

        rend = vtkRenderer()
        rend.SetUseDepthPeeling(True)
        rend.SetMaximumNumberOfPeels(100)
        rend.SetOcclusionRatio(0.0)
        settings = gui.settings
        if settings.use_parallel_projection:
            rend.GetActiveCamera().ParallelProjectionOn()
        rend.SetBackground(*settings.background_color)

        rw = interactor.GetRenderWindow()
        # Match offscreen rendering mode if the primary window is headless
        if src_pane.vtk_interactor.GetRenderWindow().GetOffScreenRendering():
            rw.SetOffScreenRendering(1)
        rw.AddRenderer(rend)

        grid = vtkUnstructuredGrid()
        _copy_grid_geometry(src_pane.grid, grid)

        grid_mapper = vtkDataSetMapper()
        grid_mapper.SetInputData(grid)

        geom_actor = vtkLODActor()
        geom_actor.DragableOff()
        geom_actor.SetMapper(grid_mapper)
        rend.AddActor(geom_actor)

        edge_actor = vtkLODActor()
        edge_actor.DragableOff()
        edge_mapper = vtkPolyDataMapper()

        glyph_source, glyphs, glyph_mapper, arrow_actor = build_glyph(grid)
        rend.AddActor(arrow_actor)

        glyphs_centroid = vtkGlyph3D()
        glyphs_centroid.SetVectorModeToUseVector()
        glyphs_centroid.SetScaleModeToScaleByVector()
        glyphs_centroid.SetColorModeToColorByScale()
        glyphs_centroid.ScalingOn()
        glyphs_centroid.ClampingOn()
        glyphs_centroid.SetSourceConnection(glyph_source.GetOutputPort())

        glyph_mapper_centroid = vtkPolyDataMapper()
        glyph_mapper_centroid.SetInputConnection(glyphs_centroid.GetOutputPort())
        glyph_mapper_centroid.ScalarVisibilityOff()

        arrow_actor_centroid = vtkLODActor()
        arrow_actor_centroid.SetMapper(glyph_mapper_centroid)

        scalar_bar = ScalarBar(settings)
        scalar_bar.update_position(is_horizontal=settings.is_horizontal_scalar_bar)

        cell_picker = vtkCellPicker()
        node_picker = vtkPointPicker()
        area_picker = vtkAreaPicker()
        cell_picker.SetTolerance(0.001)
        node_picker.SetTolerance(0.001)

        pane = ViewportPane(
            view_id=view_id,
            frame=frame,
            vtk_interactor=interactor,
            rend=rend,
            grid=grid,
            grid_selected=grid,
            grid_mapper=grid_mapper,
            geom_actor=geom_actor,
            edge_mapper=edge_mapper,
            edge_actor=edge_actor,
            glyph_source=glyph_source,
            glyphs=glyphs,
            glyph_mapper=glyph_mapper,
            arrow_actor=arrow_actor,
            glyphs_centroid=glyphs_centroid,
            glyph_mapper_centroid=glyph_mapper_centroid,
            arrow_actor_centroid=arrow_actor_centroid,
            scalar_bar=scalar_bar,
            corner_text_actors={},
            min_max_actors=[],
            label_actors={-1: []},
            label_ids={},
            highlights={},
            cell_picker=cell_picker,
            node_picker=node_picker,
            area_picker=area_picker,
            icase=-1,
            icase_fringe=None,
            icase_disp=None,
            icase_vector=None,
            _xyz_nominal=_copy_array_or_none(src_pane._xyz_nominal),
            xyz_cid0=_copy_array_or_none(src_pane.xyz_cid0),
        )
        focus_filter = _PaneFocusFilter(self, view_id, parent=frame)
        interactor.installEventFilter(focus_filter)
        pane.focus_filter = focus_filter
        self.panes[view_id] = pane

        # Temporarily activate the new pane so standard pyNastran helpers
        # (lighting/screen-scale observers, min/max actors, scalar bar,
        # corner text, edges, mouse style) attach cleanly to this pane.
        self._apply_to_gui(pane)
        try:
            install_lighting_observer(gui)
            install_screen_scale_observer(gui)
            xyz = [0., 0., 0.]
            pane.min_max_actors.append(create_annotation(gui, 'Min', *xyz))
            pane.min_max_actors.append(create_annotation(gui, 'Max', *xyz))
            for actor in pane.min_max_actors:
                actor.SetVisibility(False)

            gui.build_lookup_table()
            pane.scalar_bar.set_style()
            corner_text_size = settings.corner_text_size
            dtext_size = corner_text_size + 1
            create_text = gui.tool_actions.create_text
            prev_itext = gui.tool_actions.itext
            gui.tool_actions.itext = 0
            try:
                create_text([5, 5 + 3 * dtext_size], 'Max  ', text_size=corner_text_size)
                create_text([5, 5 + 2 * dtext_size], 'Min  ', text_size=corner_text_size)
                create_text([5, 5 + 1 * dtext_size], 'Word1', text_size=corner_text_size)
                create_text([5, 5], 'Word2', text_size=corner_text_size)
            finally:
                gui.tool_actions.itext = prev_itext
            if src_pane.icase in gui.result_cases:
                gui.turn_corner_text_on()

            color_function = (
                gui.color_function_black if settings.is_edges_black
                else gui.color_function)
            create_edges_from_grid(
                pane.grid_selected, pane.edge_mapper, pane.edge_actor,
                color_function, is_edges_visible=settings.is_edges_visible)
            rend.AddActor(pane.edge_actor)
            gui.apply_edge_settings()

            gui.mouse_actions.setup_mouse_buttons(mode='default', force=True)
            gui.mouse_actions.set_style()
            interactor.Initialize()

            # Match View 1's camera and (if loaded) current result case
            rend.GetActiveCamera().DeepCopy(src_pane.rend.GetActiveCamera())
            if src_pane.icase in gui.result_cases:
                gui.cycle_results_explicit(src_pane.icase, explicit=True)
            else:
                rend.ResetCamera()
            self._capture_from_gui(pane)
        finally:
            self._apply_to_gui(self.panes[prev_active_id])

        if self.sync_cameras:
            self._install_camera_observer(pane)
        return pane

    def _clear_vtk_frame_layout(self) -> None:
        """Detaches all panes from existing splitters without destroying them."""
        gui = self.gui
        for pane in self.panes.values():
            pane.frame.hide()
            pane.frame.setParent(gui.vtk_frame)

        layout = gui.vtk_frame.layout()
        if layout is not None:
            while layout.count():
                item = layout.takeAt(0)
                widget = item.widget()
                if widget is not None and widget not in [p.frame for p in self.panes.values()]:
                    widget.setParent(None)
                    widget.deleteLater()

        for splitter in self._splitters:
            splitter.setParent(None)
            splitter.deleteLater()
        self._splitters.clear()

    def set_layout(self, layout: Any) -> str:
        """
        Switches the split-view layout to '1', '2v', '2h', or '4'.

        Layout mapping:
        - '1'  : [1]
        - '2v' : [1 | 2]
        - '2h' : [1 / 2]
        - '4'  : [[1 | 2] / [4 | 3]]  (clockwise)
        """
        mode = normalize_split_layout(layout)
        self._ensure_primary_pane()
        self._capture_from_gui(self.panes[self.active_view_id])

        needed_ids = SPLIT_LAYOUT_VIEWS[mode]
        for view_id in needed_ids:
            if view_id not in self.panes:
                self._create_secondary_pane(view_id)

        self._clear_vtk_frame_layout()
        root_layout = self.gui.vtk_frame.layout()

        if mode == '1':
            pane1 = self.panes[1]
            root_layout.addWidget(pane1.frame)
            pane1.frame.show()
        elif mode == '2v':
            splitter = QSplitter(QtCore.Qt.Horizontal, self.gui.vtk_frame)
            splitter.addWidget(self.panes[1].frame)
            splitter.addWidget(self.panes[2].frame)
            splitter.setSizes([1, 1])
            root_layout.addWidget(splitter)
            self._splitters.append(splitter)
            self.panes[1].frame.show()
            self.panes[2].frame.show()
        elif mode == '2h':
            splitter = QSplitter(QtCore.Qt.Vertical, self.gui.vtk_frame)
            splitter.addWidget(self.panes[1].frame)
            splitter.addWidget(self.panes[2].frame)
            splitter.setSizes([1, 1])
            root_layout.addWidget(splitter)
            self._splitters.append(splitter)
            self.panes[1].frame.show()
            self.panes[2].frame.show()
        elif mode == '4':
            # Clockwise order: Top-Left=1, Top-Right=2, Bottom-Right=3, Bottom-Left=4
            top_splitter = QSplitter(QtCore.Qt.Horizontal, self.gui.vtk_frame)
            top_splitter.addWidget(self.panes[1].frame)
            top_splitter.addWidget(self.panes[2].frame)
            top_splitter.setSizes([1, 1])

            btm_splitter = QSplitter(QtCore.Qt.Horizontal, self.gui.vtk_frame)
            btm_splitter.addWidget(self.panes[4].frame)
            btm_splitter.addWidget(self.panes[3].frame)
            btm_splitter.setSizes([1, 1])

            # Lock top and bottom horizontal dividers so the 4-view layout
            # always stays a 2x2 quad (aligned crosshair) rather than staggering.
            top_splitter.splitterMoved.connect(
                lambda _pos, _idx, src=top_splitter, dst=btm_splitter:
                self._sync_quad_splitters(src, dst))
            btm_splitter.splitterMoved.connect(
                lambda _pos, _idx, src=btm_splitter, dst=top_splitter:
                self._sync_quad_splitters(src, dst))

            main_splitter = QSplitter(QtCore.Qt.Vertical, self.gui.vtk_frame)
            main_splitter.addWidget(top_splitter)
            main_splitter.addWidget(btm_splitter)
            main_splitter.setSizes([1, 1])

            root_layout.addWidget(main_splitter)
            self._splitters.extend([top_splitter, btm_splitter, main_splitter])
            for view_id in (1, 2, 3, 4):
                self.panes[view_id].frame.show()

        self.layout_mode = mode
        is_split = (mode != '1')
        for pane in self.panes.values():
            pane.scalar_bar.set_compact_mode(is_split)
        if self.active_view_id not in needed_ids:
            self.set_active_view(1)
        else:
            self._update_pane_styles()
            self._update_sidebar_button()

        for view_id in needed_ids:
            self.panes[view_id].vtk_interactor.Render()
        return mode

    def set_active_view(self, view_id: int) -> int:
        """Selects ``view_id`` (1..4) as the active view for results and labels."""
        self._ensure_primary_pane()
        visible = self.visible_view_ids
        if view_id not in visible:
            raise ValueError(
                f'view_id={view_id} is not visible in layout={self.layout_mode!r}; '
                f'available views={visible}'
            )
        if view_id != self.active_view_id:
            self._capture_from_gui(self.panes[self.active_view_id])
            self.active_view_id = view_id
            self._apply_to_gui(self.panes[view_id])

        self._update_pane_styles()
        self._update_sidebar_button()
        return self.active_view_id

    def cycle_active_view(self) -> int:
        """Advances the active view in clockwise order (1 -> 2 -> 3 -> 4 -> 1)."""
        visible = self.visible_view_ids
        if len(visible) <= 1:
            return self.active_view_id
        idx = visible.index(self.active_view_id)
        next_view_id = visible[(idx + 1) % len(visible)]
        return self.set_active_view(next_view_id)

    def _sync_quad_splitters(self, src: QSplitter, dst: QSplitter) -> None:
        """Keeps top and bottom horizontal splitters aligned in a 2x2 quad."""
        if self._syncing_splitters:
            return
        self._syncing_splitters = True
        try:
            sizes = src.sizes()
            if dst.sizes() != sizes:
                dst.setSizes(sizes)
        finally:
            self._syncing_splitters = False

    def _update_pane_styles(self) -> None:
        is_single = (self.layout_mode == '1')
        for view_id, pane in self.panes.items():
            if is_single:
                pane.frame.setStyleSheet(_SINGLE_FRAME_STYLE)
            elif view_id == self.active_view_id:
                pane.frame.setStyleSheet(_ACTIVE_FRAME_STYLE)
            else:
                pane.frame.setStyleSheet(_INACTIVE_FRAME_STYLE)

    def _update_sidebar_button(self) -> None:
        res_widget = getattr(self.gui, 'res_widget', None)
        if res_widget is not None and hasattr(res_widget, 'update_split_view_button'):
            res_widget.update_split_view_button(self.active_view_id, self.nviews)
        legend_obj = getattr(self.gui, 'legend_obj', None)
        anim_win = getattr(legend_obj, '_animation_window', None)
        if anim_win is not None and hasattr(anim_win, 'update_split_view_button'):
            anim_win.update_split_view_button(
                self.active_view_id, self.nviews, sync_cases=True)

    def sync_geometry_from_active(self, reset_labels: bool=True) -> None:
        """
        Syncs newly loaded geometry/points from the active pane to all other
        existing split-view panes (copying ``vtkPoints`` and ``xyz_cid0``)
        and clears stale labels/highlights on reload.
        """
        if not self._initialized or len(self.panes) <= 1:
            return
        gui = self.gui
        src_id = self.active_view_id
        src_pane = self.panes[src_id]
        if reset_labels:
            gui.mark_actions.clear_highlight('.*', render=False)
        self._capture_from_gui(src_pane)

        settings = gui.settings
        for view_id, pane in self.panes.items():
            if view_id == src_id:
                continue
            self._apply_to_gui(pane)
            try:
                gui.reset_labels(reset_minus1=reset_labels)
                if reset_labels:
                    gui.mark_actions.clear_highlight('.*', render=False)
                _copy_grid_geometry(src_pane.grid, pane.grid)
                pane.grid_selected = pane.grid
                pane.selection = None
                pane._mask_key = None
                pane._mask_ids = None
                pane._mask_point_ids = None
                pane._glyph_point_extract = None
                pane._is_displaced = False
                pane._xyz_nominal = _copy_array_or_none(src_pane._xyz_nominal)
                pane.xyz_cid0 = _copy_array_or_none(src_pane.xyz_cid0)
                pane.grid_mapper.SetInputData(pane.grid_selected)

                color_function = (
                    gui.color_function_black if settings.is_edges_black
                    else gui.color_function)
                create_edges_from_grid(
                    pane.grid_selected, pane.edge_mapper, pane.edge_actor,
                    color_function, is_edges_visible=settings.is_edges_visible)
                gui.apply_edge_settings()
                pane.rend.GetActiveCamera().DeepCopy(src_pane.rend.GetActiveCamera())
                if src_pane.icase in gui.result_cases:
                    gui.cycle_results_explicit(src_pane.icase, explicit=True)
                self._capture_from_gui(pane)
            finally:
                self._apply_to_gui(src_pane)

    #---------------------------------------------------------------------------
    # Camera sync
    def set_sync_cameras(self, enabled: bool) -> None:
        """Enables or disables synchronized cameras across visible views."""
        self.sync_cameras = bool(enabled)
        if not self._initialized:
            return
        for pane in self.panes.values():
            if self.sync_cameras:
                self._install_camera_observer(pane)
            else:
                self._remove_camera_observer(pane)

    def _install_camera_observer(self, pane: ViewportPane) -> None:
        if pane.camera_observer_tag is not None:
            return
        cam = pane.rend.GetActiveCamera()
        tag = cam.AddObserver(
            'ModifiedEvent',
            lambda obj, event, vid=pane.view_id: self._on_camera_modified(vid),
        )
        pane.camera_observer_tag = tag

    def _remove_camera_observer(self, pane: ViewportPane) -> None:
        if pane.camera_observer_tag is None:
            return
        cam = pane.rend.GetActiveCamera()
        cam.RemoveObserver(pane.camera_observer_tag)
        pane.camera_observer_tag = None

    def _on_camera_modified(self, source_view_id: int) -> None:
        if not self.sync_cameras or self._syncing_camera:
            return
        if source_view_id not in self.visible_view_ids:
            return
        src_cam = self.panes[source_view_id].rend.GetActiveCamera()
        self._syncing_camera = True
        try:
            for vid in self.visible_view_ids:
                if vid == source_view_id:
                    continue
                dst_pane = self.panes[vid]
                dst_cam = dst_pane.rend.GetActiveCamera()
                dst_cam.SetPosition(src_cam.GetPosition())
                dst_cam.SetFocalPoint(src_cam.GetFocalPoint())
                dst_cam.SetViewUp(src_cam.GetViewUp())
                dst_cam.SetParallelProjection(src_cam.GetParallelProjection())
                dst_cam.SetParallelScale(src_cam.GetParallelScale())
                dst_pane.rend.ResetCameraClippingRange()
                dst_pane.vtk_interactor.Render()
        finally:
            self._syncing_camera = False

    def finalize(self) -> None:
        """Cleans up all VTK render windows cleanly before Qt destroys HWNDs."""
        if hasattr(self.gui, 'stop_animation'):
            self.gui.stop_animation(show_msg=False)
        self.set_sync_cameras(False)
        if self._initialized and self.active_view_id != 1 and 1 in self.panes:
            self._capture_from_gui(self.panes[self.active_view_id])
            self.active_view_id = 1
            self._apply_to_gui(self.panes[1])

        for view_id, pane in list(self.panes.items()):
            try:
                if pane.focus_filter is not None:
                    pane.vtk_interactor.removeEventFilter(pane.focus_filter)
                    pane.focus_filter = None
                pane.rend.RemoveAllObservers()
                pane.rend.RemoveAllViewProps()
                pane.vtk_interactor.Finalize()
            except Exception:
                pass
            if view_id != 1:
                self.panes.pop(view_id, None)
