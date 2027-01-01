"""
Contact and glue display: source/target regions of each contact (BCTSET) and
glue (BGSET) pair drawn as colored surfaces.

defines:
 - ContactRegion
 - ContactPair
 - get_element_faces(element_type, corner_node_ids, face_node_ids=None)
 - ContactDisplayObject
 - ContactDisplayWindow

+----------------------------------------------------------+
| +------------------------------------------------------+ |
| | Kind    | Set | Source (blue) | Target (red) | Faces | |
| | contact | 101 |       1       |       2      |  160  | |
| | glue    |  10 |       3       |       4      |   20  | |
| +------------------------------------------------------+ |
| [ ] Labels   Opacity: [0.8]                              |
|        [Show Selected] [Show All] [Clear] [Close]        |
+----------------------------------------------------------+

The loader supplies the regions/pairs with ``ContactDisplayObject.set_contact``
(nastran: BSURF/BSURFS/BCPROP + BCTSET/BGSET; nastranv also BCPROPS).

Notes
-----
- A region (a BSURF/BSURFS/BCPROP/BCPROPS id) is the faces of its elements:
  a shell is its corner polygon; a BSURFS solid face is the element face
  through its 3 grids.  Without the grids (nastranv BSURFS, BCPROPS), every
  face of the solid is drawn.
- The regions are drawn at the undeformed node locations.
- TODO: BCBODY/BCONP/BLSEG (SOL 400/line contact) aren't drawn.
"""
from __future__ import annotations
from typing import Optional, TYPE_CHECKING

import numpy as np
from qtpy.QtCore import Qt
from qtpy.QtWidgets import (
    QDialog, QLabel, QLineEdit, QPushButton, QCheckBox, QTableWidget, QTableWidgetItem,
    QHBoxLayout, QVBoxLayout, QHeaderView, QAbstractItemView)

from pyNastran.gui.vtk_util import vtk_to_numpy
from pyNastran.gui.headless_draw import draw_patches
from pyNastran.gui.plugins.module import Module
if TYPE_CHECKING:  # pragma: no cover
    from pyNastran.gui.main_window import MainWindow

#: the highlight set name of the drawn regions
CONTACT_HIGHLIGHT_NAME = 'contact_display'
SOURCE_COLOR = (0.15, 0.35, 0.95)
TARGET_COLOR = (0.95, 0.2, 0.15)

#: the corner faces (0-based into the corner nodes) of each solid
SOLID_FACES = {
    4: [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)],  # CTETRA
    5: [(0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)],  # CPYRAM
    6: [(0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (0, 2, 5, 3)],  # CPENTA
    8: [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5),
        (2, 3, 7, 6), (3, 0, 4, 7)],  # CHEXA
}
#: the number of corner nodes of each element type (the first nodes)
NCORNERS = {
    'CTRIA3': 3, 'CTRIA6': 3, 'CTRIAR': 3, 'CTRIAX': 3, 'CTRIAX6': 3,
    'CQUAD4': 4, 'CQUAD8': 4, 'CQUADR': 4, 'CQUAD': 4, 'CQUADX': 4, 'CSHEAR': 4,
    'CTETRA': 4, 'CPYRAM': 5, 'CPENTA': 6, 'CHEXA': 8,
}
SOLID_TYPES = {'CTETRA', 'CPYRAM', 'CPENTA', 'CHEXA'}


class ContactRegion:
    """a source/target region: polygons (node ids) of element faces"""
    def __init__(self, region_id: int, card_type: str, faces: list[np.ndarray],
                 element_ids: np.ndarray):
        #: the BSURF/BSURFS/BCPROP/BCPROPS id
        self.region_id = region_id
        #: e.g., 'BSURF' or 'BSURF+BCPROP' (if an id is on several cards)
        self.card_type = card_type
        #: each face's corner node ids (in order)
        self.faces = faces
        self.element_ids = element_ids

    def __repr__(self) -> str:
        return (f'ContactRegion({self.region_id}, {self.card_type!r}, '
                f'nfaces={len(self.faces)}, nelements={len(self.element_ids)})')


class ContactPair:
    """a contact (BCTSET) or glue (BGSET) source/target pair"""
    def __init__(self, kind: str, set_id: int, source_id: int, target_id: int):
        #: 'contact' or 'glue'
        self.kind = kind
        #: the BCTSET/BGSET id
        self.set_id = set_id
        self.source_id = source_id
        self.target_id = target_id

    def __repr__(self) -> str:
        return f'ContactPair({self.kind!r}, {self.set_id}, {self.source_id}, {self.target_id})'


def get_element_faces(element_type: str, corner_node_ids: np.ndarray,
                      face_node_ids: Optional[np.ndarray]=None) -> list[np.ndarray]:
    """
    Gets the faces of an element for a contact region

    Parameters
    ----------
    element_type : str
        'CQUAD4', 'CHEXA', ...
    corner_node_ids : (ncorner, ) int ndarray
        the corner nodes (the element's first nodes)
    face_node_ids : (3, ) int ndarray; default=None
        a BSURFS face's 3 grids (solids only); None -> every face

    Returns
    -------
    faces : list[(n, ) int ndarray]
        shell -> its corner polygon; solid -> the face through the grids
        ([] if no face has them) or every face
    """
    corner_node_ids = np.asarray(corner_node_ids)
    if element_type not in SOLID_TYPES:
        return [corner_node_ids]
    faces = [corner_node_ids[list(face)] for face in SOLID_FACES[len(corner_node_ids)]]
    if face_node_ids is None:
        return faces
    face_set = {int(nid) for nid in face_node_ids if nid}
    return [face for face in faces if face_set <= set(face.tolist())][:1]


def merge_regions(regions: dict[int, ContactRegion], region: ContactRegion) -> None:
    """adds a region; an id on several cards (BSURF + BCPROP) is merged"""
    old = regions.get(region.region_id)
    if old is None:
        regions[region.region_id] = region
        return
    old.card_type += f'+{region.card_type}'
    old.faces += region.faces
    old.element_ids = np.union1d(old.element_ids, region.element_ids)


class ContactDisplayObject(Module):
    """
    draws the contact/glue regions of the main model

    It's a GUI plugin (``pyNastran/gui/plugins/__init__.py``; Tools >
    Contact / Glue...), only shown for nastran/nastranv; the GUI gets it
    with ``gui.contact_display_obj`` (None if it isn't loaded).
    """
    formats = ('nastran', 'nastranv')
    script_methods = ('list_pairs', 'show_contact_pairs', 'clear_display')

    def __init__(self, gui: MainWindow):
        super().__init__(gui)
        self.regions: dict[int, ContactRegion] = {}
        self.pairs: list[ContactPair] = []
        self.window: Optional[ContactDisplayWindow] = None

    def get_tools_checkables(self):
        """the Tools menu entry"""
        tools = [
            ('contact_display', 'Contact / Glue...', '', None,
             'Show the source/target surfaces of the contact (BCTSET) and glue (BGSET) pairs',
             self.show_menu),
        ]
        return tools, {}

    def clear(self) -> None:
        """called before a new main model is loaded"""
        self.regions = {}
        self.pairs = []
        if self.window is not None:
            self.window.fill_table()

    def set_contact(self, regions: dict[int, ContactRegion], pairs: list[ContactPair]) -> None:
        """the loader's regions and pairs"""
        self.regions = regions
        self.pairs = pairs
        if self.window is not None:
            self.window.fill_table()

    def get_patches(self, pairs: list[ContactPair], opacity: float=0.8,
                    label: bool=False) -> list[dict]:
        """the draw_patches polygons of the pairs (source blue, target red)"""
        nid_to_xyz = self._nid_to_xyz()
        patches = []
        for pair in pairs:
            for region_id, color, side in [(pair.source_id, SOURCE_COLOR, 'S'),
                                           (pair.target_id, TARGET_COLOR, 'T')]:
                region = self.regions.get(region_id)
                if region is None:
                    continue
                for iface, face in enumerate(region.faces):
                    corners = [nid_to_xyz[nid] for nid in face.tolist() if nid in nid_to_xyz]
                    if len(corners) < 3:
                        continue
                    patch = {'corners': np.array(corners), 'color': color, 'opacity': opacity}
                    if label and iface == 0:
                        patch['label'] = f'{pair.kind} {pair.set_id} {side}{region_id}'
                    patches.append(patch)
        return patches

    def _nid_to_xyz(self) -> dict[int, np.ndarray]:
        gui = self.gui
        xyz = vtk_to_numpy(gui.grid.GetPoints().GetData())
        node_ids = np.asarray(gui.node_ids)
        n = min(len(xyz), len(node_ids))
        return dict(zip(node_ids[:n].tolist(), xyz[:n].astype('float64')))

    def show_pairs(self, pairs: Optional[list[ContactPair]]=None, opacity: float=0.8,
                   label: bool=False) -> int:
        """
        Draws the source/target regions of pairs (default: all)

        Returns
        -------
        npatches : int
            the number of faces drawn
        """
        gui = self.gui
        if pairs is None:
            pairs = self.pairs
        self.clear_display()
        patches = self.get_patches(pairs, opacity=opacity, label=label)
        if patches:
            draw_patches(gui, patches, name=CONTACT_HIGHLIGHT_NAME)
        gui.log_info(f'contact display: {len(pairs)} pairs; {len(patches)} faces')
        return len(patches)

    def clear_display(self) -> None:
        self.gui.mark_actions.clear_highlight(CONTACT_HIGHLIGHT_NAME)

    def list_pairs(self) -> dict:
        """Return the loaded contact (BCTSET) and glue (BGSET) pairs as JSON."""
        rows = []
        for pair in self.pairs:
            nfaces = sum(len(self.regions[rid].faces)
                         for rid in (pair.source_id, pair.target_id)
                         if rid in self.regions)
            rows.append({
                'kind': pair.kind,
                'set_id': int(pair.set_id),
                'source_id': int(pair.source_id),
                'target_id': int(pair.target_id),
                'nfaces': int(nfaces),
            })
        return {
            'npairs': len(rows),
            'nregions': len(self.regions),
            'pairs': rows,
        }

    def show_contact_pairs(self, set_ids: Optional[list[int]] = None,
                           kind: str = '', opacity: float = 0.8,
                           label: bool = False) -> dict:
        """Draw source (blue) and target (red) contact/glue surfaces and return counts."""
        pairs = list(self.pairs)
        if set_ids is not None:
            want = {int(s) for s in set_ids}
            pairs = [p for p in pairs if p.set_id in want]
        if kind:
            k_low = kind.lower()
            pairs = [p for p in pairs if p.kind.lower() == k_low]
        nfaces = self.show_pairs(pairs, opacity=float(opacity), label=bool(label))
        return {'npairs': len(pairs), 'nfaces': int(nfaces)}

    def show_menu(self) -> ContactDisplayWindow:
        """shows the Contact/Glue dialog (made on first use)"""
        if self.window is None:
            self.window = self.add_window(ContactDisplayWindow(self))
        self.window.fill_table()
        self.window.show()
        self.window.raise_()
        self.window.activateWindow()
        return self.window


class ContactDisplayWindow(QDialog):
    """the Contact/Glue dialog (non-modal)"""
    def __init__(self, contact: ContactDisplayObject):
        super().__init__(contact.gui)
        self.contact = contact
        self.setWindowTitle('Contact / Glue')

        self.table = QTableWidget(0, 5, self)
        self.table.setHorizontalHeaderLabels(
            ['Kind', 'Set', 'Source (blue)', 'Target (red)', 'Faces'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.label_checkbox = QCheckBox('Labels', self)
        self.opacity_edit = QLineEdit('0.8', self)
        self.status_label = QLabel('', self)
        self.show_button = QPushButton('Show Selected', self)
        self.show_all_button = QPushButton('Show All', self)
        self.clear_button = QPushButton('Clear', self)
        self.close_button = QPushButton('Close', self)

        options = QHBoxLayout()
        options.addWidget(self.label_checkbox)
        options.addWidget(QLabel('Opacity:', self))
        options.addWidget(self.opacity_edit)
        options.addWidget(self.status_label, stretch=1)
        buttons = QHBoxLayout()
        buttons.addStretch()
        for button in (self.show_button, self.show_all_button, self.clear_button,
                       self.close_button):
            buttons.addWidget(button)
        vbox = QVBoxLayout(self)
        vbox.addWidget(self.table, stretch=1)
        vbox.addLayout(options)
        vbox.addLayout(buttons)
        self.resize(560, 360)

        self.show_button.clicked.connect(self.on_show_selected)
        self.show_all_button.clicked.connect(self.on_show_all)
        self.clear_button.clicked.connect(self.contact.clear_display)
        self.table.cellDoubleClicked.connect(self.on_show_selected)
        self.close_button.clicked.connect(self.close)

    def fill_table(self) -> None:
        contact = self.contact
        self.table.setRowCount(len(contact.pairs))
        for irow, pair in enumerate(contact.pairs):
            nfaces = sum(len(contact.regions[region_id].faces)
                         for region_id in (pair.source_id, pair.target_id)
                         if region_id in contact.regions)
            values = [pair.kind, pair.set_id, pair.source_id, pair.target_id, nfaces]
            for icol, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                item.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                self.table.setItem(irow, icol, item)
        self.status_label.setText(f'{len(contact.pairs)} pairs, {len(contact.regions)} regions')

    def _opacity(self) -> float:
        try:
            return min(max(float(self.opacity_edit.text()), 0.), 1.)
        except ValueError:
            return 0.8

    def on_show_selected(self, *unused_args) -> int:
        irows = sorted({index.row() for index in self.table.selectedIndexes()})
        pairs = [self.contact.pairs[irow] for irow in irows]
        if not pairs:
            self.contact.gui.log_error('select one or more contact/glue pairs')
            return 0
        return self.contact.show_pairs(pairs, opacity=self._opacity(),
                                       label=self.label_checkbox.isChecked())

    def on_show_all(self) -> int:
        return self.contact.show_pairs(opacity=self._opacity(),
                                       label=self.label_checkbox.isChecked())


if __name__ == '__main__':  # pragma: no cover
    # debug this menu on its own (see pyNastran.gui.menus.menu_debug)
    import os
    from pyNastran.gui.menus.menu_debug import MODEL_PATH, run_menu
    run_menu('contact_display', 'Contact / Glue...',
             default_input=os.path.join(MODEL_PATH, 'nx', 'contact_model.bdf'),
             default_results='',
             default_format='nastran')
