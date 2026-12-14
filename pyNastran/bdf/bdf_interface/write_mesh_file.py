# coding: utf-8
"""
This file defines:
  - WriteMesh

"""
from __future__ import annotations
import os
import re
import sys
import warnings
from pathlib import PurePath
from io import IOBase, StringIO
from collections import defaultdict
from typing import TextIO, Optional, Any, cast, TYPE_CHECKING

import numpy as np

from pyNastran.utils import PathLike
from pyNastran.bdf.field_writer_8 import print_card_8
from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdf.bdf_interface.attributes import BDFAttributes
from pyNastran.bdf.bdf_interface.write_mesh import Writer
#from pyNastran.bdf.bdf_interface.write_mesh_utils import (
#    find_aero_location, write_dict, write_list, get_properties_by_element_type)
#from pyNastran.bdf.bdf_interface.utils import sorteddict
from pyNastran.bdf.write_path import write_include

#try:
#    from natsort import natsorted
#except ModuleNotFoundError:
#    natsorted = sorted

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger
    from pyNastran.utils import PathLike
    from pyNastran.bdf.bdf import BDF, DESVAR
    TextFile = StringIO | TextIO


class WriteMesh(BDFAttributes):
    """
    Defines methods for writing cards

    Major methods:
      - model.write_bdf(...)
      - model.write_bdfs(...)
      - model.echo_bdf(...)
      - model.auto_reject_bdf(...)

    """
    def __init__(self):
        """creates methods for writing cards"""
        BDFAttributes.__init__(self)
        self._auto_reject = True
        self.cards_to_read = set()

    def get_encoding(self, encoding: Optional[str]=None) -> str:
        """gets the TextFile encoding"""
        return self.writer.get_encoding(encoding)

    def _reorganize_sets(self) -> None:
        """sorts the sets because ..."""
        for set_id, set_obj in self.sets.items():
            assert isinstance(set_obj.ids, list), set_obj.get_stats()
            set_obj.ids.sort()

    def apply_wtmass(self) -> None:
        #self._reorganize_sets()
        if 'WTMASS' not in self.params:
            return
        wtmass = self.params['WTMASS'].values[0]
        assert isinstance(wtmass, float), wtmass
        if wtmass == 1.0:
            return
        self.params['WTMASS'].values[0] = 1.0

        is_error = False
        for sid, nsms in self.nsms.items():
            for nsm in nsms:
                nsm.value *= wtmass

        for mid, mat in self.materials.items():
            try:
                mat.rho *= wtmass
            except:
                print(mat.get_stats())
                is_error = True

        for eid, elem in self.masses.items():
            try:
                if elem.type == 'CONM2':
                    elem.mass *= wtmass
                    elem.I *= wtmass
                else:
                    raise NotImplementedError(elem.get_stats())
            except:
                print(elem.get_stats())

        skip_properties = {'PSOLID'}
        for pid, prop in self.properties.items():
            prop_type = prop.type
            if prop_type in skip_properties:
                continue

            if prop_type == 'PBUSH':
                if prop.mass is not None:
                    prop.mass *= wtmass
            else:
                try:
                    prop.nsm *= wtmass
                except:
                    print(prop.get_stats())
                    is_error = True
        if is_error:
            raise RuntimeError('stopping...')

    def write_h5(self, out_filename: PathLike) -> None:
        from tables import File
        with File(out_filename, 'w') as hdf5_file:
            self.writer.write_h5(hdf5_file)

    def write_bdf(self, out_filename: Optional[PathLike | StringIO]=None,
                  encoding: Optional[str]=None,
                  size: int=8,
                  nodes_size: Optional[int]=None,
                  elements_size: Optional[int]=None,
                  loads_size: Optional[int]=None,
                  #table_size: Optional[int]=None,
                  flfact_size: int=0,
                  is_double: bool=False,
                  is_csv: bool=False,
                  sort_cards: bool=True,
                  interspersed: bool=False, enddata: Optional[bool]=None,
                  write_header: bool=True, close: bool=True) -> None:
        """
        Writes the BDF.

        Parameters
        ----------
        out_filename : varies; default=None
            str        - the name to call the output bdf
            file       - a file object
            StringIO() - a StringIO object
            None       - pops a dialog
        encoding : str; default=None -> system specified encoding
            the unicode encoding
            latin1, and utf8 are generally good options
        size : int; {8, 16}
            the field size
        is_double : bool; default=False
            False : small field
            True : large field
        is_csv : bool; default=False
            False : write in standard format
            True ; write in CSV format (currently very limited)
        sort_cards : bool; default=True
            sort the nodes, elements, ... to make finding things easier
        interspersed : bool; default=True
            Writes a bdf with properties & elements
            interspersed like how Patran writes the bdf.  This takes
            slightly longer than if interspersed=False, but makes it
            much easier to compare to a Patran-formatted bdf and is
            more clear.
        enddata : bool; default=None
            bool - enable/disable writing ENDDATA
            None - depends on input BDF
        write_header : bool; default=True
            flag for writing the pyNastran header
        close : bool; default=True
            should the output file be closed

        .. note:: If you want to drop the executive & case control
                  decks, set model.punch = False

        """
        is_long_ids, size = self.writer.get_long_ids(size)

        out_filename, size = _output_helper(
            out_filename, interspersed, size, is_double, self.log)
        encoding = self.writer.get_encoding(encoding)
        #assert encoding.lower() in ['ascii', 'latin1', 'utf8'], encoding

        has_read_write = hasattr(out_filename, 'read') and hasattr(out_filename, 'write')
        if has_read_write:
            bdf_file = out_filename
        else:
            self.log.debug(f'---starting BDF.write_bdf of {out_filename}---')
            assert isinstance(encoding, str), encoding
            bdf_file = open(out_filename, 'w', encoding=encoding)

        writer = self.writer
        writer.write_header(
            bdf_file, encoding, write_header=write_header)
        #self.apply_wtmass()

        self._write_superelements(bdf_file, encoding, size, is_double, interspersed, sort_cards)
        table_size = None
        writer.write_bulk_data(
            bdf_file, size=size, is_double=is_double,
            interspersed=interspersed,
            enddata=enddata, close=close,
            nodes_size=nodes_size, elements_size=elements_size, loads_size=loads_size,
            table_size=table_size,
            flfact_size=flfact_size,
            sort_cards=sort_cards,
            is_long_ids=is_long_ids,
            is_csv=is_csv)

    def _write_superelements(self, bdf_file: TextFile, encoding: str, size: int,
                             is_double: bool, interspersed: bool, sort_cards: bool) -> None:
        """Writes the BEGIN SUPER sections (and the main BEGIN BULK after them)."""
        if not self.superelement_models:
            return
        bdf_file.write('$' + '*'*80+'\n')
        for superelement_tuple, superelement in self.superelement_models.items():
            if isinstance(superelement_tuple, int):
                superelement_id = superelement_tuple
                bdf_file.write(f'BEGIN SUPER={superelement_id}\n')
            else:
                word, value, label = superelement_tuple
                if label:
                    bdf_file.write(f'BEGIN {word}={value:d} LABEL={label}\n')
                else:
                    bdf_file.write(f'BEGIN {word}={value:d}\n')
            superelement.write_bdf(out_filename=bdf_file, encoding=encoding,
                                   size=size, is_double=is_double,
                                   interspersed=interspersed, enddata=False,
                                   sort_cards=sort_cards,
                                   write_header=False, close=False)
            bdf_file.write('$' + '*'*80+'\n')
        bdf_file.write('BEGIN BULK\n')

    def write_bdfs(self, out_files_map: Optional[dict[PathLike, PathLike]]=None,
                   relative_dirname: Optional[PathLike]='',
                   encoding: Optional[str]=None,
                   size: int=8, is_double: bool=False,
                   enddata: Optional[bool]=None, close: bool=True,
                   is_windows: Optional[bool]=None,
                   out_dirname: Optional[PathLike]=None,
                   suffix: str='',
                   overwrite: bool=False,
                   versioning: Optional[str]=None,
                   sort_cards: bool=True) -> dict[str, str]:
        """
        Writes the BDF back into the files it was read from (main deck + INCLUDEs),
        so an edited node/element/... lands in its original file.

        Pick at most one of:

        * ``versioning`` (the default, ``'bump'``): a new version beside each
          original: ``model.bdf`` -> ``model_v2.bdf``, ``model_v2.bdf`` ->
          ``model_v3.bdf``; an existing version is never overwritten
        * ``overwrite=True``: rewrite the original files in place
        * ``out_dirname``: write the same file tree (relative to the main deck)
          into a new folder; combine with ``suffix`` to also rename the files
        * ``suffix``: write ``<name><suffix><ext>`` next to each original
        * ``out_files_map``: an explicit {original file: new file} dict; files
          that are not in the map are not written (e.g., only one edited INCLUDE)

        Parameters
        ----------
        out_files_map : dict[source_bdf, out_bdf]; default=None
            source_bdf : the name of an original (main or INCLUDE) file
            out_bdf : the name (or open file object) to write it to
        relative_dirname : str; default=''
            INCLUDE statements are written relative to this folder
            ''   : the folder of the new main deck (the original main deck's
                   folder when the main deck is not written or goes to a file
                   object)
            None : the current directory
            path : that folder
        encoding : str; default=None -> the encoding the deck was read with
            the unicode encoding
        size : int; {8, 16}
            the field size
        is_double : bool; default=False
            False : small field
            True : large field
        enddata : bool; default=None
            bool - enable/disable writing ENDDATA (main deck only)
            None - depends on input BDF
        close : bool; default=True
            close the files (only matters for file objects in out_files_map)
        is_windows : bool; default=None
            True/False : Windows has a special format for writing INCLUDE
                files, so the format for a BDF that will run on Linux and
                Windows is different.
            None : Check the platform
        out_dirname : PathLike; default=None
            write the file tree into this folder
        suffix : str; default=''
            appended to each file's stem (e.g., '_new')
        overwrite : bool; default=False
            rewrite the original files
        versioning : str; default=None -> 'bump' (if no other option is used)
            'bump'  : each file gets its own next free version (model_v2.bdf ->
                      model_v3.bdf, or model_v4.bdf if model_v3.bdf exists)
            '_v<N>' : every file gets version N, e.g. '_v4' (model.bdf and
                      model_v2.bdf -> model_v4.bdf); FileExistsError if one exists
        sort_cards : bool; default=True
            sort the cards by id within each file

        Returns
        -------
        out_files_map : dict[str, str]
            {original file: written file} (absolute paths; file objects as-is)

        Examples
        --------
        >>> model = read_bdf('model.bdf')
        >>> model.nodes[10].xyz[2] += 1.0
        >>> model.write_bdfs()                                # model_v2.bdf, ...
        >>> model.write_bdfs(versioning='_v4')                # model_v4.bdf, ...
        >>> model.write_bdfs(overwrite=True)                  # in place
        >>> model.write_bdfs(out_dirname='new_model')         # same tree, new folder
        >>> model.write_bdfs(suffix='_new')                   # model_new.bdf, ...

        Notes
        -----
        * Each card goes to the file it was read from (``card.ifile``); cards
          added in code (``add_grid``, ...) go to the main deck. The cards are
          written by the same writer as ``write_bdf``, so the file order of the
          cards within a file is pyNastran's, not the original order.
        * Every file of the deck is written (an unchanged INCLUDE gets a new
          version too), so the new main deck only references new files.
        * All the files are formatted in memory before any file is opened, so
          ``overwrite=True`` cannot leave a half-written deck behind.
        * INCLUDE statements are written at the top of the bulk data of the
          file that had them, with the paths of the new files.
        * The ``$ INCLUDE processed: ...`` comments that the reader adds are
          dropped.
        * TODO: rejected cards (``reject_cards``/``reject_lines``) and comment
          groups do not record their file; they are written to the main deck.
        * TODO: the ``BEGIN SUPER`` sections are written to the main deck (like
          ``write_bdf``); their own INCLUDE files are not kept.
        """
        log = self.log
        out_files_map = self._get_out_files_map(out_files_map, out_dirname, suffix, overwrite,
                                                versioning)

        is_long_ids, size = self.writer.get_long_ids(size)
        ifile_out_filenames = _map_filenames_to_ifile_filname_dict(
            out_files_map, self.active_filenames)
        if len(ifile_out_filenames) == 0:
            log.warning(f'active_filenames = {self.active_filenames}')
            raise RuntimeError(f'none of the files in out_files_map={out_files_map} were read')

        out_filename0 = ifile_out_filenames[min(ifile_out_filenames)]
        _out_filename, size = _output_helper(out_filename0, False, size, is_double, log)
        encoding = self.get_encoding(encoding)
        if relative_dirname is None:
            relative_dirname = os.curdir
        elif relative_dirname == '':
            main_filename = ifile_out_filenames.get(0, self.active_filenames[0])
            if _is_file_object(main_filename):
                main_filename = self.active_filenames[0]
            relative_dirname = os.path.dirname(os.path.abspath(main_filename))

        # format everything before opening a file (safe for overwrite=True)
        texts: dict[int, str] = {}
        for ifile in sorted(ifile_out_filenames):
            model_ifile = _model_for_ifile(self, ifile)
            bdf_file = StringIO()
            if ifile == 0:
                self.writer.write_header(bdf_file, encoding)
                self._write_superelements(bdf_file, encoding, size, is_double, False,
                                          sort_cards)
            self._write_includes_ifile(bdf_file, ifile, out_files_map, relative_dirname,
                                       is_windows)
            enddata_ifile = enddata if ifile == 0 else False
            model_ifile.writer.write_bulk_data(
                bdf_file, size=size, is_double=is_double, interspersed=False,
                enddata=enddata_ifile, close=False, sort_cards=sort_cards,
                is_long_ids=is_long_ids)
            texts[ifile] = _drop_include_comments(bdf_file.getvalue())

        for ifile, text in texts.items():
            out_filename = ifile_out_filenames[ifile]
            if _is_file_object(out_filename):
                out_filename.write(text)
                if close:
                    out_filename.close()
                continue
            log.debug(f'writing {out_filename}')
            dirname = os.path.dirname(os.path.abspath(out_filename))
            os.makedirs(dirname, exist_ok=True)
            with open(out_filename, 'w', encoding=encoding) as bdf_file:
                bdf_file.write(text)
        return {key: (value if _is_file_object(value) else os.path.abspath(value))
                for key, value in out_files_map.items()}

    def _get_out_files_map(self, out_files_map: Optional[dict[PathLike, PathLike]],
                           out_dirname: Optional[PathLike], suffix: str,
                           overwrite: bool, versioning: Optional[str]) -> dict[str, Any]:
        """
        Builds the {original file: new file} map for ``write_bdfs``.

        Files are keyed by absolute path. With no option, each file gets its next
        free version (``versioned_files_map``). With ``out_dirname`` the INCLUDE tree is
        kept relative to the main deck; an INCLUDE outside the main deck's folder
        goes to ``out_dirname`` itself (an error if two files collide).
        """
        nmodes = ((out_files_map is not None) + overwrite + (versioning is not None) +
                  (out_dirname is not None or bool(suffix)))
        if nmodes > 1:
            raise ValueError('write_bdfs: use at most one of out_files_map, overwrite=True, '
                             f'versioning, or out_dirname/suffix; out_files_map={out_files_map} '
                             f'overwrite={overwrite} versioning={versioning!r} '
                             f'out_dirname={out_dirname!r} suffix={suffix!r}')
        if not self.active_filenames:
            raise RuntimeError('write_bdfs needs a model read from a file (active_filenames is empty)')
        if out_files_map is not None:
            assert isinstance(out_files_map, dict), out_files_map
            for key, value in out_files_map.items():
                assert isinstance(key, PathLike), type(key)
                assert isinstance(value, PathLike) or _is_file_object(value), type(value)
            return {os.path.abspath(key): value for key, value in out_files_map.items()}

        filenames = [os.path.abspath(fname) for fname in self.active_filenames]
        if overwrite:
            return {fname: fname for fname in filenames}
        if nmodes == 0 or versioning is not None:
            return versioned_files_map(filenames, 'bump' if versioning is None else versioning)

        main_dirname = os.path.dirname(filenames[0])
        new_files_map = {}
        for fname in filenames:
            if out_dirname is None:
                new_dirname = os.path.dirname(fname)
                basename = os.path.basename(fname)
            else:
                rel_filename = os.path.relpath(fname, main_dirname)
                if rel_filename.startswith(os.pardir):
                    rel_filename = os.path.basename(fname)
                new_dirname = os.path.join(os.path.abspath(out_dirname), os.path.dirname(rel_filename))
                basename = os.path.basename(rel_filename)
            stem, ext = os.path.splitext(basename)
            new_filename = os.path.join(new_dirname, f'{stem}{suffix}{ext}')
            if new_filename in new_files_map.values():
                raise ValueError(f'write_bdfs: two files map to {new_filename!r}; '
                                 'use out_files_map')
            new_files_map[fname] = new_filename
        return new_files_map

    def _write_includes_ifile(self, bdf_file: TextFile, ifile: int,
                              out_files_map: dict[str, Any], relative_dirname: str,
                              is_windows: Optional[bool]) -> None:
        """Writes the INCLUDE statements of one file, pointing at the new files."""
        for include_filename in self.include_filenames.get(ifile, []):
            assert len(include_filename) > 0, include_filename
            mapped_filename = out_files_map.get(os.path.abspath(include_filename), include_filename)
            if _is_file_object(mapped_filename):
                mapped_filename = include_filename
            rel_include_filename = os.path.relpath(mapped_filename, relative_dirname)
            bdf_file.write(write_include(rel_include_filename, is_windows=is_windows))


#: model attributes holding things that are not cards from one file; only the
#: main deck gets them (see the write_bdfs TODO notes)
MAIN_DECK_ONLY_ATTRS = ('reject_cards', 'reject_lines', 'model_groups')


def _card_ifile(card: Any) -> int:
    """the file a card was read from; cards made in code (no ifile) -> main deck"""
    ifile = getattr(card, 'ifile', None)
    return 0 if ifile is None or ifile < 0 else ifile


def _is_card(obj: Any) -> bool:
    """card objects have a type and a write_card method"""
    return hasattr(obj, 'write_card') and hasattr(obj, 'type') and not isinstance(obj, type)


_DROP = object()


def _filter_cards(value: Any, ifile: int) -> tuple[Any, bool]:
    """
    Keeps the cards of one file in a (nested) dict/list of cards.

    Returns
    -------
    value : the filtered value (``_DROP`` for a card of another file)
    has_cards : bool; False -> not a card container (kept as-is)
    """
    if _is_card(value):
        return (value if _card_ifile(value) == ifile else _DROP), True
    if isinstance(value, dict):
        out = {}
        has_cards = False
        for key, valuei in value.items():
            valuei2, has_cardsi = _filter_cards(valuei, ifile)
            has_cards = has_cards or has_cardsi
            if valuei2 is _DROP or (has_cardsi and isinstance(valuei2, (dict, list))
                                    and len(valuei2) == 0):
                continue
            out[key] = valuei2
        return (out if has_cards else value), has_cards
    if isinstance(value, list):
        out = []
        has_cards = False
        for valuei in value:
            valuei2, has_cardsi = _filter_cards(valuei, ifile)
            has_cards = has_cards or has_cardsi
            if valuei2 is not _DROP:
                out.append(valuei2)
        return (out if has_cards else value), has_cards
    return value, False


def _model_for_ifile(model: BDF, ifile: int) -> BDF:
    """
    A shallow copy of the model that only holds the cards of one file.

    Notes
    -----
    Every attribute that is a card, or a dict/list (of dicts/lists) of cards, is
    filtered by ``card.ifile``; a single card of another file becomes None. The
    cards themselves are shared, not copied.
    """
    model_ifile = model.__class__.__new__(model.__class__)
    for key, value in model.__dict__.items():
        if key in ('writer', 'superelement_models'):
            continue
        if key in MAIN_DECK_ONLY_ATTRS:
            value2 = value if ifile == 0 else type(value)()
        else:
            value2, has_cards = _filter_cards(value, ifile)
            if value2 is _DROP:
                value2 = None
        model_ifile.__dict__[key] = value2
    model_ifile.superelement_models = {}
    model_ifile.writer = Writer(model_ifile)
    return model_ifile


def split_version(filename: PathLike) -> tuple[str, str, int, str]:
    """
    Splits ``<dirname>/<base>_v<N><ext>`` into (dirname, base, N, ext).

    An unversioned file is version 1. Only a trailing ``_v<integer>`` counts
    (``model_v2a.bdf`` is base ``model_v2a``, version 1).
    """
    filename = os.path.abspath(filename)
    dirname, basename = os.path.split(filename)
    stem, ext = os.path.splitext(basename)
    match = re.fullmatch(r'(.*)_v(\d+)', stem)
    if match:
        return dirname, match.group(1), int(match.group(2)), ext
    return dirname, stem, 1, ext


def version_filename(filename: PathLike, version: int) -> str:
    """``model.bdf`` / ``model_v2.bdf`` with version=4 -> ``model_v4.bdf``"""
    dirname, base, unused_version, ext = split_version(filename)
    return os.path.join(dirname, f'{base}_v{version:d}{ext}')


def next_version_filename(filename: PathLike) -> str:
    """
    The next free version of a file in its own folder.

    ``model.bdf`` -> ``model_v2.bdf``; ``model_v2.bdf`` -> ``model_v3.bdf``; if
    that exists, ``model_v4.bdf``, ... (an existing file is never returned).
    """
    version = split_version(filename)[2] + 1
    while os.path.exists(version_filename(filename, version)):
        version += 1
    return version_filename(filename, version)


def versioned_files_map(filenames: list[PathLike], versioning: str='bump') -> dict[str, str]:
    """
    {file: versioned file} for a deck's files (see ``BDF.write_bdfs``).

    Parameters
    ----------
    filenames : list[PathLike]
        the main deck and its INCLUDE files
    versioning : str; default='bump'
        'bump'  : each file gets its own next free version
                  (model.bdf -> model_v2.bdf; model_v2.bdf -> model_v3.bdf, or
                  model_v4.bdf if model_v3.bdf already exists)
        '_v<N>' : every file gets version N (e.g., '_v4'); the files must not
                  exist yet

    Raises
    ------
    FileExistsError
        a '_v<N>' file that already exists
    ValueError
        an unknown versioning
    """
    filenames = [os.path.abspath(fname) for fname in filenames]
    if versioning == 'bump':
        return {fname: next_version_filename(fname) for fname in filenames}
    match = re.fullmatch(r'_v(\d+)', versioning) if isinstance(versioning, str) else None
    if match is None or int(match.group(1)) < 2:
        raise ValueError(f"versioning={versioning!r}; expected 'bump' or '_v<N>' (N >= 2)")
    version = int(match.group(1))
    files_map = {fname: version_filename(fname, version) for fname in filenames}
    existing = [fname for fname in files_map.values() if os.path.exists(fname)]
    if existing:
        raise FileExistsError(f'versioning={versioning!r}: files already exist: {existing}')
    return files_map


def _drop_include_comments(text: str) -> str:
    """removes the ``$ INCLUDE processed: <file>`` comments the reader adds"""
    lines = text.splitlines(keepends=True)
    return ''.join(line for line in lines if not line.startswith('$ INCLUDE processed:'))


def _is_file_object(obj: Any) -> bool:
    """an open file / StringIO rather than a filename"""
    return hasattr(obj, 'write') and not isinstance(obj, (str, PurePath))


def write_bdf_dict_ids(bdf_file, cards, ids, size, is_double, is_long_ids):
    """writes a dictionary by ifile"""
    assert isinstance(cards, dict), cards
    assert isinstance(cards, (list, tuple, np.ndarray)), ids
    if bdf_file is None:
        return
    if is_long_ids:
        for idi in ids:
            bdf_file.write(cards[idi].write_card_16(is_double))
    else:
        for idi in ids:
            bdf_file.write(cards[idi].write_card(size, is_double))


def _map_filenames_to_ifile_filname_dict(out_filenames: dict[str, Any],
                                         active_filenames: list[str]) -> dict[int, Any]:
    """
    Converts an {old_filename: new_filename} dict to an {ifile: new_filename}
    dict; old files that were not read are skipped.
    """
    active_filenames_abspath = [os.path.abspath(path) for path in active_filenames]
    ifile_out_filenames = {}
    for filename, new_filename in out_filenames.items():
        assert isinstance(filename, PathLike), f'filename={filename!r}'
        assert isinstance(new_filename, PathLike) or _is_file_object(new_filename), (
            f'new_filename={new_filename!r}')
        abs_filename = os.path.abspath(filename)
        if abs_filename not in active_filenames_abspath:
            continue
        ifile = active_filenames_abspath.index(abs_filename)
        ifile_out_filenames[ifile] = new_filename
    return ifile_out_filenames


def _output_helper(out_filename: Optional[str], interspersed: bool,
                   size: int, is_double: bool, log: SimpleLogger) -> tuple[str, int]:
    """Performs type checking on the write_bdf inputs"""
    if out_filename is None:
        from pyNastran.utils.gui_io import save_file_dialog
        wildcard_wx = "Nastran BDF (*.bdf; *.dat; *.nas; *.pch)|" \
            "*.bdf;*.dat;*.nas;*.pch|" \
            "All files (*.*)|*.*"
        wildcard_qt = "Nastran BDF (*.bdf *.dat *.nas *.pch);;All files (*)"
        title = 'Save BDF/DAT/PCH'
        out_filename = save_file_dialog(title, wildcard_wx, wildcard_qt)
        assert out_filename is not None, out_filename

    has_read_write = hasattr(out_filename, 'read') and hasattr(out_filename, 'write')
    if has_read_write or isinstance(out_filename, IOBase):
        return out_filename, size
    if not isinstance(out_filename, (str, PurePath)):
        msg = f'out_filename={out_filename!r} must be a string; type={type(out_filename)}'
        raise TypeError(msg)

    assert size in {8, 16}, f'size={size!r}'
    assert is_double in {True, False}, f'is_double={is_double!r}'
    if size == 8:
        if is_double is True:
            log.warning('is_double=True...changing size from 8 to 16...')
            size = 16
    else:
        assert is_double in {True, False}, f'is_double={is_double!r}'

    assert isinstance(interspersed, bool)
    #fname = print_filename(out_filename)
    #self.log.debug("***writing %s" % fname)
    return out_filename, size
