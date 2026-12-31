from __future__ import annotations
from typing import Optional

from pyNastran.utils import PathLike
from .op2_geom import OP2, OP2Geom
from pyNastran.op2.writer.h5_writer import get_h5_elemental_nodal, write_h5_results


class Results(OP2):
    pass


class ResultsGeom(Results, OP2Geom):
    def write_h5(self, h5_filename: PathLike,
                 include_geometry: bool=True,
                 op2_flags: Optional[dict[str, dict[str, bool]]]=None) -> None:
        from tables import File
        elemental_dicts, nodal_dicts, key_to_id_map = get_h5_elemental_nodal(self)

        with File(h5_filename, 'w') as h5file:
            nastran_group = h5file.create_group('/', 'NASTRAN')
            if include_geometry:
                self.model.writer.write_h5(h5file, nastran_group)
            write_h5_results(self, h5file, nastran_group, key_to_id_map,
                             elemental_dicts, nodal_dicts)
