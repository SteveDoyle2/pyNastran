#from pyNastran.bdf.cards.test.utils import save_load_deck
#from __future__ import annotations
import io
from typing import TYPE_CHECKING
import numpy as np
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.mesh_utils.convert import convert
from pyNastran.bdfv.mesh_utils.remove_unused import remove_unused
from pyNastran.bdf.mesh_utils.bdf_equivalence import IS_SCIPY
from pyNastran.bdfv.mesh_utils.bdf_equivalence import bdf_equivalence_nodes

#from pyNastran.bdfv.mesh_utils.convert import convert
#if TYPE_CHECKING:  # pragma: no cover

def save_load_deck(model: BDF,
                   xref: str='standard',
                   punch: bool=True,
                   run_remove_unused: bool=True,
                   run_convert: bool=True,
                   run_renumber: bool=True,
                   run_mirror: bool=True,
                   run_save_load: bool=True,
                   run_quality: bool=True,
                   write_saves: bool=True,
                   run_save_load_hdf5: bool=True,
                   run_mass_properties: bool=True,
                   run_loads: bool=True,
                   run_test_bdf: bool=True,
                   run_op2_writer: bool=True,
                   run_op2_reader: bool=True,
                   remove_disabled_cards: bool=True,
                   run_read_write: bool=True,
                   run_geom_check: bool=True,
                   run_equivalence: bool=True,
                   nastran_format: str='nx',
                   op2_log_level: str='warning') -> BDF:
    """writes, re-reads, saves an obj, loads an obj, and returns the deck"""
    model.setup(run_geom_check=run_geom_check)
    if run_quality:
        model.quality()

    if run_mass_properties:
        wtmass = model.wtmass
        eids_mass, mass1 = model.mass()
        eids_inertia, massi1, cgi1, inertiai1 = model.inertia()
        mass2 = model.mass_sum(element_id=None, nansum=True)
        massi2, cgi2, inertiai2 = model.inertia_sum(element_id=None, nansum=True)
        mass1_scaled = mass1 * wtmass
        mass2_scaled = mass2 * wtmass
        dmass1 = mass1_scaled - massi1
        dmass2 = mass2_scaled - massi2
        close1 = np.isclose(mass1_scaled, massi1) | ~np.isfinite(mass1_scaled)
        close2 = np.isclose(mass2_scaled, massi2) | ~np.isfinite(mass2_scaled)
        assert np.all(close1), f'mass1={mass1_scaled} massi1={massi1} dmass={dmass1}'
        assert np.all(close2), f'mass2={mass2_scaled} massi2={massi2} dmass={dmass2}'
        #print(mass1)
        #print(mass2)
        nansum1 = np.nansum(mass1)
        nansum2 = np.nansum(mass2)
        assert np.allclose(nansum1, nansum2), f'mass1={nansum1} mass2={nansum2}'
        if np.any(np.isnan(mass1)):
            model.log.warning('NAN masses')
        model.get_mass_breakdown_by_property_id_by_material_id()

    if run_loads and 0:
        model.sum_forces_moments()

    if run_convert:
        units_to = ['m', 'kg', 's']
        units = ['ft', 'lbm', 's']
        convert(model, units_to, units)

    if run_remove_unused:
        remove_unused(model, inplace=True)

    if run_read_write:
        stringio8 = io.StringIO()
        model.write_bdf(stringio8, close=False)
        stringio8.seek(0)

        stringio16 = io.StringIO()
        model.write_bdf(stringio16, size=16, close=False)
        stringio16.seek(0)

        stringio_double = io.StringIO()
        model.write_bdf(stringio_double, size=16, is_double=True, close=False)
        stringio_double.seek(0)

        model2 = BDF(debug=False, mode=nastran_format, log=model.log)
        model2.read_bdf(stringio8, punch=model.punch)

        model3 = BDF(debug=False, mode=nastran_format, log=model.log)
        model3.read_bdf(stringio16, punch=model.punch)

        model4 = BDF(debug=False, mode=nastran_format, log=model.log)
        model4.read_bdf(stringio_double, punch=model.punch)

    # equivalencing uses scipy's KDTree; skip it when scipy isn't installed
    if run_read_write and run_equivalence and IS_SCIPY and len(model.grid):
        model2 = BDF(debug=False, mode=model._nastran_format, log=model.log)
        model2.read_bdf(stringio8, punch=model.punch)
        bdf_filename_out = None

        tol = 0.0
        model_eq = bdf_equivalence_nodes(
            model2, bdf_filename_out, tol,
            renumber_nodes=False, neq_max=4, xref=True, node_set=None, size=8, is_double=False,
            remove_collapsed_elements=False, avoid_collapsed_elements=False,
            crash_on_collapse=False, log=None, debug=True, method='new')
    return model
