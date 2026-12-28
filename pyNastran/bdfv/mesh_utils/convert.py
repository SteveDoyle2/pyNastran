from __future__ import annotations
import inspect
from typing import Optional, TYPE_CHECKING

from pyNastran.bdf.mesh_utils.convert import (
    get_scale_factors,
    _setup_scale_by_terms,
)
from pyNastran.bdfv.bdf import BDF, read_bdf

if TYPE_CHECKING:  # pragma: no cover
    from cpylog import SimpleLogger


CARDS_TO_SKIP = {
    'SPOINT', 'EPOINT',
    'SNORM',  # unit normal; no dimensional data
    # elements/properties
    'CTUBE', 'CROD', 'CSHEAR',
    'CELAS1', 'CELAS3', 'PELAST',
    'CDAMP1', 'CDAMP3', 'CVISC', 'PDAMPT', 'PDAMP5', 'CBUSH1D',
    'CMASS1', 'CMASS3', 'CFAST',
    'CQUAD', 'CTETRA', 'CPYRAM', 'CPENTA', 'CHEXA', 'PSOLID', 'PLSOLID',
    'CPENTCZ', 'CHEXCZ', 'CIFPENT', 'CIFHEX',
    # sets (IDs only; no dimensional data)
    'SET1', 'SET3', 'ASET', 'ASET1', 'BSET', 'BSET1', 'CSET', 'CSET1',
    'OMIT', 'OMIT1', 'QSET', 'QSET1', 'USET', 'USET1', 'SUPORT', 'SUPORT1',
    'SEBSET', 'SEBSET1', 'SECSET', 'SECSET1', 'SEQSET', 'SEQSET1',
    'SEEXCLD', 'RELEASE',
    # aero (no dimensional data)
    'AECOMP', 'AECOMPL', 'AELIST', 'AELINK', 'AEFACT', 'AESTAT', 'AEPARM',
    'AESURF', 'AESURFS', 'AEFORCE', 'UXVEC',
    'PAERO1', 'PAERO2', 'PAERO3', 'PAERO4', 'PAERO5',
    'SPLINE1', 'SPLINE2', 'SPLINE3', 'SPLINE4', 'SPLINE5',
    'FLFACT', 'FLUTTER', 'CSSCHD', 'DIVERG', 'CAERO7',
    # acoustic (no dimensional data)
    'AMLREG', 'MICPNT',
    # plotting
    'PLOTEL', 'PLOTEL3', 'PLOTEL4', 'PLOTEL6', 'PLOTEL8',
    'PLOTTET', 'PLOTPEN', 'PLOTPYR', 'PLOTHEX',
    # constraints
    'SPCADD', 'MPCADD', 'DCONADD', 'NSMADD',
    'SPC1', 'SPCOFF',
    # loads
    'LOAD', 'DLOAD',
    # contact
    'BSURF', 'BSURFS', 'BCPROP', 'BCPROPS', 'BGADD', 'BCTADD',
    'BLSEG',
    # superelements
    'SESET',
}

NOT_IMPLEMENTED_CARDS = {
    'BCBODY',
}

SUPPORTED_CARDS = {
    'GRID', 'POINT', 'CONM1', 'CONM2',
    'CBUSH', 'CGAP', 'PBUSH', 'PGAP',
    'CELAS2', 'CELAS4', 'PELAS',
    'CDAMP2', 'CDAMP4', 'PDAMP', 'PVISC',
    'CMASS2', 'CMASS4',
    'PFAST', 'PSHEAR',
    'PROD', 'PTUBE', 'CONROD',
    'CBAR', 'PBAR', 'PBARL', 'CBARAO',
    'CBEAM', 'PBEAM', 'PBEAML',
    'CBEAM3', 'PBEAM3',
    'CBEND', 'PBEND',
    'CTRIA3', 'CQUAD4', 'CTRIAR', 'CQUADR', 'CTRIA6', 'CQUAD8',
    'PSHELL', 'PCOMP', 'PCOMPG', 'PLPLANE',
    'PCOMPS', 'PCOMPLS',
    'RBE1', 'RBE2', 'RBE3', 'RBAR', 'RBAR1', 'RROD', 'RSPLINE',
    'MAT1', 'MAT2', 'MAT8', 'MAT9', 'MAT10', 'MAT10C',
    'MATT1',
    # loads
    'PLOAD', 'PLOAD1', 'PLOAD2', 'PLOAD4',
    'COORD', 'SPC', 'DEFORM', 'GRAV', 'ACCEL', 'ACCEL1',
    'FORCE', 'FORCE1', 'FORCE2',
    'MOMENT', 'MOMENT1', 'MOMENT2',
    'TEMP', 'TEMPD', 'TEMPAX',
    # aero
    'CAERO1', 'CAERO2', 'CAERO3', 'CAERO4', 'CAERO5',
    'TRIM', 'TRIM2', 'GUST', 'MONPNT1',
    # acoustic
    'ACMODL',
    # optimization
    'DVGRID',
    # contact
    'BGSET', 'BCTSET', 'BCONP', 'BEDGE',
}


def convert(model: BDF, units_to: list[str],
            units: Optional[list[str]]=None) -> None:
    """
    Converts a vectorized BDF model from one set of units to another.

    Parameters
    ----------
    model : BDF
        the vectorized BDF model (must be set up)
    units_to : list[str]
        [length, mass, time]
        length = {in, ft, m, cm, mm}
        mass = {g, kg, Mg, lbm, slug, slinch}
        time = {s}
    units : list[str]; default=None
        overwrites model.units

    """
    if units is None:
        units = model.units
    xyz_scale, mass_scale, time_scale, force_scale, gravity_scale = get_scale_factors(
        units, units_to, model.log)
    scale_model(model, xyz_scale, mass_scale, time_scale, force_scale, gravity_scale)


def scale_by_terms(bdf_filename: BDF | str,
                   terms: list[str],
                   scales: list[float],
                   bdf_filename_out: Optional[str]=None,
                   encoding: Optional[str]=None,
                   log: Optional[SimpleLogger]=None,
                   debug: bool=True) -> BDF:
    """
    Scales a vectorized BDF based on factors for 3 of the independent terms.

    Parameters
    ----------
    bdf_filename : str / BDF
        a BDF filename or BDF model
    terms : list[str]; length=3
        the names {M, L, T, F, P, V, A, rho}
    scales : list[float]; length=3
        the scaling factors
    bdf_filename_out : str; default=None
        a BDF filename to write

    Returns
    -------
    model : BDF
        the scaled BDF

    """
    assert len(terms) == 3, f'terms={terms} scales={scales}'
    assert len(scales) == 3, f'terms={terms} scales={scales}'
    quiet = not debug
    mass_scale, xyz_scale, time_scale = _setup_scale_by_terms(scales, terms, quiet=quiet)

    force_scale = mass_scale * xyz_scale / time_scale ** 2
    gravity_scale = 1.0

    if isinstance(bdf_filename, BDF):
        model = bdf_filename
    else:
        model = read_bdf(bdf_filename, validate=True, xref=True,
                         punch=False, encoding=encoding, log=log, debug=debug)
    scale_model(model, xyz_scale, mass_scale, time_scale, force_scale, gravity_scale)

    if bdf_filename_out is not None:
        model.write_bdf(bdf_filename_out, size=16)
    return model


def _set_wtmass(model: BDF, gravity_scale: float) -> None:
    """Updates or adds PARAM,WTMASS for the gravity scale factor."""
    if 'WTMASS' in model.params:
        param = model.params['WTMASS']
        value0 = param.values[0]
        weight_mass = value0 / gravity_scale
        param.values = [weight_mass]
    else:
        weight_mass = 1.0 / gravity_scale
        model.add_param('WTMASS', [weight_mass])
    model.log.debug(f'wtmass = {weight_mass}')


def scale_model(model: BDF,
                xyz_scale: float,
                mass_scale: float,
                time_scale: float,
                force_scale: float,
                gravity_scale: float,
                temperature_scale: float=1.0) -> None:
    """Scales all supported cards in a vectorized BDF model."""
    model.log.debug(f'L, xyz_scale = {xyz_scale:g}')
    model.log.debug(f'M, mass_scale = {mass_scale:g}')
    model.log.debug(f'T, time_scale = {time_scale:g}')
    model.log.debug(f'F, force_scale = {force_scale:g}')
    model.log.debug(f'G, gravity_scale = {gravity_scale:g}')

    _set_wtmass(model, gravity_scale)

    area_scale = xyz_scale ** 2
    volume_scale = xyz_scale ** 3
    moment_scale = force_scale * xyz_scale
    velocity_scale = xyz_scale / time_scale
    angular_velocity_scale = 1.0 / time_scale  # rad/s
    accel_scale = xyz_scale / time_scale ** 2
    area_inertia_scale = xyz_scale ** 4
    mass_inertia_scale = mass_scale * xyz_scale ** 2
    alpha_scale = 1.0 / temperature_scale

    density_scale = mass_scale / volume_scale
    pressure_scale = force_scale / area_scale
    stress_scale = force_scale / area_scale

    stiffness_scale = stress_scale  # E, G
    linear_stiffness_scale = force_scale / xyz_scale  # F/x = kt
    rotational_stiffness_scale = moment_scale  # M/theta = kr

    linear_damping_scale = force_scale / velocity_scale  # F/v = b
    rotational_damping_scale = moment_scale / angular_velocity_scale  # M/omega = b

    scales_dict = {
        'xyz_scale': xyz_scale,
        'area_scale': area_scale,
        'volume_scale': volume_scale,

        'time_scale': time_scale,
        'gravity_scale': gravity_scale,
        'mass_scale': mass_scale,
        'temperature_scale': temperature_scale,
        'alpha_scale': alpha_scale,

        'velocity_scale': velocity_scale,
        'accel_scale': accel_scale,
        'force_scale': force_scale,
        'moment_scale': moment_scale,
        'pressure_scale': pressure_scale,

        'density_scale': density_scale,
        'mass_inertia_scale': mass_inertia_scale,
        'area_inertia_scale': area_inertia_scale,
        'nsm_per_length_scale': mass_scale / xyz_scale,
        'nsm_per_area_scale': mass_scale / area_scale,

        'stress_scale': stress_scale,
        'stiffness_scale': stiffness_scale,
        'linear_stiffness_scale': linear_stiffness_scale,
        'rotational_stiffness_scale': rotational_stiffness_scale,
        'linear_damping_scale': linear_damping_scale,
        'rotational_damping_scale': rotational_damping_scale,
    }

    cards = [card for card in model._cards_to_setup
             if card.n and card.type not in CARDS_TO_SKIP]
    skipped_cards = []
    for card in cards:
        if card.type in SUPPORTED_CARDS:
            sig = inspect.signature(card.convert)
            for key in sig.parameters:
                assert key == 'kwargs' or key in scales_dict, f'card={card.type!r} key={key!r}'
            card.convert(**scales_dict)
        elif hasattr(card, 'convert'):  # pragma: no cover
            card.convert(**scales_dict)
        else:
            skipped_cards.append(card.type)
    if skipped_cards:
        model.log.warning(f'cant convert {skipped_cards}')
