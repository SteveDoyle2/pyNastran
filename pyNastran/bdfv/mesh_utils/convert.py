import inspect
from pyNastran.bdfv.bdf import BDF


def convert(model: BDF, units_to: list[str], units: list[str]) -> None:
    xyz_scale = 2.0
    mass_scale = 3.0
    time_scale = 1.0
    gravity_scale = 1.0
    temperature_scale = 1.0

    area_scale = xyz_scale ** 2
    volume_scale = xyz_scale ** 3
    force_scale = mass_scale * gravity_scale * xyz_scale / time_scale ** 2
    moment_scale = force_scale * xyz_scale
    velocity_scale = xyz_scale / time_scale
    angular_velocity_scale = 1 / time_scale  # rad/s
    accel_scale = xyz_scale / time_scale ** 2
    area_inertia_scale = xyz_scale ** 4
    mass_inertia_scale = mass_scale * xyz_scale ** 2
    alpha_scale = temperature_scale / time_scale

    density_scale = force_scale / volume_scale
    pressure_scale = force_scale / area_scale
    stress_scale = force_scale / area_scale

    stiffness_scale = stress_scale  # E, G
    linear_stiffness_scale = force_scale / xyz_scale  #F/x = kt
    rotational_stiffness_scale = moment_scale  #M/theta = kr

    linear_damping_scale = force_scale / velocity_scale  #F/v = b
    rotational_damping_scale = moment_scale / angular_velocity_scale  #M/v = b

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
        # sets
        'SET1', 'ASET', 'BSET', 'CSET', 'OMIT', 'QSET', 'USET', 'SUPORT',
        'SEBSET', 'SECSET', 'SEQSET', 'RELEASE',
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
        #  contact
        'BSURF', 'BSURFS', 'BCPROP', 'BCPROPS', 'BGADD', 'BCTADD',
        'BLSEG',
        # superelements
        'SESET',
    }
    NOT_IMPLEMENTED_CARDS = {
        'BCBODY',
    }
    #HARD_CARDS = {
        #'PELAS',
    #}
    SUPPORTED_CARDS = {
        'GRID',  'POINT', 'CONM1', 'CONM2',
        'CBUSH', 'CBUSH1D', 'CGAP', 'PBUSH', 'PGAP',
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
    cards = [card for card in model._cards_to_setup
             if card.n and card.type not in CARDS_TO_SKIP]
    skipped_cards = []
    for card in cards:
        if card.type in SUPPORTED_CARDS:
            card.convert
            sig = inspect.signature(card.convert)
            for key in sig._parameters:
                assert key == 'kwargs' or key in scales_dict, f'card={card.type!r} key={key!r}'
            #print(card.type)
            card.convert(**scales_dict)
        elif hasattr(card, 'convert'):  # pragma: no cover
            raise RuntimeError(f'add {card.type} to the SUPPORTED_CARDS list')
            card.convert(**scales_dict)
        else:
            #raise NotImplementedError(card.type)
            skipped_cards.append(card.type)
    if skipped_cards:
        model.log.warning(f'cant convert {skipped_cards}')
