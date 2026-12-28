from __future__ import annotations
from typing import Optional, Any, TYPE_CHECKING
from itertools import count

import numpy as np
#from numpy.lib import recfunctions as rfn  # random numpy package to merge arrays...
from tables import Group, Node

from pyNastran.femutils.utils import real_imag_to_complex
from pyNastran.op2.op2_interface.op2_classes import (
    RealRodForceArray, RealRodStressArray, RealRodStrainArray,
    ComplexRodForceArray, ComplexRodStressArray, ComplexRodStrainArray,

    RealCBarForceArray, RealBarStressArray, RealBarStrainArray,
    ComplexCBarForceArray, ComplexBarStressArray, ComplexBarStrainArray,
    RealCBeamForceArray, RealBeamStressArray, RealBeamStrainArray,
    ComplexCBeamForceArray, ComplexBeamStressArray, ComplexBeamStrainArray,

    RealSpringForceArray, RealSpringStressArray, RealSpringStrainArray,
    ComplexSpringForceArray, ComplexSpringStressArray, ComplexSpringStrainArray,
    RealDamperForceArray, ComplexDamperForceArray,

    RealViscForceArray, ComplexViscForceArray,

    RealCShearForceArray, RealShearStressArray, RealShearStrainArray,
    ComplexShearStressArray, ComplexShearStrainArray, ComplexCShearForceArray,

    RealPlateStressArray, RealPlateStrainArray, RealPlateForceArray, RealPlateBilinearForceArray,
    ComplexPlateStressArray, ComplexPlateStrainArray, ComplexPlateForceArray, ComplexPlate2ForceArray,
    #ComplexPlateVMStressArray, ComplexPlateVMStrainArray,

    RealCompositePlateStressArray, RealCompositePlateStrainArray,

    RealSolidStressArray, RealSolidStrainArray,
    ComplexSolidStressArray, ComplexSolidStrainArray,

    RealChbdyHeatFluxArray, RealHeatFlux_2D_3DArray,
)
from pyNastran.op2.tables.oes_stressStrain.complex.oes_composite_plates import (
    ComplexLayeredCompositeStressArray, ComplexLayeredCompositeStrainArray,
)
from pyNastran.op2.tables.oef_forces.oef_force_objects import (
    oef_real_data_code, oef_complex_data_code, ELEMENT_NAME_TO_ELEMENT_TYPE,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_objects import (
    oes_real_data_code, oes_complex_data_code,
    set_static_case, set_modal_case, set_transient_case, set_post_buckling_case,
    set_freq_case, set_complex_modes_case,
    set_element_case, set_element_node_xxb_case,
)
from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import set_element_node_fiber_case
from pyNastran.bdfv.bdf_interface.h5_pytables.utils import get_group_name, get_attributes
#from pyNastran2.op2.op2_interface.h5_pytables.utils import get_analysis_code_times
from .utils import break_domain_by_case, get_analysis_code_times, get_subcase_key # get_name
if TYPE_CHECKING:  # pragma: no cover
    import pandas as pd
    from tables import Table
    from pyNastran.op2v.op2_geom import OP2
    GroupData = tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]

def read_elemental_force(model: OP2, domains: np.ndarray,
                         elemental: Node, elemental_index: Node):
    return read_elemental_stress_strain(model, domains,
                                        elemental, elemental_index, 'force')

def read_elemental_stress(model: OP2, domains: np.ndarray,
                          elemental: Node, elemental_index: Node):
    return read_elemental_stress_strain(model, domains,
                                        elemental, elemental_index, 'stress')

def read_elemental_strain(model: OP2, domains: np.ndarray,
                          elemental: Node, elemental_index: Node):
    return read_elemental_stress_strain(model, domains,
                                        elemental, elemental_index, 'strain')


def read_elemental_stress_strain(model: OP2, domains: np.ndarray,
                                 elemental: Node, elemental_index: Node,
                                 stress_strain: str):
    """
    Paramters
    ---------
    stress_strain : str
       'stress', 'strain', 'force'
    """
    iresult = 0
    results = {}
    #geom_model = None
    ids = None

    log = model.log
    for h5_node_ in elemental._f_iter_nodes():
        cresult_name = ''
        if isinstance(h5_node_, Group):
            print(h5_node_)
            name = get_group_name(h5_node_)
            if name == 'TEMP_JUNK':
                temp
            else:
                raise NotImplementedError(name)

        elif isinstance(h5_node_, Node):
            #model.log.warning(f'node = {h5_node_}')
            attrs = get_attributes(h5_node_)
            #model.log.warning(f'  attrs = {attrs}')
            assert len(attrs) >= 1, attrs
            version = 0
            if 'version' in attrs:
                version = attrs['version'][0]

            #data = h5_node_.read()
            name = h5_node_.name
            group = elemental[name].read()
            index = elemental_index[name].read()
            #model.log.warning(f'  group:\n{group.dtype.names}\n{group}')
            #print(h5_node_)
            if name == 'BAR':
                cresult_name = f'{stress_strain}.cbar_{stress_strain}'
                iresult = _bar_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'BARS':
                model.log.warning(f'skipping BARS {stress_strain}')
            elif name == 'BEAM':
                #log.warning(f'skipping {name} {stress_strain}')
                cresult_name = f'{stress_strain}.cbeam_{stress_strain}'
                iresult = _beam_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'ROD':
                cresult_name = f'{stress_strain}.crod_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'TUBE':
                cresult_name = f'{stress_strain}.ctube_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name == 'CONROD':
                cresult_name = f'{stress_strain}.conrod_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name in {'DAMP1', 'DAMP2', 'DAMP3', 'DAMP4'}:
                n = name[4]
                cresult_name = f'{stress_strain}.cdamp{n}_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name in {'ELAS1', 'ELAS2', 'ELAS3', 'ELAS4'}:
                n = name[4]
                cresult_name = f'{stress_strain}.celas{n}_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name == 'VISC':
                cresult_name = f'{stress_strain}.cvisc_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name == 'SHEAR':
                cresult_name = f'{stress_strain}.cshear_{stress_strain}'
                iresult = _real_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name in {'QUAD4', 'QUAD8', 'QUADR', 'TRIA3', 'TRIA6', 'TRIAR', 'QUAD4_CN', 'QUAD_CN'}:
                if name in {'QUAD4', 'QUAD4_CN', 'QUAD_CN'}:
                    cresult_name = f'{stress_strain}.cquad4_{stress_strain}'
                elif name == 'QUAD8':
                    cresult_name = f'{stress_strain}.cquad8_{stress_strain}'
                elif name == 'QUADR':
                    cresult_name = f'{stress_strain}.cquadr_{stress_strain}'
                elif name == 'TRIA3':
                    cresult_name = f'{stress_strain}.ctria3_{stress_strain}'
                elif name == 'TRIA6':
                    cresult_name = f'{stress_strain}.ctria6_{stress_strain}'
                elif name == 'TRIAR':
                    cresult_name = f'{stress_strain}.ctriar_{stress_strain}'
                if stress_strain == 'force':
                    iresult = _real_shell_force(
                        cresult_name, name, iresult, results, domains, group, index, version,
                        ids, model, subcases=None)
                else:
                    iresult = _real_shell_element(
                        cresult_name, name, iresult, results, domains, group, index, version,
                        ids, model, subcases=None)

            elif name == 'QUAD4_COMP':
                cresult_name = f'{stress_strain}.cquad4_composite_{stress_strain}'
                iresult = _real_composite_shell(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'TRIA3_COMP':
                cresult_name = f'{stress_strain}.ctria3_composite_{stress_strain}'
                iresult = _real_composite_shell(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'QUADR_COMP':
                cresult_name = f'{stress_strain}.cquadr_composite_{stress_strain}'
                iresult = _real_composite_shell(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'TRIAR_COMP':
                cresult_name = f'{stress_strain}.ctriar_composite_{stress_strain}'
                iresult = _real_composite_shell(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name == 'TETRA':
                if stress_strain == 'force':
                    log.warning(f'skipping {name} {stress_strain}')
                    continue
                cresult_name = f'{stress_strain}.ctetra_{stress_strain}'
                iresult = _real_solid_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'PENTA':
                if stress_strain == 'force':
                    log.warning(f'skipping {name} {stress_strain}')
                    continue
                cresult_name = f'{stress_strain}.cpenta_{stress_strain}'
                iresult = _real_solid_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'HEXA':
                if stress_strain == 'force':
                    log.warning(f'skipping {name} {stress_strain}')
                    continue
                cresult_name = f'{stress_strain}.chexa_{stress_strain}'
                iresult = _real_solid_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            # -----------------------------------------
            #complex       01234
            elif name in {'ELAS1_CPLX', 'ELAS2_CPLX', 'ELAS3_CPLX', 'ELAS4_CPLX'}:
                n = name[4]
                cresult_name = f'{stress_strain}.celas{n}_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name in {'DAMP1_CPLX', 'DAMP2_CPLX', 'DAMP3_CPLX', 'DAMP4_CPLX'}:
                n = name[4]
                cresult_name = f'{stress_strain}.cdamp{n}_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name == 'BAR_CPLX':
                cresult_name = f'{stress_strain}.cbar_{stress_strain}'
                iresult = _complex_bar_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'BEAM_CPLX':
                cresult_name = f'{stress_strain}.cbeam_{stress_strain}'
                iresult = _complex_beam_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'CONROD_CPLX':
                cresult_name = f'{stress_strain}.conrod_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'ROD_CPLX':
                cresult_name = f'{stress_strain}.crod_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'TUBE_CPLX':
                cresult_name = f'{stress_strain}.ctube_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'VISC_CPLX':
                cresult_name = f'{stress_strain}.cvisc_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'SHEAR_CPLX':
                cresult_name = f'{stress_strain}.cshear_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            elif name == 'BUSH_CPLX':
                cresult_name = f'{stress_strain}.cbush_{stress_strain}'
                iresult = load_complex_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name in {'TRIA3_CPLX', 'TRIA6_CPLX', 'TRIAR_CPLX',
                          'QUAD4_CPLX', 'QUAD8_CPLX', 'QUADR_CPLX',
                          'QUAD4_CN_CPLX', 'QUAD_CN_CPLX'}:
                if name in {'QUAD4_CPLX', 'QUAD4_CN_CPLX', 'QUAD_CN_CPLX'}:
                    cresult_name = f'{stress_strain}.cquad4_{stress_strain}'
                elif name == 'QUAD8_CPLX':
                    cresult_name = f'{stress_strain}.cquad8_{stress_strain}'
                elif name == 'QUADR_CPLX':
                    cresult_name = f'{stress_strain}.cquadr_{stress_strain}'
                elif name == 'TRIA3_CPLX':
                    cresult_name = f'{stress_strain}.ctria3_{stress_strain}'
                elif name == 'TRIA6_CPLX':
                    cresult_name = f'{stress_strain}.ctria6_{stress_strain}'
                elif name == 'TRIAR_CPLX':
                    cresult_name = f'{stress_strain}.ctriar_{stress_strain}'
                if stress_strain == 'force':
                    iresult = _complex_shell_force(
                        cresult_name, name, iresult, results, domains, group, index, version,
                        ids, model, subcases=None)
                else:
                    iresult = _complex_shell_stress(
                        cresult_name, iresult, results, domains, group, index, version,
                        ids, model, subcases=None)

            elif name in {'TRIA3_COMP_CPLX', 'TRIAR_COMP_CPLX',
                          'QUAD4_COMP_CPLX', 'QUADR_COMP_CPLX'}:
                if stress_strain == 'force':
                    log.warning(f'skipping {name} {stress_strain}')
                    continue

                if name == 'TRIA3_COMP_CPLX':
                    cresult_name = f'{stress_strain}.ctria3_composite_{stress_strain}'
                elif name == 'TRIAR_COMP_CPLX':
                    cresult_name = f'{stress_strain}.ctriar_composite_{stress_strain}'
                elif name == 'QUAD4_COMP_CPLX':
                    cresult_name = f'{stress_strain}.cquad4_composite_{stress_strain}'
                elif name == 'QUADR_COMP_CPLX':
                    cresult_name = f'{stress_strain}.cquadr_composite_{stress_strain}'

                iresult = _complex_composite_shell(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name in {'HEXA_CPLX', 'PENTA_CPLX', 'TETRA_CPLX'}:
                if stress_strain == 'force':
                    log.warning(f'skipping {name} {stress_strain}')
                    continue
                if name == 'HEXA_CPLX':
                    cresult_name = f'{stress_strain}.chexa_{stress_strain}'
                elif name == 'PENTA_CPLX':
                    cresult_name = f'{stress_strain}.cpenta_{stress_strain}'
                elif name == 'TETRA_CPLX':
                    cresult_name = f'{stress_strain}.ctetra_{stress_strain}'
                iresult = _complex_solid_element(
                    cresult_name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)

            elif name in {'GRAD_FLUX', 'HBDYE'}:
                iresult = _thermal_element_force(
                    name, iresult, results, domains, group, index, version,
                    ids, model, subcases=None)
            else:
                log.warning(h5_node_)
                #raise NotImplementedError(name)
        else:
            print(h5_node_)
            raise NotImplementedError(h5_node_)

def load_complex_element(result_name: str,
                         iresult: int,
                         results: dict[int, Function],
                         domains_df: pd.DataFrame,
                         group: Table,
                         index: Table,
                         version: int,
                         ids: np.ndarray,
                         model: OP2,
                         subcases: Optional[list[int]]=None) -> int:

    if result_name in {'stress.crod_stress', 'stress.conrod_stress', 'stress.ctube_stress'}:
        class_obj = ComplexRodStressArray
        table_name = 'OES1'
    elif result_name  in {'force.crod_force', 'force.conrod_force', 'force.ctube_force'}:
        class_obj = ComplexRodForceArray
        table_name = 'OEF1'
    elif result_name in {'strain.crod_strain', 'strain.conrod_strain', 'strain.ctube_strain'}:
        class_obj = ComplexRodStrainArray
        table_name = 'OSTR1'

    elif result_name in {'stress.celas1_stress', 'stress.celas2_stress', 'stress.celas3_stress'}:
        class_obj = ComplexSpringStressArray
        table_name = 'OES1'
    elif result_name in {'strain.celas1_strain', 'strain.celas2_strain', 'strain.celas3_strain'}:
        class_obj = ComplexSpringStrainArray
        table_name = 'OSTR1'
    elif result_name in {'force.celas1_force', 'force.celas2_force', 'force.celas3_force', 'force.celas4_force'}:
        class_obj = ComplexSpringForceArray
        table_name = 'OEF1'
    elif result_name in {'force.cdamp1_force', 'force.cdamp2_force', 'force.cdamp3_force', 'force.cdamp4_force'}:
        class_obj = ComplexDamperForceArray
        table_name = 'OEF1'

    elif result_name == 'force.cvisc_force':
        class_obj = ComplexViscForceArray
        table_name = 'OEF1'
    elif result_name == 'force.cshear_force':
        class_obj = ComplexCShearForceArray
        table_name = 'OEF1'
    elif result_name == 'stress.cshear_stress':
        class_obj = ComplexShearStressArray
        table_name = 'OES1'
    elif result_name == 'strain.cshear_strain':
        class_obj = ComplexShearStrainArray
        table_name = 'OSTR1'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)
    is_strain = ('STRAIN' == stress_strain)
    is_force = ('FORCE' == stress_strain)

    basename = result_name + ' (complex)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'

    # dtype([('EID', '<i8'), ('AR', '<f8'), ('AI', '<f8'), ('TR', '<f8'), ('TI', '<f8'), ('DOMAIN_ID', '<i8')])  # CONROD/CROD
    #dtype([('EID', '<i8'), ('ASR', '<f8'), ('ASI', '<f8'), ('TSR', '<f8'), ('TSI', '<f8'), ('DOMAIN_ID', '<i8')])  # CTUBE
    EID = group['EID']
    nelements = len(EID)
    #names = group.dtype.names

    if is_force:
        if result_name in {'force.conrod_force', 'force.crod_force', 'force.ctube_force', 'force.cvisc_force'}:
            #('EID', 'AFR', 'AFI', 'TRQR', 'TRQI', 'DOMAIN_ID')
            assert version == 0, version
            nresults = 2
            A = real_imag_to_complex(group['AFR'], group['AFI'])
            T = real_imag_to_complex(group['TRQR'], group['TRQI'])
            DATA = hstack_shape(nelements, A, T)
        elif 'celas' in result_name or 'cdamp' in result_name:
            #('EID', 'FR', 'FI', 'DOMAIN_ID')
            assert version == 0, version
            nresults = 1
            F = real_imag_to_complex(group['FR'], group['FI'])
            DATA = hstack_shape(nelements, F)
        elif result_name == 'force.cshear_force':
            assert version == 0, version
            nresults = 16
            DATA = hstack_shape(
                nelements,
                real_imag_to_complex(group['F41R'], group['F41I']),
                real_imag_to_complex(group['F21R'], group['F21I']),
                real_imag_to_complex(group['F12R'], group['F12I']),
                real_imag_to_complex(group['F32R'], group['F32I']),
                real_imag_to_complex(group['F23R'], group['F23I']),
                real_imag_to_complex(group['F43R'], group['F43I']),
                real_imag_to_complex(group['F34R'], group['F34I']),
                real_imag_to_complex(group['F14R'], group['F14I']),
                real_imag_to_complex(group['KF1R'], group['KF1I']),
                real_imag_to_complex(group['S12R'], group['S12I']),
                real_imag_to_complex(group['KF2R'], group['KF2I']),
                real_imag_to_complex(group['S23R'], group['S23I']),
                real_imag_to_complex(group['KF3R'], group['KF3I']),
                real_imag_to_complex(group['S34R'], group['S34I']),
                real_imag_to_complex(group['KF4R'], group['KF4I']),
                real_imag_to_complex(group['S41R'], group['S41I']),
            )
        else:  # pragma: no cover
            raise NotImplementedError(result_name)
    elif 'crod_' in result_name or 'conrod_' in result_name:
        assert version == 0, version
        nresults = 2
        A = real_imag_to_complex(group['AR'], group['AI'])
        T = real_imag_to_complex(group['TR'], group['TI'])
        DATA = hstack_shape(nelements, A, T)
    elif 'ctube_' in result_name:
        assert version == 0, version
        nresults = 2
        A = real_imag_to_complex(group['ASR'], group['ASI'])
        T = real_imag_to_complex(group['TSR'], group['TSI'])  # elements/complex_elements.h5 (MSC 2020.0)
        DATA = hstack_shape(nelements, A, T)
    elif 'cshear_' in result_name:
        assert version == 0, version
        nresults = 2
        tmax = real_imag_to_complex(group['TMAXR'], group['TMAXI'])
        tavg = real_imag_to_complex(group['TAVGR'], group['TAVGI'])
        DATA = hstack_shape(nelements, tmax, tavg)
    elif 'celas' in result_name:
        assert version == 0, version
        nresults = 1
        DATA = real_imag_to_complex(group['SR'], group['SI']).reshape(nelements, 1)
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index,
        EID, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            datas = []
            idomain = []
            nelement = []
            ntimes = len(group)
            for itime, (idomaini, elementi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(elementi)
                nelement.append(nelementi)
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nelements = len(elementi)
            if data.shape != (ntimes, nelements, nresults):
                raise RuntimeError(f'result_name={result_name}; nresults={nresults} data.shape={data.shape}')

            if is_freq:
                freq = freq_data
                if hasattr(class_obj, 'add_freq_case'):
                    res = class_obj.add_freq_case(
                        table_name, element_name,
                        elementi, data, isubcase,
                        freq,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                else:
                    num_wide = 1 + 2 * nresults
                    if is_force:
                        data_code = oef_complex_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                    else:
                        data_code = oes_complex_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                        _set_stress_strain_bits(data_code, is_strain)
                    _set_element_type(data_code, element_name)
                    res = set_freq_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), freq)

            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                if hasattr(class_obj, 'add_complex_modes_case'):
                    res = class_obj.add_complex_modes_case(
                        table_name, elementi, data, isubcase,
                        modes, eigrs, eigis,
                        element_name,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                else:
                    num_wide = 1 + 2 * nresults
                    if is_force:
                        data_code = oef_complex_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                    else:
                        data_code = oes_complex_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                        _set_stress_strain_bits(data_code, is_strain)
                    _set_element_type(data_code, element_name)
                    res = set_complex_modes_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, res)

    return iresult

def hstack_shape(nelements: int, *arrays):
    DATA = np.hstack([array.reshape(nelements, 1) for array in arrays])
    return DATA

#result_name_to_class_table_name_map = {}
def _real_element(result_name: str,
                  iresult: int,
                  results: dict[int, Function],
                  domains_df: pd.DataFrame,
                  group: Table,
                  index: Table,
                  version: int,
                  ids: np.ndarray,
                  model: OP2,
                  subcases: Optional[list[int]]=None) -> int:

    if result_name in {'stress.crod_stress', 'stress.conrod_stress', 'stress.ctube_stress'}:
        class_obj = RealRodStressArray
        table_name = 'OES1'
    elif result_name  in {'force.crod_force', 'force.conrod_force', 'force.ctube_force'}:
        class_obj = RealRodForceArray
        table_name = 'OEF1'
    elif result_name in {'strain.crod_strain', 'strain.conrod_strain', 'strain.ctube_strain'}:
        class_obj = RealRodStrainArray
        table_name = 'OSTR1'

    elif result_name in {'stress.celas1_stress', 'stress.celas2_stress', 'stress.celas3_stress'}:
        class_obj = RealSpringStressArray
        table_name = 'OES1'
    elif result_name in {'strain.celas1_strain', 'strain.celas2_strain', 'strain.celas3_strain'}:
        class_obj = RealSpringStrainArray
        table_name = 'OSTR1'
    elif result_name in {'force.celas1_force', 'force.celas2_force',
                         'force.celas3_force', 'force.celas4_force'}:
        class_obj = RealSpringForceArray
        table_name = 'OEF1'
    elif result_name in {'force.cdamp1_force', 'force.cdamp2_force',
                         'force.cdamp3_force', 'force.cdamp4_force'}:
        class_obj = RealDamperForceArray
        table_name = 'OEF1'
    elif result_name == 'force.cvisc_force':
        class_obj = RealViscForceArray
        table_name = 'OEF1'

    elif result_name == 'stress.cshear_stress':
        class_obj = RealShearStressArray
        table_name = 'OES1'
    #elif result_name == 'cshear_strain':
        #class_obj = RealShearStrainArray
        #table_name = 'OSTR1'
    elif result_name == 'force.cshear_force':
        class_obj = RealCShearForceArray
        table_name = 'OEF1'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)
    #is_strain = ('STRAIN' == stress_strain)
    #is_force = ('FORCE' == stress_strain)

    basename = result_name + ' (real)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'


    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    EID = group['EID']
    nelements = len(EID)
    nlength = index['LENGTH'].sum()

    if result_name in {'force.conrod_force', 'force.crod_force', 'force.ctube_force', 'force.cvisc_force'}:
        #('EID', 'AF', 'TRQ', 'DOMAIN_ID')
        assert version == 0, version
        axial = group['AF']
        torque = group['TRQ']
        DATA = hstack_shape(nelements, axial, torque)
    elif result_name in {'force.cdamp1_force', 'force.cdamp2_force', 'force.cdamp3_force', 'force.cdamp4_force',
                         'force.celas1_force', 'force.celas2_force', 'force.celas3_force', 'force.celas4_force',}:
        #('EID', 'F', 'DOMAIN_ID')
        assert version == 0, version
        force = group['F']
        DATA = hstack_shape(nelements, force)
    elif result_name in {'strain.conrod_strain', 'strain.crod_strain',
                         'stress.conrod_stress', 'stress.crod_stress'}:
        #('EID', 'A', 'T', 'MSA', 'MST', 'DOMAIN_ID')
        assert version == 0, version
        axial = group['A']
        torque = group['T']
        axial_margin = group['MSA']
        torsion_margin = group['MST']
        DATA = hstack_shape(nelements, axial, torque, axial_margin, torsion_margin)
    elif result_name in {'stress.ctube_stress', 'strain.ctube_strain'}:
        #('EID', 'AS', 'MSA', 'TS', 'MST', 'DOMAIN_ID')
        assert version == 0, version
        axial = group['AS']
        torque = group['TS']
        axial_margin = group['MSA']
        torsion_margin = group['MST']
        DATA = hstack_shape(nelements, axial, torque, axial_margin, torsion_margin)

    elif result_name in {'stress.celas1_stress', 'stress.celas2_stress', 'stress.celas3_stress', 'stress.celas4_stress',
                         'strain.celas1_strain', 'strain.celas2_strain', 'strain.celas3_strain', 'strain.celas4_strain'}:
        #('EID', 'S', 'DOMAIN_ID')
        assert version == 0, version
        stress = group['S']
        DATA = hstack_shape(nelements, stress)
    elif result_name in {'stress.cshear_stress', 'strain.cshear_strain'}:
        # dtype=[('EID', '<i8'), ('TMAX', '<f8'), ('TAVG', '<f8'), ('MS', '<f8'), ('DOMAIN_ID', '<i8')])
        assert version == 0, version
        tmax = group['TMAX']
        tavg = group['TAVG']
        margin = group['MS']
        DATA = hstack_shape(nelements, tmax, tavg, margin)

    elif result_name == 'force.cshear_force':
        assert version == 0, version
        # dtype=[('EID', '<i8'), ('F41', '<f8'), ('F21', '<f8'), ('F12', '<f8'), ('F32', '<f8'),
        #        ('F23', '<f8'), ('F43', '<f8'), ('F34', '<f8'), ('F14', '<f8'), ('KF1', '<f8'),
        #        ('S12', '<f8'), ('KF2', '<f8'), ('S23', '<f8'), ('KF3', '<f8'), ('S34', '<f8'),
        #        ('KF4', '<f8'), ('S41', '<f8'), ('DOMAIN_ID', '<i8')])
        #'force41', 'force21', 'force12', 'force32', 'force23', 'force43',
        #'force34', 'force14',
        #'kick_force1', 'shear12', 'kick_force2', 'shear23',
        #'kick_force3', 'shear34', 'kick_force4', 'shear41',
        force41 = group['F41']
        force21 = group['F21']
        force12 = group['F12']
        force32 = group['F32']
        force23 = group['F23']
        force43 = group['F43']
        force34 = group['F34']
        force14 = group['F14']
        kick_force1 = group['KF1']
        kick_force2 = group['KF2']
        kick_force3 = group['KF3']
        kick_force4 = group['KF4']
        shear12 = group['S12']
        shear23 = group['S23']
        shear34 = group['S34']
        shear41 = group['S41']
        DATA = hstack_shape(
            nelements,
            force41, force21, force12, force32,
            force23, force43, force34, force14,
            kick_force1, shear12, kick_force2, shear23,
            kick_force3, shear34, kick_force4, shear41)
    else:  # pragma: no cover
        raise NotImplementedError(result_name)

    assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index,
        EID, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            #ntimes = len(group)
            for itime, (idomaini, elementi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(elementi)
                nelement.append(nelementi)
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nelements = len(elementi)
            #assert data.shape == (ntimes, nelements, 9), data.shape

            if is_static:
                if hasattr(class_obj, 'add_static_case'):
                    disp = class_obj.add_static_case(
                        table_name, element_name, elementi, data, isubcase,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                else:
                    num_wide = 1 + data.shape[2]
                    if stress_strain == 'FORCE':
                        data_code = oef_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                    else:
                        data_code = oes_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                        _set_stress_strain_bits(data_code, stress_strain == 'STRAIN')
                    _set_element_type(data_code, element_name)
                    disp = set_static_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data))
            elif is_transient:
                times = transient_data
                if hasattr(class_obj, 'add_transient_case') and class_obj is not RealViscForceArray:
                    disp = class_obj.add_transient_case(
                        table_name, element_name, elementi, data, isubcase,
                        times,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                else:
                    num_wide = 1 + data.shape[2]
                    if stress_strain == 'FORCE':
                        data_code = oef_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                    else:
                        data_code = oes_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                        _set_stress_strain_bits(data_code, stress_strain == 'STRAIN')
                    _set_element_type(data_code, element_name)
                    disp = set_transient_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), times)
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                if hasattr(class_obj, 'add_modal_case') and class_obj not in {RealCShearForceArray, RealViscForceArray}:
                    disp = class_obj.add_modal_case(
                        table_name, element_name, elementi, data, isubcase,
                        modes, eigenvalues, freqs,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                else:
                    num_wide = 1 + data.shape[2]
                    if stress_strain == 'FORCE':
                        data_code = oef_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                    else:
                        data_code = oes_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                        _set_stress_strain_bits(data_code, stress_strain == 'STRAIN')
                    _set_element_type(data_code, element_name)
                    disp = set_modal_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), modes, eigenvalues, freqs)
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                if hasattr(class_obj, 'add_post_buckling_case'):
                    disp = class_obj.add_post_buckling_case(
                        table_name, element_name, elementi, data, isubcase,
                        modes, eigrs, eigis,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                else:
                    num_wide = 1 + data.shape[2]
                    if stress_strain == 'FORCE':
                        data_code = oef_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                    else:
                        data_code = oes_real_data_code(
                            table_name, element_name, num_wide,
                            is_sort1=True, is_random=False, random_code=0,
                            title='', subtitle='', label='', is_msc=True)
                        _set_stress_strain_bits(data_code, stress_strain == 'STRAIN')
                    _set_element_type(data_code, element_name)
                    disp = set_post_buckling_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _bar_element(result_name: str,
                  iresult: int,
                  results: dict[int, Function],
                  domains_df: pd.DataFrame,
                  group: Table,
                  index: Table,
                  version: int,
                  ids: np.ndarray,
                  model: OP2,
                  subcases: Optional[list[int]]=None) -> int:

    if result_name == 'stress.cbar_stress':
        class_obj = RealBarStressArray
        table_name = 'OES1X'
    elif result_name == 'strain.cbar_strain':
        class_obj = RealBarStrainArray
        table_name = 'OSTR1X'
    elif result_name == 'force.cbar_force':
        class_obj = RealCBarForceArray
        table_name = 'OEF1X'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)

    #is_strain = ('STRAIN' == stress_strain)
    #is_force = ('FORCE' == stress_strain)

    basename = result_name + ' (real)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'


    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    EID = group['EID']
    nelements = len(EID)
    nlength = index['LENGTH'].sum()

    model.log.info(f"bar_element: {result_name}")
    if result_name == 'force.cbar_force':
        # ('EID', 'BM1A', 'BM2A', 'BM1B', 'BM2B', 'TS1', 'TS2', 'AF', 'TRQ', 'DOMAIN_ID')
        assert version == 0, version
        bm1a = group['BM1A']
        bm2a = group['BM2A']
        bm1b = group['BM1B']
        bm2b = group['BM2B']
        ts1  = group['TS1']
        ts2  = group['TS2']
        axial = group['AF']
        torque = group['TRQ']
        DATA = hstack_shape(nelements, bm1a, bm2a, bm1b, bm2b, ts1, ts2, axial, torque)
    elif result_name in {'stress.cbar_stress', 'strain.cbar_strain'}:
        # ('EID', 'X1A', 'X2A', 'X3A', 'X4A', 'MAXA', 'MINA', 'MST', 'AX',
        #        'X1B', 'X2B', 'X3B', 'X4B', 'MAXB', 'MINB', 'MSC', 'DOMAIN_ID')
        #headers = ['s1a', 's2a', 's3a', 's4a', 'axial', 'smaxa', 'smina', 'MS_tension',
                   #'s1b', 's2b', 's3b', 's4b',          'smaxb', 'sminb', 'MS_compression']
        s1a = group['X1A']
        s2a = group['X2A']
        s3a = group['X3A']
        s4a = group['X4A']

        s1b = group['X1B']
        s2b = group['X2B']
        s3b = group['X3B']
        s4b = group['X4B']
        smaxa = group['MAXA']
        smina = group['MINA']

        smaxb = group['MAXB']
        sminb = group['MINB']
        mst = group['MST']
        msc = group['MSC']
        axial = group['AX']
        DATA = hstack_shape(nelements,
                            s1a, s2a, s3a, s4a, axial, smaxa, smina, mst,
                            s1b, s2b, s3b, s4b,        smaxb, sminb, msc)
    else:  # pragma: no cover
        raise NotImplementedError(result_name)

    assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index,
        EID, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            #ntimes = len(group)
            for itime, (idomaini, elementi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(elementi)
                nelement.append(nelementi)
                datas.append(datai)
                #x = 1
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nelements = len(elementi)
            #assert data.shape == (ntimes, nelements, 9), data.shape

            if is_static:
                disp = class_obj.add_static_case(
                    table_name, element_name, elementi, data, isubcase,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                times = transient_data
                #if not hasattr(class_obj, 'add_transient_case'):
                    #model.log.warning(f'skipping {result_name} - add_transient_case')
                    #continue
                disp = class_obj.add_transient_case(
                    table_name, element_name, elementi, data, isubcase,
                    times,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                disp = class_obj.add_modal_case(
                    table_name, element_name, elementi, data, isubcase,
                    modes, eigenvalues, freqs,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_post_buckling:
                #if not hasattr(class_obj, 'add_post_buckling_case'):
                    #model.log.warning(f'skipping {result_name} - add_post_buckling_case')
                    #continue
                modes, eigrs, eigis = buckling_data
                disp = class_obj.add_post_buckling_case(
                    table_name, element_name, elementi, data, isubcase,
                    modes, eigrs, eigis,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _beam_element(result_name: str,
                  iresult: int,
                  results: dict[int, Function],
                  domains_df: pd.DataFrame,
                  group: Table,
                  index: Table,
                  version: int,
                  ids: np.ndarray,
                  model: OP2,
                  subcases: Optional[list[int]]=None) -> int:

    if result_name == 'stress.cbeam_stress':
        class_obj = RealBeamStressArray
        table_name = 'OES1X'
    elif result_name == 'strain.cbeam_strain':
        class_obj = RealBeamStrainArray
        table_name = 'OSTR1X'
    elif result_name == 'force.cbeam_force':
        class_obj = RealCBeamForceArray
        table_name = 'OEF1X'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)

    #is_strain = ('STRAIN' == stress_strain)
    #is_force = ('FORCE' == stress_strain)

    basename = result_name + ' (real)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'


    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    EID = group['EID']
    nelements = len(EID)
    nlength = index['LENGTH'].sum()

    nstations_per_element = 11
    nstations = nelements * nstations_per_element
    if result_name == 'force.cbeam_force':
        #('EID', 'GRID', 'SD', 'BM1', 'BM2', 'TS1', 'TS2', 'AF', 'TTRQ', 'WTRQ', 'DOMAIN_ID')
        assert version == 0, version
        #'sd', 'bending_moment1', 'bending_moment2', 'shear1', 'shear2',
        #'axial_force', 'total_torque', 'warping_torque']
        element_nodes = np.zeros((nstations, 2), dtype=EID.dtype)
        element_nodes[:, 0] = np.repeat(EID, nstations_per_element)
        element_nodes[:, 1] = group['GRID'].ravel()
        xxb = group['SD']
        bm1 = group['BM1']
        bm2 = group['BM2']
        shear1  = group['TS1']
        shear2  = group['TS2']
        axial = group['AF']
        torque = group['TTRQ']
        warping_torque = group['WTRQ']
        nresults = 8
        DATA = np.stack([xxb, bm1, bm2, shear1, shear2,
                         axial, torque, warping_torque], axis=2)
    elif result_name in {'stress.cbeam_stress', 'strain.cbeam_strain'}:
        assert version == 0, version
        element_nodes = np.zeros((nstations, 2), dtype=EID.dtype)
        element_nodes[:, 0] = np.repeat(EID, nstations_per_element)
        element_nodes[:, 1] = group['GRID'].ravel()

        xxb = group['SD']
        #('EID', 'GRID', 'SD', 'XC', 'XD', 'XE', 'XF', 'MAX', 'MIN', 'MST', 'MSC', 'DOMAIN_ID')
        ##'grid', 'xxb',
        #'sxc', 'sxd', 'sxe', 'sxf',
        #'smax', 'smin', 'MS_tension', 'MS_compression'

        sxc = group['XC']
        sxd = group['XD']
        sxe = group['XE']
        sxf = group['XF']

        smax = group['MAX']
        smin = group['MIN']

        mst = group['MST']
        msc = group['MSC']
        nresults = 8
        DATA = np.stack([sxc, sxd, sxe, sxf,
                         smax, smin, mst, msc], axis=2)
    else:  # pragma: no cover
        raise NotImplementedError(result_name)
    element_nodes = element_nodes.reshape(nelements, nstations_per_element, 2)

    assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'

    #DATA = DATA.reshape(nelements, nstations_per_element, nresults)
    mode, eigr, eigi, data_by_group = _get_data_by_group_fiber_element(
        basename, domains_df, index,
        element_nodes, xxb, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            #ntimes = len(group)
            for itime, (idomaini, element_nodei, xxbi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(element_nodei)
                nelement.append(nelementi)
                nstationsi = nstations_per_element * nelementi
                datas.append(datai.reshape(nstationsi, nresults))
            element_node = element_nodei.reshape(nstationsi, 2)
            xxb_case = xxbi.reshape(nstationsi)

            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nelements = len(element_nodei)
            #assert data.shape == (ntimes, nelements, 9), data.shape

            if is_static:
                disp = class_obj.add_static_case(
                    table_name, element_name, element_node, xxb_case, data, isubcase,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                times = transient_data
                #if not hasattr(class_obj, 'add_transient_case'):
                    #model.log.warning(f'skipping {result_name} - add_transient_case')
                    #continue
                disp = class_obj.add_transient_case(
                    table_name, element_name, element_node, xxb_case, data, isubcase,
                    times,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                #if not hasattr(class_obj, 'add_modal_case'):
                    #model.log.warning(f'skipping {result_name} - add_modal_case')
                    #continue
                disp = class_obj.add_modal_case(
                    table_name, element_name, element_node, xxb_case, data, isubcase,
                    modes, eigenvalues, freqs,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                disp = class_obj.add_post_buckling_case(
                    table_name, element_name, element_node, xxb_case, data, isubcase,
                    modes, eigrs, eigis,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _real_shell_element(result_name: str,
                        group_name: str,
                        iresult: int,
                        results: dict[int, Function],
                        domains_df: pd.DataFrame,
                        group: Table,
                        index: Table,
                        version: int,
                        ids: np.ndarray,
                        model: OP2,
                        subcases: Optional[list[int]]=None) -> int:

    if result_name in {'stress.ctria3_stress', 'stress.ctria6_stress', 'stress.ctriar_stress',
                       'stress.cquad4_stress', 'stress.cquad8_stress', 'stress.cquadr_stress',
                       'stress.cquad_stress'}:
        class_obj = RealPlateStressArray
        table_name = 'OES1'
    elif result_name in {'strain.ctria3_strain', 'strain.ctria6_strain', 'strain.ctriar_strain',
                         'strain.cquad4_strain', 'strain.cquad8_strain', 'strain.cquadr_strain',
                         'strain.cquad_strain'}:
        class_obj = RealPlateStrainArray
        table_name = 'OSTR1'
    elif result_name in {'force.cquad4_force'} and group_name == 'QUAD4':
        class_obj = RealPlateBilinearForceArray
        table_name = 'OEF1'
    elif result_name in {'force.cquad4_force'} and group_name == 'QUAD4_CN':
        class_obj = RealPlateForceArray
        table_name = 'OEF1'
    else:
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)
    #is_strain = ('STRAIN' == stress_strain)
    #is_force = ('FORCE' == stress_strain)

    basename = result_name + ' (real)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'

    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    EID = group['EID']
    nelements = len(EID)
    nlength = index['LENGTH'].sum()

    # ('EID', 'TERM', 'GRID', 'MX', 'MY', 'MXY', 'BMX', 'BMY', 'BMXY', 'TX', 'TY', 'DOMAIN_ID')
    is_cen_slash = 'TERM' in group.dtype.names
    if 'ctria3' in result_name:
        nnodes = 1
        # ('EID', 'FD1', 'X1', 'Y1', 'TXY1', 'FD2', 'X2', 'Y2', 'TXY2', 'DOMAIN_ID')
        assert version == 0, version
        #[oxx, oyy, ozz, txy, tyz, txz, o1, o2, o3, ovmShear]

        nlayers_half = nelements
        nlayers = nlayers_half * 2

        element_node = np.zeros((nlayers_half, 4), dtype=EID.dtype)
        element_node[:, 0] = EID
        element_node[:, 2] = EID

        FIBER = np.stack([group['FD1'], group['FD2']], axis=1)
        assert FIBER.shape[0] == nlength, f'fiber.shape={FIBER.shape}; nlength={nlength}'
        X1 = group['X1']
        Y1 = group['Y1']
        TXY1 = group['TXY1']
        X2 = group['X2']
        Y2 = group['Y2']
        TXY2 = group['TXY2']
        #fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm
        angle = np.nan * X1
        major = np.nan * X1
        minor = np.nan * X1
        ovm = np.nan * X1

        DATA = np.stack([
            group['FD1'], X1, Y1, TXY1, angle, major, minor, ovm,
            group['FD2'], X2, Y2, TXY2, angle, major, minor, ovm,
        ], axis=1)
        assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    elif group_name == 'QUAD4':
        # why is there no T????
        #('EID', 'FD1', 'X1', 'Y1', 'XY1', 'FD2', 'X2', 'Y2', 'XY2', 'DOMAIN_ID')
        assert version == 0, version
        nnodes = 1
        #[oxx, oyy, ozz, txy, tyz, txz, o1, o2, o3, ovmShear]

        nlayers_half = nelements
        #nlayers = nlayers_half * 2
        element_node = np.zeros((nlayers_half, 4), dtype=EID.dtype)
        element_node[:, 0] = EID
        element_node[:, 2] = EID

        FIBER = np.stack([group['FD1'], group['FD2']], axis=1)
        assert FIBER.shape[0] == nlength, f'fiber.shape={FIBER.shape}; nlength={nlength}'
        X1 = group['X1']
        Y1 = group['Y1']
        TXY1 = group['XY1']
        X2 = group['X2']
        Y2 = group['Y2']
        TXY2 = group['XY2']
        #fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm
        angle = np.nan * X1
        major = np.nan * X1
        minor = np.nan * X1
        ovm = np.nan * X1

        DATA = np.stack([
            group['FD1'], X1, Y1, TXY1, angle, major, minor, ovm,
            group['FD2'], X2, Y2, TXY2, angle, major, minor, ovm,
        ], axis=1)
        assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    elif is_cen_slash and ('stress' in result_name or 'strain' in result_name):
        assert group_name in {'QUAD_CN', 'QUAD4_CN', 'QUAD8', 'QUADR', 'TRIA6', 'TRIAR'}, (
            f'group_name={group_name}\n{group.dtype.names}\n{group}')
        grid = group['GRID'].copy()
        grid[:, 0] = 0
        neid_, nnodes = grid.shape
        # 2 fiber rows per (elem, node): shape (nelements, 4*nnodes) -> reshaped to (2*nelements*nnodes, 2)
        en = np.zeros((nelements, nnodes, 2, 2), dtype=EID.dtype)
        en[:, :, :, 0] = EID[:, np.newaxis, np.newaxis]
        en[:, :, :, 1] = grid[:, :, np.newaxis]
        element_node = en.reshape((nelements, 4 * nnodes))

        X1 = group['X1']
        Y1 = group['Y1']
        TXY1 = group['TXY1']
        X2 = group['X2']
        Y2 = group['Y2']
        TXY2 = group['TXY2']
        FIBER = np.stack([group['FD1'], group['FD2']], axis=2)
        assert FIBER.shape[0] == nlength, f'fiber.shape={FIBER.shape}; nlength={nlength}'
        angle = np.nan * X1
        major = np.nan * X1
        minor = np.nan * X1
        ovm = np.nan * X1
        DATA = np.stack([
            group['FD1'], X1, Y1, TXY1, angle, major, minor, ovm,
            group['FD2'], X2, Y2, TXY2, angle, major, minor, ovm,
        ], axis=2)
        assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    elif is_cen_slash and result_name in {'force.cquad4_force'}:
        # ('EID', 'TERM', 'GRID', 'MX', 'MY', 'MXY', 'BMX', 'BMY', 'BMXY', 'TX', 'TY', 'DOMAIN_ID')
        raise NotImplementedError(group.dtype.names)
    elif is_cen_slash:
        raise NotImplementedError(f'CEN/: result_name={result_name}')
    else:# if 'cquad8' in result_name:
        assert group_name in {}, f'group_name={group_name}\n{group.dtype.names}\n{group}'
        # ('EID', 'FD1', 'X1', 'Y1', 'TXY1', 'FD2', 'X2', 'Y2', 'TXY2', 'DOMAIN_ID')
        assert version == 0, version
        #[oxx, oyy, ozz, txy, tyz, txz, o1, o2, o3, ovmShear]

        X1 = group['X1']
        Y1 = group['Y1']
        TXY1 = group['TXY1']
        X2 = group['X2']
        Y2 = group['Y2']
        TXY2 = group['TXY2']

        nnodes = X1.shape[1]

        nlayers_half = X1.size
        nlayers = nlayers_half * 2
        element_node = np.zeros((nlayers_half, 2), dtype=EID.dtype)

        grid = group['GRID']
        grid[:, 0] = 0  #  why was the centroid not 0???
        element_node[:, 0] = np.repeat(EID, nnodes)
        element_node[:, 1] = grid.ravel()
        element_node = element_node.reshape((nelements, 2*nnodes))
        #element_node = np.zeros((nelements, 2*nnodes), dtype=EID.dtype)

        #irange = np.arange(0, 2*nnodes, 2)
        #element_node[:, irange] = EID[:, np.newaxis]
        #for ii in irange:

        FIBER = np.stack([
            group['FD1'], # .reshape(nlayers_half, 1),
            group['FD2'], # .reshape(nlayers_half, 1),
        ], axis=2) # .reshape(nlayers)
        assert FIBER.shape[0] == nlength, f'fiber.shape={FIBER.shape}; nlength={nlength}'
        assert len(FIBER) == nelements
        #fiber_dist, oxx, oyy, txy, angle, majorP, minorP, ovm
        angle = np.nan * X1
        major = np.nan * X1
        minor = np.nan * X1
        ovm = np.nan * X1
        DATA = np.stack([
            group['FD1'], X1, Y1, TXY1, angle, major, minor, ovm,
            group['FD2'], X2, Y2, TXY2, angle, major, minor, ovm,
        ], axis=2)
        assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    #else:  # pragma: no cover
        #raise NotImplementedError(result_name)

    if nnodes == 5 and element_name == 'CQUAD4':
        element_name = 'CQUAD4-144'
    elif nnodes == 1 and element_name in {'CQUAD8', 'CQUADR', 'CTRIA6', 'CTRIAR'}:
        element_name += '_LINEAR'
        raise RuntimeError(element_name)

    #assert element_node.shape[1] == 4, element_node.shape
    mode, eigr, eigi, data_by_group = _get_data_by_group_fiber_element(
        basename, domains_df, index,
        element_node, FIBER, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            #ntimes = len(group)
            for itime, (idomaini, element_nodei, fiberi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(fiberi)
                nelement.append(nelementi)
                datas.append(datai)
            fiber_distance = fiberi.flatten()
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)

            # reshape it from:
            #  (N, 4) to (2N, 2); nlayers=2N
            #  (N, 4*5)=(N, 10*2) to (10N, 2); nlayers=10N
            #
            nlayersi = element_nodei.shape[0] * element_nodei.shape[1] // 2
            element_nodei = element_nodei.reshape((nlayersi, 2))

            if data.ndim == 3:
                # ctria3
                ntimes, _nelements, nresults2 = data.shape
                data = data.reshape(ntimes, 2*nelementi, 8)
            else:
                ntimes, nelements, nnodes, nresults2 = data.shape
                data = data.reshape(ntimes, 2*nelementi*nnodes, 8)
            assert nresults2 == 16

            #nelements = len(elementi)
            #assert data.shape == (ntimes, nelements, 9), data.shape

            if is_static:
                disp = class_obj.add_static_case(
                    table_name, element_name, nnodes, element_nodei, fiber_distance, data, isubcase,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                times = transient_data
                # if not hasattr(class_obj, 'add_transient_case'):
                #     model.log.warning(f'skipping {result_name} - add_transient_case')
                #     continue
                disp = class_obj.add_transient_case(
                    table_name, element_name, nnodes, element_nodei, fiber_distance, data, isubcase,
                    times,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                # if not hasattr(class_obj, 'add_modal_case'):
                #     model.log.warning(f'skipping {result_name} - add_modal_case')
                #     continue
                disp = class_obj.add_modal_case(
                    table_name, element_name, nnodes, element_nodei, fiber_distance, data, isubcase,
                    modes, eigenvalues, freqs,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                data_code = class_obj._add_case(
                    table_name, element_name, isubcase,
                    True, False, True, 0, '', '', '')
                disp = set_post_buckling_case(
                    class_obj, True, isubcase, data_code,
                    set_element_node_fiber_case, (nnodes, element_nodei, fiber_distance, data),
                    modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _real_solid_element(result_name: str,
                        iresult: int,
                        results: dict[int, Function],
                        domains_df: pd.DataFrame,
                        group: Table,
                        index: Table,
                        version: int,
                        ids: np.ndarray,
                        model: OP2,
                        subcases: Optional[list[int]]=None) -> int:

    if result_name in {'stress.chexa_stress', 'stress.cpenta_stress', 'stress.ctetra_stress'}:
        class_obj = RealSolidStressArray
        table_name = 'OES1'
    elif result_name in {'strain.chexa_strain', 'strain.cpenta_strain', 'strain.ctetra_strain'}:
        class_obj = RealSolidStrainArray
        table_name = 'OSTR1'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)
    #is_strain = ('STRAIN' == stress_strain)
    #is_force = ('FORCE' == stress_strain)

    basename = result_name + ' (real)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'


    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    EID = group['EID']
    nelements = len(EID)

    if 'chexa_' in result_name or 1:
    #elif 'ctetra_' in result_name:
    #elif 'cpenta_' in result_name:
        # dtype({'names': ['EID', 'CID', 'CTYPE', 'NODEF', 'GRID', 'X', 'Y', 'Z',
        #                  'TXY', 'TYZ', 'TZX', 'DOMAIN_ID'],
        #        'formats': ['<i8', '<i8', 'S4', '<i8', ('<i8', (9,)), ('<f8', (9,)), ('<f8', (9,)),
        #                    ('<f8', (9,)), ('<f8', (9,)), ('<f8', (9,)), ('<f8', (9,)), '<i8'],
        #        'offsets': [0, 8, 16, 24, 32, 104, 176, 248, 320, 392, 464, 536], 'itemsize': 544})
        assert version == 0, version
        #[oxx, oyy, ozz, txy, tyz, txz, o1, o2, o3, ovmShear]
        cid = group['CID']
        ctype = group['CTYPE']
        nodef = group['NODEF']
        grid = group['GRID'].ravel()
        ngrid = len(grid)

        oxx = group['X']
        oyy = group['Y']
        ozz = group['Z']
        txy = group['TXY']
        tyz = group['TYZ']
        txz = group['TZX']
        o1 = np.nan * oxx
        o2 = np.nan * oxx
        o3 = np.nan * oxx
        ovm_shear = np.nan * oxx

        nnodes_per_element = ngrid // nelements

        element_node = np.zeros((ngrid, 2), dtype=EID.dtype)
        element_node[:, 0] = np.repeat(EID, nnodes_per_element)
        element_node[:, 1] = grid

        element_cid = np.zeros((nelements, 2), dtype=EID.dtype)
        element_cid[:, 0] = EID
        element_cid[:, 1] = cid
        DATA = np.stack([oxx, oyy, ozz, txy, tyz, txz,
                         o1, o2, o3, ovm_shear], axis=2)
    else:  # pragma: no cover
        raise NotImplementedError(result_name)
    element_node = element_node.reshape(nelements, nnodes_per_element, 2)
    #element_cid = element_cid.reshape(nelements, 2)

    mode, eigr, eigi, data_by_group = _get_data_by_group_fiber_element(
        basename, domains_df, index,
        element_node, element_cid, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            ntimes = len(group)
            for itime, (idomaini, element_nodei, element_cidi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(element_cidi)
                nelement.append(nelementi)
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            #nelements = len(elementi)
            #assert data.shape == (ntimes, nelements, 9), data.shape
            element_nodei = element_nodei.reshape(nelementi*nnodes_per_element, 2)
            data = data.reshape(ntimes, nelementi*nnodes_per_element, 10)

            if is_static:
                disp = class_obj.add_static_case(
                    table_name, element_name, element_nodei, element_cidi, data, isubcase,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                times = transient_data
                if not hasattr(class_obj, 'add_transient_case'):
                    model.log.warning(f'skipping {result_name} - add_transient_case')
                    continue
                disp = class_obj.add_transient_case(
                    table_name, element_name, element_nodei, element_cidi, data, isubcase,
                    times,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                if not hasattr(class_obj, 'add_modal_case'):
                    model.log.warning(f'skipping {result_name} - add_modal_case')
                    continue
                disp = class_obj.add_modal_case(
                    table_name, element_name, element_nodei, element_cidi, data, isubcase,
                    modes, eigenvalues, freqs,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                disp = class_obj.add_post_buckling_case(
                    table_name, element_name, element_nodei, element_cidi, data, isubcase,
                    modes, eigrs, eigis,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _real_composite_shell(result_name: str,
                          iresult: int,
                          results: dict[int, Function],
                          domains_df: pd.DataFrame,
                          group: Table,
                          index: Table,
                          version: int,
                          ids: np.ndarray,
                          model: OP2,
                          subcases: Optional[list[int]]=None) -> int:
    if result_name in {'stress.ctria3_composite_stress', 'stress.ctria6_composite_stress', 'stress.ctriar_composite_stress',
                       'stress.cquad4_composite_stress', 'stress.cquad8_composite_stress', 'stress.cquadr_composite_stress'}:
        class_obj = RealCompositePlateStressArray
        table_name = 'OES1C'
    elif result_name in {'strain.ctria3_composite_strain', 'strain.ctria6_composite_strain', 'strain.ctriar_composite_strain',
                         'strain.cquad4_composite_strain', 'strain.cquad8_composite_strain', 'strain.cquadr_composite_strain'}:
        class_obj = RealCompositePlateStrainArray
        table_name = 'OSTR1C'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, composite, stress_strain = result_name.upper().split('.')[1].split('_')
    #is_strain = ('STRAIN' == stress_strain)

    basename = result_name + ' (real)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'


    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    assert version == 0, version
    EID = group['EID']
    nlayers = len(EID)

    element_layer = np.zeros((nlayers, 2), dtype=EID.dtype)
    element_layer[:, 0] = EID
    element_layer[:, 1] = group['PLY']
    X1 = group['X1']
    Y1 = group['Y1']
    T1 = group['T1']
    L1 = group['L1']
    L2 = group['L2']
    angle = X1 * np.nan
    major = X1 * np.nan
    minor = X1 * np.nan
    ovm = X1 * np.nan

    #[o11, o22, t12, t1z, t2z, angle, major, minor, ovm]
    #if X1.ndim == 1:
        #nnodes_per_element = 1
    #else:
        #nnodes_per_element = X1.shape[1]

    DATA = hstack_shape(nlayers,
                        X1, Y1, T1, L1, L2,
                        angle, major, minor, ovm)
    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index,
        element_layer, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            ntimes = len(group)
            for itime, (idomaini, elementi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(elementi)
                nelement.append(nelementi)
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nelements = len(elementi)
            assert data.shape == (ntimes, nelements, 9), data.shape

            if is_static:
                disp = class_obj.add_static_case(
                    table_name, elementi, data, isubcase, # freq,
                    element_name,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_transient:
                times = transient_data
                #if not hasattr(class_obj, 'add_transient_case'):
                    #model.log.warning(f'skipping {result_name} - add_transient_case')
                    #continue
                disp = class_obj.add_transient_case(
                    table_name, elementi, data, isubcase,
                    element_name, times,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')

            elif is_modes:
                #model.log.warning(f'skipping {result_name} - add_modal_case')
                modes, eigns, cycles = modes_data
                disp = class_obj.add_modal_case(
                    table_name, elementi, data, isubcase,
                    element_name, modes, eigns, cycles,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                disp = class_obj.add_post_buckling_case(
                    table_name, elementi, data, isubcase,
                    element_name, modes, eigrs, eigis,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _complex_composite_shell(result_name: str,
                             iresult: int,
                             results: dict[int, Function],
                             domains_df: pd.DataFrame,
                             group: Table,
                             index: Table,
                             version: int,
                             ids: np.ndarray,
                             model: OP2,
                             subcases: Optional[list[int]]=None) -> int:
    if result_name in {'stress.ctria3_composite_stress', 'stress.ctria6_composite_stress', 'stress.ctriar_composite_stress',
                       'stress.cquad4_composite_stress', 'stress.cquad8_composite_stress', 'stress.cquadr_composite_stress'}:
        class_obj = ComplexLayeredCompositeStressArray
        table_name = 'OES1C'
        is_strain = False
    elif result_name in {'strain.ctria3_composite_strain', 'strain.ctria6_composite_strain', 'strain.ctriar_composite_strain',
                         'strain.cquad4_composite_strain', 'strain.cquad8_composite_strain', 'strain.cquadr_composite_strain'}:
        class_obj = ComplexLayeredCompositeStrainArray
        table_name = 'OSTR1C'
        is_strain = True
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, composite, stress_strain = result_name.upper().split('.')[1].split('_')

    basename = result_name + ' (complex)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'


    #dtype=[('EID', '<i8'), ('PLY', '<i8'), ('X1', '<f8'), ('Y1', '<f8'),
    #       ('T1', '<f8'), ('L1', '<f8'), ('L2', '<f8'), ('DOMAIN_ID', '<i8')])
    assert version == 0, version
    EID = group['EID']
    nlayers = len(EID)

    element_layer = np.zeros((nlayers, 2), dtype=EID.dtype)
    element_layer[:, 0] = EID
    element_layer[:, 1] = group['PLY']

    ('EID', 'PLY', 'X1R', 'Y1R', 'T1R', 'L1R', 'L2R', 'X1I', 'Y1I', 'T1I', 'L1I', 'L2I', 'DOMAIN_ID')
    X1 = real_imag_to_complex(group['X1R'], group['X1I'])
    Y1 = real_imag_to_complex(group['Y1R'], group['Y1I'])
    T1 = real_imag_to_complex(group['T1R'], group['T1I'])  # T12

    # interlaminar shear
    L1 = real_imag_to_complex(group['L1R'], group['L1I'])  # TXZ-mat
    L2 = real_imag_to_complex(group['L2R'], group['L2I'])  # TYZ-mat
    #angle = X1 * np.nan
    #major = X1 * np.nan
    #minor = X1 * np.nan
    #ovm = X1 * np.nan

    #[o11, o22, t12, t1z, t2z, angle, major, minor, ovm]
    #if X1.ndim == 1:
        #nnodes_per_element = 1
    #else:
        #nnodes_per_element = X1.shape[1]

    DATA = hstack_shape(nlayers,
                        X1, Y1, T1, L1, L2)
    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index,
        element_layer, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            idomain = []
            nelement = []
            ntimes = len(group)
            for itime, (idomaini, element_layeri, datai) in group.items():
                idomain.append(idomaini)
                nelementi = len(element_layeri)
                nelement.append(nelementi)
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            data = np.stack(datas, axis=0)
            nelements = len(element_layeri)
            assert data.shape == (ntimes, nelements, 5), data.shape
            assert element_layeri.shape == (nelements, 2), element_layeri.shape

            comp_etype_map = {
                'CQUAD4': 95,
                'CQUAD8': 96,
                'CTRIA3': 97,
                'CTRIA6': 98,
                'CQUADR': 232,
                'CTRIAR': 233,
            }
            if is_freq:
                freq = freq_data
                num_wide = 11
                data_code = oes_complex_data_code(
                    table_name, element_name, num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_stress_strain_bits(data_code, is_strain)
                data_code['element_type'] = comp_etype_map[element_name]
                disp = set_freq_case(
                    class_obj, True, isubcase, data_code,
                    _set_element_layer_case, (element_layeri, data), freq)
            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                num_wide = 11
                data_code = oes_complex_data_code(
                    table_name, element_name, num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_stress_strain_bits(data_code, is_strain)
                data_code['element_type'] = comp_etype_map[element_name]
                disp = set_complex_modes_case(
                    class_obj, True, isubcase, data_code,
                    _set_element_layer_case, (element_layeri, data), modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

def _complex_shell_stress(result_name: str,
                          iresult: int,
                          results: dict[int, Function],
                          domains_df: pd.DataFrame,
                          group: Table,
                          index: Table,
                          version: int,
                          ids: np.ndarray,
                          model: OP2,
                          subcases: Optional[list[int]]=None) -> int:
    if result_name in {'stress.ctria3_stress', 'stress.ctria6_stress', 'stress.ctriar_stress',
                       'stress.cquad4_stress', 'stress.cquad8_stress', 'stress.cquadr_stress'}:
        class_obj = ComplexPlateStressArray
        table_name = 'OES1'
    elif result_name in {'strain.ctria3_strain', 'strain.ctria6_strain', 'strain.ctriar_strain',
                         'strain.cquad4_strain', 'strain.cquad8_strain', 'strain.cquadr_strain'}:
        class_obj = ComplexPlateStrainArray
        table_name = 'OSTR1'
    else:  # pragma: no cover
        raise RuntimeError(result_name)

    element_name, stress_strain = get_element_name_from_result_name(result_name)
    #is_strain = ('STRAIN' == stress_strain)

    basename = result_name + ' (complex)'
    # TODO: check real/imaginary or magnitude/phase
    #'ID', 'X', 'Y', 'Z', 'RX', 'RY', 'RZ', 'DOMAIN_ID',
    #'DOMAIN_ID', 'POSITION', 'LENGTH'

    # CTRIA3_CPLX / CQUAD4_CPLX???
    # dtype=[('EID', '<i8'), ('FD1', '<f8'), ('X1R', '<f8'), ('X1I', '<f8'), ('Y1R', '<f8'), ('Y1I', '<f8'), ('TXY1R', '<f8'), ('TXY1I', '<f8'),
    #                        ('FD2', '<f8'), ('X2R', '<f8'), ('X2I', '<f8'), ('Y2R', '<f8'), ('Y2I', '<f8'), ('TXY2R', '<f8'), ('TXY2I', '<f8'), ('DOMAIN_ID', '<i8')])
    #
    assert version == 0, version
    EID = group['EID']
    nelements = len(EID)
    nlength = index['LENGTH'].sum()
    #nueid = len(np.unique(EID))

    #element_node = np.zeros((nelements, 2), dtype=EID.dtype)
    #element_node[:, 0] = EID

    #names = group.dtype.names
    X1 = real_imag_to_complex(group['X1R'], group['X1I'])
    Y1 = real_imag_to_complex(group['Y1R'], group['Y1I'])
    TXY1 = real_imag_to_complex(group['TXY1R'], group['TXY1I'])

    X2 = real_imag_to_complex(group['X2R'], group['X2I'])
    Y2 = real_imag_to_complex(group['Y2R'], group['Y2I'])
    TXY2 = real_imag_to_complex(group['TXY2R'], group['TXY2I'])

    if X1.ndim == 1:
        nnodes_per_element = 1
    else:
        nnodes_per_element = X1.shape[1]
    #element_node = element_node.reshape(nelements, nnodes_per_element, 2)

    nlayers_half = nelements * nnodes_per_element
    nlayers = nlayers_half * 2


    #FIBER = np.hstack([
        #group['FD1'].reshape(nlayers_half, 1),
        #group['FD2'].reshape(nlayers_half, 1),
    #]).reshape(nlayers, 1)
    if element_name == 'CTRIA3':
        nnodes = 1
        element_node = np.zeros((nlayers, 2), dtype=EID.dtype)
        element_node[:, 0] = np.repeat(EID, 2)

        #nfiber_group = len(group['FD1'])
        FIBER = np.hstack([
            group['FD1'].reshape(nlayers_half, 1),
            group['FD2'].reshape(nlayers_half, 1),
        ])
        DATA = np.hstack([
            X1.reshape(nlayers_half, 1),
            Y1.reshape(nlayers_half, 1),
            TXY1.reshape(nlayers_half, 1),
            X2.reshape(nlayers_half, 1),
            Y2.reshape(nlayers_half, 1),
            TXY2.reshape(nlayers_half, 1),
        ])# .reshape(nlayers, 3)
    else:
        nnodes = group['GRID'].shape[1]
        # ('EID', 'TERM', 'GRID',
        #  'FD1', 'X1R', 'X1I', 'Y1R', 'Y1I', 'TXY1R', 'TXY1I',
        #  'FD2', 'X2R', 'X2I', 'Y2R', 'Y2I', 'TXY2R', 'TXY2I', 'DOMAIN_ID')
        element_node = np.full((nlayers, 2), -1, dtype=EID.dtype)
        element_node[:, 0] = np.repeat(EID, 2*nnodes)

        ## TODO: element_node seems very wrong...why are there no zeros in it...
        ## for a CQUAD8 with 5 times...where is the 0?  why is the 7 not 0?
        ## array([
        ## [ 7,  4, 15, 61, 60],
        ## [ 7,  4, 15, 61, 60],
        ## [ 7,  4, 15, 61, 60],
        ## [ 7,  4, 15, 61, 60],
        ## [ 7,  4, 15, 61, 60]], dtype=int64)

        grid = group['GRID']
        grid[:, 0] = 0  # why is the first column not 0???
        #element_node[:, 1] = np.repeat([grid.ravel(), grid.ravel()])  #old
        element_node[:, 1] = np.repeat(grid.ravel(), 2)  #old

        #grid = np.hstack([
            #np.zeros(nelements, 1),
            #group['GRID'],
        #])
        #element_node[:, 1] = np.vstack([grid, grid])

        # 2 layers
        # 2 columns (eid, nid)
        element_node = element_node.reshape((nelements, 4*nnodes))
        FIBER = np.stack([
            group['FD1'],
            group['FD2'],
        ], axis=2)
        DATA = np.stack([
            X1, Y1, TXY1,
            X2, Y2, TXY2,
        ], axis=2)
    assert FIBER.shape[0] == nlength, f'fiber.shape={FIBER.shape}; nlength={nlength}'
    element_node = element_node.reshape(nelements, nnodes*2, 2)
    nresults = 3

    assert DATA.shape[0] == nlength, f'DATA.shape={DATA.shape}; nlength={nlength}'
    mode, eigr, eigi, data_by_group = _get_data_by_group_fiber_element(
        basename, domains_df, index,
        element_node, FIBER, DATA)

    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, group in data_analysis.items():
            #element = []
            datas = []
            fibers = []
            idomain = []
            nelement = []
            ntimes = len(group)
            for itime, (idomaini, element_nodei, fiberi, datai) in group.items():
                idomain.append(idomaini)
                nelementi = element_nodei.shape[0]
                nnodei = element_nodei.shape[1]
                nelement.append(nelementi)
                fibers.append(fiberi.flatten())
                datas.append(datai)
            assert max(nelement) == min(nelement)
            element_nodei = element_nodei.reshape(nelementi*nnodei, 2)
            assert element_nodei[0, 0] == element_nodei[1, 0]
            assert element_nodei[0, 1] == element_nodei[1, 1]

            #data = data.reshape(ntimes, 2*nelementi, 8) # real
            data = np.stack(datas, axis=0)
            if element_name == 'CTRIA3':
                ntimes_, nlayers_per_element_over_2, nresults_times_2 = data.shape
                nlayers_ = nlayers_per_element_over_2 * 2
            else:
                ntimes_, nelements_, nlayers_per_element_over_2, nresults_times_2 = data.shape
                nlayers_ = nelements_ * nlayers_per_element_over_2 * 2
            data = data.reshape((ntimes, nlayers_, nresults))
            assert data.ndim == 3, f'data.shape={data.shape}'

            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)

            fiber = fibers[0]
            #nelements = len(elementi)
            nfiber = len(fiber)
            assert data.shape == (ntimes, nfiber, 3), data.shape

            #nelements_, nlayers_, two_ = element_nodei.shape
            #element_nodei = element_nodei.reshape(nelements_*nlayers_, 2)
            if nnodes == 5 and element_name == 'CQUAD4':
                element_name_use = 'CQUAD4-144'
            else:
                element_name_use = element_name
            if is_freq:
                freq = freq_data
                disp = class_obj.add_freq_case(
                    table_name, element_name_use,
                    element_nodei, fiber, data, isubcase, freq,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                disp = class_obj.add_complex_modes_case(
                    table_name, element_name_use, element_nodei, fiber, data, isubcase,
                    modes, eigrs, eigis,
                    is_sort1=True, is_random=False, is_msc=True,
                    random_code=0, title='', subtitle='', label='')
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult

_EXTRA_ELEMENT_TYPES = {
    'CQUAD4-144': 144,
    'CQUAD144': 144,
    'CQUAD4': 33,
    'CQUAD8': 64,
    'CQUADR': 82,
    'CTRIA3': 74,
    'CTRIA6': 75,
    'CTRIAR': 70,
    'CBAR-34': 34,
    'CBAR': 34,
    'CBEAM': 2,
    'CHEXA': 67,
    'CPENTA': 68,
    'CTETRA': 39,
    'CHBDYE': 107,
    'CSHEAR': 4,
    'CVISC': 24,
}


def _set_stress_strain_bits(data_code: dict, is_strain: bool) -> None:
    if is_strain:
        data_code['s_code'] = 10
        data_code['stress_bits'] = [0, 1, 0, 1, 0]
    else:
        data_code['s_code'] = 0
        data_code['stress_bits'] = [0, 0, 0, 0, 0]


def _set_element_type(data_code: dict, element_name: str) -> None:
    if data_code.get('element_type') is None:
        ename = element_name.upper()
        etype = ELEMENT_NAME_TO_ELEMENT_TYPE.get(ename, _EXTRA_ELEMENT_TYPES.get(ename))
        if etype is not None:
            data_code['element_type'] = etype


def _store_result(model: OP2, result_name: str, isubcase: int,
                  analysis_code: int, data_analysis: dict, disp) -> None:
    key = get_subcase_key(isubcase, analysis_code, data_analysis)
    if key not in model.subcase_key[isubcase]:
        model.subcase_key[isubcase].append(key)
    model.get_result(result_name)[key] = disp


def _set_element_layer_case(cls, data_code, is_sort1: bool, isubcase: int,
                            element_layer: np.ndarray, data: np.ndarray, times: np.ndarray):
    ntimes, ntotal = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element_layer = element_layer
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = ntotal
    obj.nelements = ntotal
    obj._times = times
    return obj


def _set_element_node_case(cls, data_code, is_sort1: bool, isubcase: int,
                           element_node: np.ndarray, data: np.ndarray, times: np.ndarray):
    ntimes, ntotal = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element_node = element_node
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = ntotal
    obj.nelements = ntotal
    obj._times = times
    return obj


def _set_complex_plate2_force_case(cls, data_code, is_sort1: bool, isubcase: int,
                                   element: np.ndarray, element_node: np.ndarray,
                                   data: np.ndarray, times: np.ndarray):
    ntimes, ntotal = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element = element
    obj.element_node = element_node
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = ntotal
    obj.nelements = len(element)
    obj._times = times
    return obj


def _set_complex_beam_case(cls, data_code, is_sort1: bool, isubcase: int,
                           element_node: np.ndarray, xxb: np.ndarray,
                           data: np.ndarray, times: np.ndarray):
    ntimes, nelement_nnodes = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.nnodes = 11
    obj.element = element_node[:, 0]
    obj.xxb = xxb
    obj.sd = xxb
    obj.element_node = element_node
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = nelement_nnodes
    obj.nelements = len(np.unique(element_node[:, 0]))
    obj._times = times
    return obj


def _set_complex_solid_case(cls, data_code, is_sort1: bool, isubcase: int,
                            element_node: np.ndarray, element_cid: np.ndarray,
                            data: np.ndarray, times: np.ndarray):
    ntimes, ntotal = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element_node = element_node
    obj.element_cid = element_cid
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = ntotal
    obj.nelements = len(element_cid)
    obj._times = times
    return obj


def _set_chbdy_case(cls, data_code, is_sort1: bool, isubcase: int,
                    element: np.ndarray, element_data_type: np.ndarray,
                    data: np.ndarray, times: np.ndarray):
    ntimes, ntotal = data.shape[:2]
    dt = times[0]
    obj = cls(data_code, is_sort1, isubcase, dt)
    obj.element = element
    obj.element_data_type = element_data_type
    obj.data = data
    obj.ntimes = ntimes
    obj.ntotal = ntotal
    obj.nelements = ntotal
    obj._times = times
    return obj


def _real_shell_force(result_name: str,
                      group_name: str,
                      iresult: int,
                      results: dict[int, Function],
                      domains_df: pd.DataFrame,
                      group: Table,
                      index: Table,
                      version: int,
                      ids: np.ndarray,
                      model: OP2,
                      subcases: Optional[list[int]]=None) -> int:
    assert version == 0, version
    element_name, _ = get_element_name_from_result_name(result_name)
    table_name = 'OEF1'
    basename = result_name + ' (real)'
    EID = group['EID']
    nelements = len(EID)
    is_bilinear = 'GRID' in group.dtype.names

    if not is_bilinear:
        class_obj = RealPlateForceArray
        DATA = np.stack([
            group['MX'], group['MY'], group['MXY'],
            group['BMX'], group['BMY'], group['BMXY'],
            group['TX'], group['TY'],
        ], axis=1)
        mode, eigr, eigi, data_by_group = _get_data_by_group_element(
            basename, domains_df, index, EID, DATA)
        for isubcase, data_analysis in sorted(data_by_group.items()):
            for analysis_code, grp in data_analysis.items():
                datas, idomain, nelement = [], [], []
                for itime, (idomaini, elementi, datai) in grp.items():
                    idomain.append(idomaini)
                    nelement.append(len(elementi))
                    datas.append(datai)
                assert max(nelement) == min(nelement)
                (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
                 static_data, modes_data, freq_data, buckling_data,
                 transient_data, complex_modes) = get_analysis_code_times(
                    analysis_code, mode, eigr, eigi, idomain)
                data = np.stack(datas, axis=0)
                if is_static:
                    disp = class_obj.add_static_case(
                        table_name, element_name, elementi, data, isubcase,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                elif is_transient:
                    disp = class_obj.add_transient_case(
                        table_name, element_name, elementi, data, isubcase, transient_data,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                elif is_modes:
                    modes, eigenvalues, freqs = modes_data
                    disp = class_obj.add_modal_case(
                        table_name, element_name, elementi, data, isubcase,
                        modes, eigenvalues, freqs,
                        is_sort1=True, is_random=False, is_msc=True,
                        random_code=0, title='', subtitle='', label='')
                elif is_post_buckling:
                    modes, eigrs, eigis = buckling_data
                    data_code = oef_real_data_code(
                        table_name, element_name, 9,
                        is_sort1=True, is_random=False, random_code=0,
                        title='', subtitle='', label='', is_msc=True)
                    _set_element_type(data_code, element_name)
                    disp = set_post_buckling_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), modes, eigrs, eigis)
                else:  # pragma: no cover
                    raise NotImplementedError(analysis_code)
                _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
        return iresult

    class_obj = RealPlateBilinearForceArray
    grid = group['GRID'].copy()
    grid[:, 0] = 0
    nnodes = grid.shape[1]
    en = np.zeros((nelements, nnodes, 2), dtype=EID.dtype)
    en[:, :, 0] = EID[:, np.newaxis]
    en[:, :, 1] = grid
    DATA = np.stack([
        group['MX'], group['MY'], group['MXY'],
        group['BMX'], group['BMY'], group['BMXY'],
        group['TX'], group['TY'],
    ], axis=2)  # (nelements, nnodes, 8)
    elem_name_use = 'CQUAD4-144' if (nnodes == 5 and element_name == 'CQUAD4') else element_name
    num_wide = 2 + 9 * nnodes

    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index, en, DATA)
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            datas, idomain, nelement = [], [], []
            for itime, (idomaini, eni, datai) in grp.items():
                idomain.append(idomaini)
                nelement.append(len(eni))
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            ntimes = len(datas)
            nelem_i = len(eni)
            element_nodei = eni.reshape(nelem_i * nnodes, 2)
            data = np.stack(datas, axis=0).reshape(ntimes, nelem_i * nnodes, 8)
            data_code = oef_real_data_code(
                table_name, elem_name_use, num_wide,
                is_sort1=True, is_random=False, random_code=0,
                title='', subtitle='', label='', is_msc=True)
            _set_element_type(data_code, elem_name_use)
            if is_static:
                disp = set_static_case(
                    class_obj, True, isubcase, data_code,
                    _set_element_node_case, (element_nodei, data))
            elif is_transient:
                disp = set_transient_case(
                    class_obj, True, isubcase, data_code,
                    _set_element_node_case, (element_nodei, data), transient_data)
            elif is_modes:
                modes, eigenvalues, freqs = modes_data
                disp = set_modal_case(
                    class_obj, True, isubcase, data_code,
                    _set_element_node_case, (element_nodei, data), modes, eigenvalues, freqs)
            elif is_post_buckling:
                modes, eigrs, eigis = buckling_data
                disp = set_post_buckling_case(
                    class_obj, True, isubcase, data_code,
                    _set_element_node_case, (element_nodei, data), modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult


def _complex_shell_force(result_name: str,
                         group_name: str,
                         iresult: int,
                         results: dict[int, Function],
                         domains_df: pd.DataFrame,
                         group: Table,
                         index: Table,
                         version: int,
                         ids: np.ndarray,
                         model: OP2,
                         subcases: Optional[list[int]]=None) -> int:
    assert version == 0, version
    element_name, _ = get_element_name_from_result_name(result_name)
    table_name = 'OEF1'
    basename = result_name + ' (complex)'
    EID = group['EID']
    nelements = len(EID)
    is_bilinear = 'GRID' in group.dtype.names

    MX = real_imag_to_complex(group['MXR'], group['MXI'])
    MY = real_imag_to_complex(group['MYR'], group['MYI'])
    MXY = real_imag_to_complex(group['MXYR'], group['MXYI'])
    BMX = real_imag_to_complex(group['BMXR'], group['BMXI'])
    BMY = real_imag_to_complex(group['BMYR'], group['BMYI'])
    BMXY = real_imag_to_complex(group['BMXYR'], group['BMXYI'])
    TX = real_imag_to_complex(group['TXR'], group['TXI'])
    TY = real_imag_to_complex(group['TYR'], group['TYI'])

    if not is_bilinear:
        class_obj = ComplexPlateForceArray
        DATA = np.stack([MX, MY, MXY, BMX, BMY, BMXY, TX, TY], axis=1)
        mode, eigr, eigi, data_by_group = _get_data_by_group_element(
            basename, domains_df, index, EID, DATA)
        for isubcase, data_analysis in sorted(data_by_group.items()):
            for analysis_code, grp in data_analysis.items():
                datas, idomain, nelement = [], [], []
                for itime, (idomaini, elementi, datai) in grp.items():
                    idomain.append(idomaini)
                    nelement.append(len(elementi))
                    datas.append(datai)
                assert max(nelement) == min(nelement)
                (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
                 static_data, modes_data, freq_data, buckling_data,
                 transient_data, complex_modes) = get_analysis_code_times(
                    analysis_code, mode, eigr, eigi, idomain)
                data = np.stack(datas, axis=0)
                data_code = oef_complex_data_code(
                    table_name, element_name, 17,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_element_type(data_code, element_name)
                if is_freq:
                    disp = set_freq_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), freq_data)
                elif is_complex_modes:
                    modes, eigrs, eigis = complex_modes
                    disp = set_complex_modes_case(
                        class_obj, True, isubcase, data_code,
                        set_element_case, (elementi, data), modes, eigrs, eigis)
                else:  # pragma: no cover
                    raise NotImplementedError(analysis_code)
                _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
        return iresult

    class_obj = ComplexPlate2ForceArray
    grid = group['GRID'].copy()
    grid[:, 0] = 0
    nnodes = grid.shape[1]
    en = np.zeros((nelements, nnodes, 2), dtype=EID.dtype)
    en[:, :, 0] = EID[:, np.newaxis]
    en[:, :, 1] = grid
    DATA = np.stack([MX, MY, MXY, BMX, BMY, BMXY, TX, TY], axis=2)  # (nelements, nnodes, 8)
    elem_name_use = 'CQUAD4-144' if (nnodes == 5 and element_name == 'CQUAD4') else element_name
    num_wide = 2 + 17 * nnodes

    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index, en, DATA)
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            datas, idomain, nelement = [], [], []
            for itime, (idomaini, eni, datai) in grp.items():
                idomain.append(idomaini)
                nelement.append(len(eni))
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            ntimes = len(datas)
            nelem_i = len(eni)
            element_i = eni[:, 0, 0]
            element_nodei = eni.reshape(nelem_i * nnodes, 2)
            data = np.stack(datas, axis=0).reshape(ntimes, nelem_i * nnodes, 8)
            data_code = oef_complex_data_code(
                table_name, elem_name_use, num_wide,
                is_sort1=True, is_random=False, random_code=0,
                title='', subtitle='', label='', is_msc=True)
            _set_element_type(data_code, elem_name_use)
            if is_freq:
                disp = set_freq_case(
                    class_obj, True, isubcase, data_code,
                    _set_complex_plate2_force_case, (element_i, element_nodei, data), freq_data)
            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                disp = set_complex_modes_case(
                    class_obj, True, isubcase, data_code,
                    _set_complex_plate2_force_case, (element_i, element_nodei, data),
                    modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult


def _complex_bar_element(result_name: str,
                         iresult: int,
                         results: dict[int, Function],
                         domains_df: pd.DataFrame,
                         group: Table,
                         index: Table,
                         version: int,
                         ids: np.ndarray,
                         model: OP2,
                         subcases: Optional[list[int]]=None) -> int:
    assert version == 0, version
    element_name, stress_strain = get_element_name_from_result_name(result_name)
    is_force = (stress_strain == 'FORCE')
    is_strain = (stress_strain == 'STRAIN')
    EID = group['EID']
    nelements = len(EID)
    basename = result_name + ' (complex)'

    if is_force:
        class_obj = ComplexCBarForceArray
        table_name = 'OEF1'
        num_wide = 17
        DATA = hstack_shape(
            nelements,
            real_imag_to_complex(group['BM1AR'], group['BM1AI']),
            real_imag_to_complex(group['BM2AR'], group['BM2AI']),
            real_imag_to_complex(group['BM1BR'], group['BM1BI']),
            real_imag_to_complex(group['BM2BR'], group['BM2BI']),
            real_imag_to_complex(group['TS1R'], group['TS1I']),
            real_imag_to_complex(group['TS2R'], group['TS2I']),
            real_imag_to_complex(group['AFR'], group['AFI']),
            real_imag_to_complex(group['TRQR'], group['TRQI']),
        )
    else:
        class_obj = ComplexBarStrainArray if is_strain else ComplexBarStressArray
        table_name = 'OSTR1' if is_strain else 'OES1'
        num_wide = 19
        DATA = hstack_shape(
            nelements,
            real_imag_to_complex(group['X1AR'], group['X1AI']),
            real_imag_to_complex(group['X2AR'], group['X2AI']),
            real_imag_to_complex(group['X3AR'], group['X3AI']),
            real_imag_to_complex(group['X4AR'], group['X4AI']),
            real_imag_to_complex(group['AXR'], group['AXI']),
            real_imag_to_complex(group['X1BR'], group['X1BI']),
            real_imag_to_complex(group['X2BR'], group['X2BI']),
            real_imag_to_complex(group['X3BR'], group['X3BI']),
            real_imag_to_complex(group['X4BR'], group['X4BI']),
        )

    mode, eigr, eigi, data_by_group = _get_data_by_group_element(
        basename, domains_df, index, EID, DATA)
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            datas, idomain, nelement = [], [], []
            for itime, (idomaini, elementi, datai) in grp.items():
                idomain.append(idomaini)
                nelement.append(len(elementi))
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            data = np.stack(datas, axis=0)
            if is_force:
                data_code = oef_complex_data_code(
                    table_name, 'CBAR-34', num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
            else:
                data_code = oes_complex_data_code(
                    table_name, 'CBAR-34', num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_stress_strain_bits(data_code, is_strain)
            _set_element_type(data_code, 'CBAR-34')
            if is_freq:
                disp = set_freq_case(
                    class_obj, True, isubcase, data_code,
                    set_element_case, (elementi, data), freq_data)
            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                disp = set_complex_modes_case(
                    class_obj, True, isubcase, data_code,
                    set_element_case, (elementi, data), modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult


def _complex_beam_element(result_name: str,
                          iresult: int,
                          results: dict[int, Function],
                          domains_df: pd.DataFrame,
                          group: Table,
                          index: Table,
                          version: int,
                          ids: np.ndarray,
                          model: OP2,
                          subcases: Optional[list[int]]=None) -> int:
    assert version == 0, version
    element_name, stress_strain = get_element_name_from_result_name(result_name)
    is_force = (stress_strain == 'FORCE')
    is_strain = (stress_strain == 'STRAIN')
    EID = group['EID']
    GRID = group['GRID']
    SD = group['SD']
    nelements, nstations = GRID.shape
    basename = result_name + ' (complex)'

    en = np.zeros((nelements, nstations, 2), dtype=EID.dtype)
    en[:, :, 0] = EID[:, np.newaxis]
    en[:, :, 1] = GRID

    if is_force:
        class_obj = ComplexCBeamForceArray
        table_name = 'OEF1'
        num_wide = 177
        DATA = np.stack([
            SD.astype(np.complex128),
            real_imag_to_complex(group['BM1R'], group['BM1I']),
            real_imag_to_complex(group['BM2R'], group['BM2I']),
            real_imag_to_complex(group['TS1R'], group['TS1I']),
            real_imag_to_complex(group['TS2R'], group['TS2I']),
            real_imag_to_complex(group['AFR'], group['AFI']),
            real_imag_to_complex(group['TTRQR'], group['TTRQI']),
            real_imag_to_complex(group['WTRQR'], group['WTRQI']),
        ], axis=2)  # (nelements, nstations, 8)
    else:
        class_obj = ComplexBeamStrainArray if is_strain else ComplexBeamStressArray
        table_name = 'OSTR1' if is_strain else 'OES1'
        num_wide = 111
        DATA = np.stack([
            real_imag_to_complex(group['XCR'], group['XCI']),
            real_imag_to_complex(group['XDR'], group['XDI']),
            real_imag_to_complex(group['XER'], group['XEI']),
            real_imag_to_complex(group['XFR'], group['XFI']),
        ], axis=2)  # (nelements, nstations, 4)

    mode, eigr, eigi, data_by_group = _get_data_by_group_fiber_element(
        basename, domains_df, index, en, SD, DATA)
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            datas, idomain, nelement = [], [], []
            for itime, (idomaini, eni, sdi, datai) in grp.items():
                idomain.append(idomaini)
                nelement.append(len(eni))
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            ntimes = len(datas)
            nelem_i = len(eni)
            # Keep only active stations (where grid > 0 or first/last station)
            grid_flat = eni[:, :, 1].ravel()
            sd_flat = sdi.ravel()
            en_flat = eni.reshape(nelem_i * nstations, 2)
            active = (grid_flat > 0) | (sd_flat > 0.0)
            if not np.any(active):
                active = np.ones(len(grid_flat), dtype=bool)
            element_nodei = en_flat[active]
            xxbi = sd_flat[active]
            nactive = len(element_nodei)
            nres = DATA.shape[2]
            data = np.stack(datas, axis=0).reshape(ntimes, nelem_i * nstations, nres)[:, active, :]
            assert data.shape == (ntimes, nactive, nres), data.shape
            if is_force:
                data_code = oef_complex_data_code(
                    table_name, 'CBEAM', num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
            else:
                data_code = oes_complex_data_code(
                    table_name, 'CBEAM', num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_stress_strain_bits(data_code, is_strain)
            _set_element_type(data_code, 'CBEAM')
            if is_freq:
                disp = set_freq_case(
                    class_obj, True, isubcase, data_code,
                    _set_complex_beam_case, (element_nodei, xxbi, data), freq_data)
            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                disp = set_complex_modes_case(
                    class_obj, True, isubcase, data_code,
                    _set_complex_beam_case, (element_nodei, xxbi, data),
                    modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult


def _complex_solid_element(result_name: str,
                           iresult: int,
                           results: dict[int, Function],
                           domains_df: pd.DataFrame,
                           group: Table,
                           index: Table,
                           version: int,
                           ids: np.ndarray,
                           model: OP2,
                           subcases: Optional[list[int]]=None) -> int:
    assert version == 0, version
    element_name, stress_strain = get_element_name_from_result_name(result_name)
    is_strain = (stress_strain == 'STRAIN')
    class_obj = ComplexSolidStrainArray if is_strain else ComplexSolidStressArray
    table_name = 'OSTR1' if is_strain else 'OES1'
    basename = result_name + ' (complex)'

    EID = group['EID']
    CID = group['CID']
    GRID = group['GRID']
    nelements, nnodes = GRID.shape
    element_cid = np.column_stack([EID, CID])

    en = np.zeros((nelements, nnodes, 2), dtype=EID.dtype)
    en[:, :, 0] = EID[:, np.newaxis]
    en[:, :, 1] = GRID

    DATA = np.stack([
        real_imag_to_complex(group['XR'], group['XI']),
        real_imag_to_complex(group['YR'], group['YI']),
        real_imag_to_complex(group['ZR'], group['ZI']),
        real_imag_to_complex(group['TXYR'], group['TXYI']),
        real_imag_to_complex(group['TYZR'], group['TYZI']),
        real_imag_to_complex(group['TZXR'], group['TZXI']),
    ], axis=2)  # (nelements, nnodes, 6)
    num_wide = 4 + 13 * nnodes

    mode, eigr, eigi, data_by_group = _get_data_by_group_fiber_element(
        basename, domains_df, index, en, element_cid, DATA)
    for isubcase, data_analysis in sorted(data_by_group.items()):
        for analysis_code, grp in data_analysis.items():
            datas, idomain, nelement = [], [], []
            for itime, (idomaini, eni, cidi, datai) in grp.items():
                idomain.append(idomaini)
                nelement.append(len(eni))
                datas.append(datai)
            assert max(nelement) == min(nelement)
            (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
             static_data, modes_data, freq_data, buckling_data,
             transient_data, complex_modes) = get_analysis_code_times(
                analysis_code, mode, eigr, eigi, idomain)
            ntimes = len(datas)
            nelem_i = len(eni)
            element_nodei = eni.reshape(nelem_i * nnodes, 2)
            data = np.stack(datas, axis=0).reshape(ntimes, nelem_i * nnodes, 6)
            data_code = oes_complex_data_code(
                table_name, element_name, num_wide,
                is_sort1=True, is_random=False, random_code=0,
                title='', subtitle='', label='', is_msc=True)
            _set_stress_strain_bits(data_code, is_strain)
            _set_element_type(data_code, element_name)
            if is_freq:
                disp = set_freq_case(
                    class_obj, True, isubcase, data_code,
                    _set_complex_solid_case, (element_nodei, cidi, data), freq_data)
            elif is_complex_modes:
                modes, eigrs, eigis = complex_modes
                disp = set_complex_modes_case(
                    class_obj, True, isubcase, data_code,
                    _set_complex_solid_case, (element_nodei, cidi, data),
                    modes, eigrs, eigis)
            else:  # pragma: no cover
                raise NotImplementedError(analysis_code)
            _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
    return iresult


def _thermal_element_force(name: str,
                           iresult: int,
                           results: dict[int, Function],
                           domains_df: pd.DataFrame,
                           group: Table,
                           index: Table,
                           version: int,
                           ids: np.ndarray,
                           model: OP2,
                           subcases: Optional[list[int]]=None) -> int:
    assert version == 0, version
    EID = group['EID']
    nelements = len(EID)
    table_name = 'OEF1'

    if name == 'HBDYE':
        result_name = 'thermal_load.chbdye_thermal_load'
        class_obj = RealChbdyHeatFluxArray
        element_name = 'CHBDYE'
        num_wide = 8
        DATA = hstack_shape(
            nelements,
            group['FAPPLIED'], group['FREECONV'], group['FORCECON'],
            group['FRAD'], group['FTOTAL'],
        )
        mode, eigr, eigi, data_by_group = _get_data_by_group_element(
            result_name, domains_df, index, EID, DATA)
        for isubcase, data_analysis in sorted(data_by_group.items()):
            for analysis_code, grp in data_analysis.items():
                datas, idomain, nelement = [], [], []
                for itime, (idomaini, elementi, datai) in grp.items():
                    idomain.append(idomaini)
                    nelement.append(len(elementi))
                    datas.append(datai)
                assert max(nelement) == min(nelement)
                (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
                 static_data, modes_data, freq_data, buckling_data,
                 transient_data, complex_modes) = get_analysis_code_times(
                    analysis_code, mode, eigr, eigi, idomain)
                data = np.stack(datas, axis=0)
                element_data_type = np.full(len(elementi), 'AREA4   ', dtype='<U8')
                data_code = oef_real_data_code(
                    table_name, element_name, num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_element_type(data_code, element_name)
                data_code['thermal'] = 1
                if is_static:
                    disp = set_static_case(
                        class_obj, True, isubcase, data_code,
                        _set_chbdy_case, (elementi, element_data_type, data))
                elif is_transient:
                    disp = set_transient_case(
                        class_obj, True, isubcase, data_code,
                        _set_chbdy_case, (elementi, element_data_type, data), transient_data)
                else:  # pragma: no cover
                    raise NotImplementedError(analysis_code)
                _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
        return iresult

    elif name == 'GRAD_FLUX':
        # Determine element type from model if available (default CHEXA)
        element_name = 'CHEXA'
        if hasattr(model, 'chexa') and len(model.chexa):
            element_name = 'CHEXA'
        elif hasattr(model, 'cpenta') and len(model.cpenta):
            element_name = 'CPENTA'
        elif hasattr(model, 'ctetra') and len(model.ctetra):
            element_name = 'CTETRA'
        elif hasattr(model, 'cquad4') and len(model.cquad4):
            element_name = 'CQUAD4'
        elif hasattr(model, 'ctria3') and len(model.ctria3):
            element_name = 'CTRIA3'
        result_name = f'thermal_load.{element_name.lower()}_thermal_load'
        class_obj = RealHeatFlux_2D_3DArray
        num_wide = 10
        DATA = hstack_shape(
            nelements,
            group['XGRAD'], group['YGRAD'], group['ZGRAD'],
            group['XFLUX'], group['YFLUX'], group['ZFLUX'],
        )
        mode, eigr, eigi, data_by_group = _get_data_by_group_element(
            result_name, domains_df, index, EID, DATA)
        for isubcase, data_analysis in sorted(data_by_group.items()):
            for analysis_code, grp in data_analysis.items():
                datas, idomain, nelement = [], [], []
                for itime, (idomaini, elementi, datai) in grp.items():
                    idomain.append(idomaini)
                    nelement.append(len(elementi))
                    datas.append(datai)
                assert max(nelement) == min(nelement)
                (is_static, is_modes, is_freq, is_post_buckling, is_transient, is_complex_modes,
                 static_data, modes_data, freq_data, buckling_data,
                 transient_data, complex_modes) = get_analysis_code_times(
                    analysis_code, mode, eigr, eigi, idomain)
                data = np.stack(datas, axis=0)
                element_data_type = np.full(len(elementi), f'{element_name:<8s}', dtype='<U8')
                data_code = oef_real_data_code(
                    table_name, element_name, num_wide,
                    is_sort1=True, is_random=False, random_code=0,
                    title='', subtitle='', label='', is_msc=True)
                _set_element_type(data_code, element_name)
                data_code['thermal'] = 1
                if is_static:
                    disp = set_static_case(
                        class_obj, True, isubcase, data_code,
                        _set_chbdy_case, (elementi, element_data_type, data))
                elif is_transient:
                    disp = set_transient_case(
                        class_obj, True, isubcase, data_code,
                        _set_chbdy_case, (elementi, element_data_type, data), transient_data)
                else:  # pragma: no cover
                    raise NotImplementedError(analysis_code)
                _store_result(model, result_name, isubcase, analysis_code, data_analysis, disp)
        return iresult
    else:  # pragma: no cover
        raise NotImplementedError(name)


def _get_data_by_group_element(basename: str,
                               domains_df: pd.Dataframe,
                               index: Group,
                               EID: np.ndarray,
                               DATA: np.ndarray) -> tuple[
                                   pd.Series, pd.Series, pd.Series,
                                   dict[int,
                                        dict[int,
                                             dict[int,
                                                  tuple[int, np.ndarray, np.ndarray]]]]]:
    INDEX_DOMAIN = index['DOMAIN_ID']
    INDEX_POSITION = index['POSITION']
    INDEX_LENGTH = index['LENGTH']

    data_by_group: dict[int, dict[int, dict[int, Any]]] = {}
    grouped_df = break_domain_by_case(domains_df, INDEX_DOMAIN)
    for grouped_dfi in grouped_df:
        no_domain, idomain, dfi = get_idomain(grouped_dfi, INDEX_DOMAIN)
        if no_domain:
            continue

        position = INDEX_POSITION[idomain]
        length = INDEX_LENGTH[idomain]
        subcase = dfi['SUBCASE']
        analysis_code = dfi['ANALYSIS']

        step = dfi['STEP'].values[0]
        design_cycle = dfi['DESIGN_CYCLE'].values[0]
        random = dfi['RANDOM'].values[0]
        se = dfi['SE'].values[0]
        afpm = dfi['AFPM'].values[0]
        trmc = dfi['TRMC'].values[0]
        inst = dfi['INSTANCE'].values[0]
        module = dfi['MODULE'].values[0]
        assert step in [0, 1], step
        assert design_cycle == 0, design_cycle
        assert random == 0, random
        assert se == 0, se
        assert afpm == 0, afpm
        assert trmc == 0, trmc
        assert inst == 0, inst
        assert module == 0, module

        for itime, subcasei, analysis_codei, df_idx, positioni, lengthi in zip(
                count(), subcase, analysis_code, dfi.index, position, length):
            i0 = positioni
            i1 = positioni + lengthi
            elementi = EID[i0:i1]
            datai = DATA[i0:i1]
            data_by_group.setdefault(subcasei, {}).setdefault(analysis_codei, {})[itime] = (
                df_idx, elementi, datai)
    return domains_df['MODE'], domains_df['TIME_FREQ_EIGR'], domains_df['EIGI'], data_by_group


def get_idomain(grouped_dfi: pd.DataFrame, INDEX_DOMAIN: np.ndarray) -> tuple[bool, np.ndarray, pd.DataFrame]:
    indexi, dfi = grouped_dfi
    DOMAINs = dfi['ID'].values
    in_index = np.isin(DOMAINs, INDEX_DOMAIN)
    if not np.any(in_index):
        return True, np.array([], dtype=np.int64), dfi
    dfi_matched = dfi.loc[in_index]
    matched_domains = dfi_matched['ID'].values
    idx_map = {int(d): i for i, d in enumerate(INDEX_DOMAIN)}
    idomain = np.array([idx_map[int(d)] for d in matched_domains], dtype=np.int64)
    return False, idomain, dfi_matched


def _get_data_by_group_fiber_element(basename: str,
                                     domains_df: pd.Dataframe, index: Group,
                                     EID: np.ndarray,
                                     FIBER: np.ndarray,
                                     DATA: np.ndarray) -> dict[int, dict[int, dict[int, GroupData]]]:
    INDEX_DOMAIN = index['DOMAIN_ID']
    INDEX_POSITION = index['POSITION']
    INDEX_LENGTH = index['LENGTH']
    total_length = INDEX_LENGTH.sum()
    assert len(EID) == total_length, f'{basename} EID.shape={EID.shape} total_length={total_length}'
    assert len(FIBER) == total_length, f'{basename} FIBER.shape={FIBER.shape} total_length={total_length}'
    assert len(DATA) == total_length, f'{basename} DATA.shape={DATA.shape} total_length={total_length}'

    ntotal = 0
    data_by_group: dict[int, dict[int, dict[int, Any]]] = {}
    grouped_df = break_domain_by_case(domains_df, INDEX_DOMAIN)
    for grouped_dfi in grouped_df:
        no_domain, idomain, dfi = get_idomain(grouped_dfi, INDEX_DOMAIN)
        if no_domain:
            continue

        position = INDEX_POSITION[idomain]
        length = INDEX_LENGTH[idomain]
        subcase = dfi['SUBCASE']
        analysis_code = dfi['ANALYSIS']

        step = dfi['STEP'].values[0]
        design_cycle = dfi['DESIGN_CYCLE'].values[0]
        random = dfi['RANDOM'].values[0]
        se = dfi['SE'].values[0]
        afpm = dfi['AFPM'].values[0]
        trmc = dfi['TRMC'].values[0]
        inst = dfi['INSTANCE'].values[0]
        module = dfi['MODULE'].values[0]
        assert step in [0, 1], step
        assert design_cycle == 0, design_cycle
        assert random == 0, random
        assert se == 0, se
        assert afpm == 0, afpm
        assert trmc == 0, trmc
        assert inst == 0, inst
        assert module == 0, module

        for itime, subcasei, analysis_codei, df_idx, positioni, lengthi in zip(
                count(), subcase, analysis_code, dfi.index, position, length):
            i0 = positioni
            i1 = positioni + lengthi
            elementi = EID[i0:i1]
            fiberi = FIBER[i0:i1]
            datai = DATA[i0:i1]
            data_by_group.setdefault(subcasei, {}).setdefault(analysis_codei, {})[itime] = (
                df_idx, elementi, fiberi, datai)
            ntotal += len(elementi)
    assert ntotal == total_length, f'total_length={total_length} ntotal={ntotal}'
    return domains_df['MODE'], domains_df['TIME_FREQ_EIGR'], domains_df['EIGI'], data_by_group

def _preallocate_data_by_group(subcase: pd.Series,
                               analysis_code: int) -> dict[int, dict[int, dict[Any, Any]]]:
    data_by_group = {}
    #data_by_group[subcase][analysis_codei]
    for subcasei in subcase:
        data_by_group[subcasei] = {}
    for subcasei, analysis_codei in zip(subcase, analysis_code):
        data_by_group[subcasei][analysis_codei] = {}
    return data_by_group

def get_element_name_from_result_name(result_name: str) -> tuple[str, str]:
    element_name, stress_strain = result_name.upper().split('_')
    if '.' in element_name:
        element_name = element_name.split('.')[1]
    return element_name, stress_strain
