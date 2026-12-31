import numpy as np
from pyNastran.bdf.bdf import BDF, BDFCard
from pyNastran.bdfv.bdf import BDF as BDFv
from pyNastran.utils import object_attributes, object_methods
from pyNastran.bdf.bdf_interface.utils import (
    to_fields, _get_card_name,
)

OBJ_NAME_DICTS = [
    'elements', 'rigid_elements', 'materials',
    'masses', 'properties_mass',
    'dmig', 'dmi', 'dmij', 'dmik', 'dmiji', 'dti', 'dmiax',

    'caeros', 'paeros', 'trims', 'splines', 'csschds', 'divergs',
    'flutters', 'flfacts', 'gusts',
    'aefacts', 'aelists', 'aeparams',
    'aestats', 'aesurf', 'aesurfs',
    'MATT1', 'MATT2', 'MATT3', 'MATT4', 'MATT5', 'MATT8', 'MATT9', 'MATT11',
    'MATS1', 'MATS3', 'MATS8', 'MATDMG',
    'nlparms', 'nlpcis', 'normals', 'plotels',
    'aecomps',
    'desvars', 'dvprels', 'dvmrels', 'dvtrels',
    'pbusht', 'pdampt', 'pelast',
    'sets',
    # contact
    'bcbodys', 'bconp', 'bcparas', 'bcrparas',
    'bctadds', 'bctparas', 'bctparms', 'bctsets',
    'bgadds', 'bgsets',
    'bfric', 'blseg', 'bolt', 'boltfor', 'boltfrc', 'boltld', 'boltseq', 'bcprop',
    # other
    'ao_element_flags',
    'creep_materials', 'hyperelastic_materials',
    'csuper', 'csupext', 'cyjoin', 'dmncon',
    'epoints', 'points', 'spoints',
    'release', 'rotors', 'rotorgs', 'topvar',
    # thermal
    'tempds', 'thermal_materials', 'convection_properties', 'phbdys',
    'radcavs', 'radmtx', 'radlsts', 'view3ds', 'views',
    # dynamic
    'dareas', 'delays', 'dphases', 'tics',
    # optimization
    'dscreen', 'dvcrels', 'ddvals', 'dlinks', 'uxvec',
    # superelement
    'sebndry', 'sebulk', 'seconct', 'seelt', 'seexcld', 'selabel',
    'seload', 'seloc', 'sempln', 'senqset', 'setree',
    # geometry / fluid
    'elists', 'feedge', 'feface', 'gmcurv', 'gmsurf', 'pset', 'pval',
]
OBJ_NAME_DICT_LISTS = [
    'loads', 'load_combinations',
    'dloads', 'dload_entries',
    'nsmadds', 'nsms',
    'spcs', 'mpcs',
    'spcadds', 'mpcadds',
    'dresps', 'dconstrs',
    'dconadds',
    'aelinks',
    'se_sets', 'se_usets', 'spcoffs',
    'bcs', 'matcid', 'transfer_functions', 'usets', 'dvgrids',
    'nolins', 'mfluids',
]
OBJ_NAME_LISTS = [
    'asets', 'bsets', 'csets', 'omits', 'qsets',
    'se_bsets', 'se_csets', 'se_qsets',
    'se_suport',
    'suport',
    'units',
    'mkaeros',
    'aedw', 'aeforce', 'aepress',
]
OBJ_NAME_SINGLETONS = [
    'modtrak', 'radset', 'cyax', 'seqgp',
]

COMMON_SINGLETON_CARDS = [
    'aero', 'aeros', 'dtable',
    'baror', 'beamor', 'grdset', 'mdlprm', 'doptprm',
]
# acoustic cards that are pyNastran.bdf objects in both BDF and BDFv
# (ACMODL, AMLREG and MICPNT are vectorized in BDFv)
ACOUSTIC_OBJECTS = [
    'acmodpe',  # singletons
    'acplnw', 'panels', 'aloads', 'iplanes',  # dicts
    'acoustic_loads',  # dict of lists
]
COMMON_CARDS = [
    #'mkaeros',
    #-----------------------------------
    'params', #'rotors',
    'tables', 'tables_d', #'tables_h'
    'tables_m',
    'tables_sdamping',
    'methods', 'cMethods',
    'bgparm', 'group',
    'nxstrats', 'tsteps', 'tstepnls',
    'random_tables', 'frequencies', 'dequations',
    'dampings', 'rcrosses',
]
COMMON_LIST_CARDS = [
    'rvdofs',
]
COMMON_KEYS = [
    'superelement_models', 'log',
    'system_command_lines',
    'system_codes',
    'system_dmap',
    'system_assigns',
    'geomcheck',
    'diag',
    'is_restart',
    'executive_control_lines',
    'case_control_deck',
    'punch', 'dumplines',
    'reject_cards', 'reject_lines',
    'active_filenames',
    'model_groups',
    # bool
    'echo', 'debug', 'read_includes',
    # str
    'include_dir',
]

REMOVE_PARAMS = [
    'card_count', 'reject_count',
    'active_filename',
    'allow_duplicate_element_rbe_mass',
    'writer', 'xref_obj', 'zaero', #'zona',
    'is_msc', 'is_mystran', 'is_nx', 'is_optistruct',
    'is_strict_card_parser', 'is_superelements', 'is_zaero',
    'allow_overwrites_set', 'allow_tabs',
    'rsolmap_to_str', 'save_file_structure',
    'use_new_deck_parser', 'values_to_skip',
    'force_echo_off', 'dict_of_vars',
    'cards_to_read', 'replace_includes',
]
#ADD_CARDS = [
#    'suport1',
#]
SKIP_FINAL = [
    'sol', 'sol_iline',

    # parameters
    'type_slot_str',
    'is_long_ids',
    'cards_to_read',
    'coord_ids', 'ncoords',
    'caero_ids', 'ncaeros',
    'element_ids', 'nelements',
    'nastran_format',
    # not in BDFv
    'bdf_filename',
    'case_control_lines',
    'special_cards',
    'include_filenames',
    'use_sparray',
    # ?
    'app',
]
SKIP = [
    'sol_method', 'type_slot_str',
]


def _add_card_to_bdfv(modelv: BDFv, elem) -> None:
    """Adds a single non-vectorized BDF card object to a vectorized BDF."""
    elem_type = elem.type
    if elem_type == 'TIC':
        for nid, comp, u0, v0 in zip(elem.nodes, elem.components, elem.u0, elem.v0):
            modelv.tic.add_card(BDFCard(['TIC', elem.sid, nid, comp, u0, v0]), ifile=0)
        return
    fields = elem.raw_fields()
    if fields and isinstance(fields[0], list):
        field_list = fields
    else:
        field_list = [fields]
    objv = getattr(modelv, elem_type.lower(), None)
    for fieldsi in field_list:
        card = BDFCard(fieldsi)
        if objv is not None and hasattr(objv, 'add_card') and not hasattr(objv, 'add_set_card'):
            objv.add_card(card, ifile=0)
        else:
            modelv.add_card(card, elem_type)

def bdf_to_bdfv(model: BDF,
                clean_parent: bool=True,
                run_geom_check: bool=True) -> BDFv:
    modelv = BDFv(log=model.log)
    log = modelv.log
    for nid, node in model.nodes.items():
        assert node.type == 'GRID', node
        modelv.add_grid(
            nid, node.xyz, cp=node.cp,
            cd=node.cd, ps=node.ps, seid=node.seid)

    for cid, coord in model.coords.items():
        if cid == 0:
            continue
        fields = coord.raw_fields()
        card_name = fields[0]
        card = BDFCard(fields)
        modelv.add_card(card, card_name)

    for monpnt in model.monitor_points:
        if monpnt.type == 'MONPNT1':
            modelv.add_monpnt1(
                monpnt.name, monpnt.label,
                monpnt.axes, monpnt.comp,
                monpnt.xyz,
                cp=monpnt.cp,
                cd=monpnt.cd,
                comment=monpnt.comment)
        else:
            _add_card_to_bdfv(modelv, monpnt)

    assert isinstance(model.suport1, dict), model.suport1
    for sid, suport in model.suport1.items():
        assert not isinstance(suport, list), suport
        card = suport.raw_fields()
        #print(card)
        modelv.add_card(card, 'SUPORT1')

    for pid, prop in model.properties.items():
        prop_type = prop.type
        obj = getattr(modelv, prop_type.lower())
        if prop_type == 'PSHELL':
            modelv.add_pshell(
                pid, mid1=prop.mid1, t=prop.t,
                mid2=prop.mid2, twelveIt3=prop.twelveIt3,
                mid3=prop.mid3, tst=prop.tst, nsm=prop.nsm,
                z1=prop.z1, z2=prop.z2, mid4=prop.mid4)
        else:
            fields = prop.raw_fields()
            card = BDFCard(fields)
            obj.add_card(card, ifile=0)

    #for mid, mat in model.materials.items():
    #    mat_type = mat.type
    #    fields = mat.raw_fields()
    #    card = BDFCard(fields)
    #    obj.add_card(card)

    for obj_name in SKIP:
        obj = getattr(model, obj_name)
        if isinstance(obj, list):
            log.warning(f'{obj_name} is a list')

    # MATF10C: dict -> vectorized (shares the MAT10C id, so not in materials)
    # BSURF/BSURFS: dict -> vectorized (contact; BSURFS is used by ACPNVEL)
    for obj_name in ['matf10c', 'bsurf', 'bsurfs']:
        objv = getattr(modelv, obj_name)
        for card in getattr(model, obj_name).values():
            objv.add_card(BDFCard(card.raw_fields()), ifile=0)

    # ACMODL (singleton), AMLREG/MICPNT (dicts) -> vectorized
    if model.acmodl is not None:
        modelv._add_methods.add_acmodl_object(model.acmodl)
    for amlreg in model.amlreg.values():
        modelv.add_amlreg(amlreg.rid, amlreg.sid, amlreg.name, amlreg.infid,
                          nlayers=amlreg.nlayers, radsurf=amlreg.radsurf,
                          comment=amlreg.comment)
    # MICPNT.raw_fields doesn't have the name
    for micpnt in model.micpnt.values():
        modelv.add_micpnt(micpnt.eid, micpnt.nid, micpnt.name, comment=micpnt.comment)
    #return
    for obj_name in OBJ_NAME_DICTS:
        obj_dict = getattr(model, obj_name)
        assert isinstance(obj_dict, dict), (obj_name, obj_dict)
        for eid, elem in obj_dict.items():
            _add_card_to_bdfv(modelv, elem)

    for obj_name in OBJ_NAME_DICT_LISTS:
        loads_dict = getattr(model, obj_name)
        assert isinstance(loads_dict, dict), (obj_name, loads_dict)
        for sid, loads in loads_dict.items():
            assert isinstance(loads, list), (obj_name, loads)
            for load in loads:
                _add_card_to_bdfv(modelv, load)

    for obj_name in OBJ_NAME_LISTS:
        lst = getattr(model, obj_name)
        assert isinstance(lst, list), (obj_name, lst)
        for obj in lst:
            _add_card_to_bdfv(modelv, obj)

    for obj_name in OBJ_NAME_SINGLETONS:
        obj = getattr(model, obj_name)
        if obj is not None:
            _add_card_to_bdfv(modelv, obj)

    _copy_common(model, modelv, clean_parent=clean_parent)

    if clean_parent:
        del model.nodes
        del model.coords
        del model.properties
        del model.monitor_points
        del model.suport1

        for obj_name in OBJ_NAME_DICTS:
            delattr(model, obj_name)
        for obj_name in OBJ_NAME_DICT_LISTS:
            delattr(model, obj_name)
        for obj_name in OBJ_NAME_LISTS:
            delattr(model, obj_name)
        for obj_name in OBJ_NAME_SINGLETONS:
            delattr(model, obj_name)
        del model.matf10c, model.bsurf, model.bsurfs
        del model.acmodl, model.amlreg, model.micpnt
        for obj_name in SKIP:
            obj = getattr(model, obj_name)
            if obj is None:
                delattr(model, obj_name)
            elif isinstance(obj, (dict, list)) and len(obj) == 0:
                delattr(model, obj_name)

        for key in REMOVE_PARAMS:
            delattr(model, key)

        attrs = object_attributes(model)
        set_attrs = set(attrs)
        set_attrs -= set(SKIP_FINAL)
        attrs = list(set_attrs)
        attrs.sort()
        if len(attrs):
            log.warning(str(attrs))
            for key in attrs:
                obj = getattr(model, key)
                if hasattr(modelv, key):
                    objv = getattr(modelv, key)
                    if isinstance(obj, list) and isinstance(objv, list):
                        log.warning(f' {key} is a common list')
                    elif isinstance(obj, dict) and isinstance(objv, dict):
                        log.warning(f' {key} is a common dict')
                    else:
                        raise TypeError(obj)
                else:
                    if isinstance(obj, list):
                        log.warning(f' {key} is a list')
                    elif isinstance(obj, dict):
                        log.warning(f' {key} is a dict')
                    else:
                        raise TypeError(f'{key} is invalid')

        assert len(attrs) == 0, attrs
    modelv.setup(run_geom_check=run_geom_check)
    return modelv


bdf_to_bdf_vectorized = bdf_to_bdfv


REMOVE_ATTRSV = [
    # bool
    'replace_includes', 'force_echo_off',
    'is_strict_card_parser',
    'save_file_structure',
    'use_new_deck_parser',
    'is_superelements',
    'filter_midside_nodes',
    'run_testing_checks',
    'allow_empty_sets', 'allow_nan_area',
    'allow_nan_density', 'allow_nan_length',
    'allow_nan_mass', 'allow_nan_thickness',
    'allow_nan_volume', 'allow_overwrites_set',
    'allow_tabs',
    'apply_clip_to_desvar_range',
    # str
    'idtype', 'fdtype',
    #'active_filename',
    # bool-version
    'is_msc', 'is_mystran', 'is_nx', 'is_optistruct', 'is_zaero',
    # list[str]
    'cards_to_read',
    # list[str]?
    'include_filenames',
    # dict
    'rsolmap_to_str',
    'reject_count',
    'card_count', # dict[str, int]
    # other
    'writer', 'zaero',
    'values_to_skip', 'special_cards',
    'sol_iline', 'sol_method',
]
IGNORE_ATTRSV = [
    # non-cards
    'nastran_format', 'active_filename', 'app',

    # cards
    'optimization_cards', 'mpc_cards', 'spc_cards',
    'bolt_cards',

    # elements/properties
    'element_cards', 'property_cards',
    'plot_element_cards',
    'rigid_element_cards',
    'spring_element_cards',
    'line_property_cards',
    'bar_property_cards',
    'beam_property_cards',
    'shell_element_cards', 'shell_property_cards',
    'solid_element_cards', 'solid_property_cards',
    'nonlinear_shell_property_cards',

    # loads
    'load_cards',
    'static_load_cards',
    'dynamic_cards', 'dynamic_load_cards',

    # aero
    'aero_element_cards', 'aero_load_cards', 'aero_objects',
    'aero_property_cards',  'aero_spline_cards',

    'hyperelastic_material_cards',
    'nsm_cards', 'nonstructural_mass_cards',
    'monitor_point_cards',
    'seset_cards',
    'set_cards', 'setx_cards',
    'contact_cards',
    'damper_element_cards',

    'thermal_material_dep_cards',
    'thermal_material_cards',
    'thermal_boundary_condition_cards', 'thermal_element_cards',
    # ids
    'spring_element_ids',
    'damper_element_ids',
    'bar_property_ids',
    'beam_property_ids',
    'shell_element_ids', 'shell_property_ids',
    'solid_element_ids', 'solid_property_ids',
    'dresp_ids',
]
OBJ_NAME_DICTSV = [
    'dmig', 'dmi', 'dmij', 'dmik', 'dmiji', 'dti', 'dmiax',
    'nlparms', 'nlpcis',
]
RENAMED_DICTSV = [
    ('bcpara', 'bcparas'),
    ('bctpara', 'bctparas'),
    ('bctparm', 'bctparms'),
]
OBJ_NAME_LISTSV = ['mkaeros',]

class CardStorageWriter:
    """
    A file-like object that collects the output of a ``write_file``
    and splits it into cards

    Notes
    -----
    A ``write`` call isn't necessarily one card (e.g., the comment wrapper
    on ``write_file`` writes line by line), so the text is buffered and
    split on the lines that start a card. Comment lines ($) are dropped.
    """
    def __init__(self, debug: bool=False):
        self.debug = debug
        self._chunks: list[str] = []

    def write(self, msg: str) -> None:
        if self.debug:
            print(msg)
            print('------------------')
        self._chunks.append(msg)

    def writelines(self, lines: list[str]) -> None:
        self._chunks.extend(lines)

    @property
    def cards(self) -> list[str]:
        """the cards as strings (one string per card)"""
        cards = []
        card_lines: list[str] = []
        for line in ''.join(self._chunks).splitlines():
            if not line.strip() or line.startswith('$'):
                continue
            if line[0].isalpha() and card_lines:
                # a new card; continuations start with ' ', '*', '+', ','
                cards.append('\n'.join(card_lines) + '\n')
                card_lines = []
            card_lines.append(line)
        if card_lines:
            cards.append('\n'.join(card_lines) + '\n')
        return cards


def _v2b_grid(modelv: BDFv, model: BDF) -> None:
    grid = modelv.grid
    coord = modelv.coord

    grid = modelv.grid
    if len(grid):
        for nid, xyz, cp, cd, ps, seid in zip(
            grid.node_id.tolist(), grid.xyz, grid.cp.tolist(),
            grid.cd.tolist(), grid.ps.tolist(), grid.seid.tolist()):
            ps = '' if ps == 0 else str(ps)
            #seid = None if seid == 0 else seid
            #cd = None if cd == 0 else cd
            model.add_grid(nid, xyz, cp=cp, cd=cd, ps=ps, seid=seid)
        model.card_count['GRID'] = len(grid)

    # no card count needed for coords because add_card does it
    file_obj = CardStorageWriter()
    modelv.coord.write_file(file_obj, size=16)
    for card in file_obj.cards:
        card_lines = card.split('\n')
        card_name = _get_card_name(card_lines, '')
        fields = to_fields(card_lines, card_name)
        model.add_card(fields, card_name)
    return ['grid', 'coord']

def _v2b_prop(modelv: BDFv, model: BDF) -> list[str]:
    pshell = modelv.pshell
    if len(pshell):
        for pid, mids, t, twelveIt3, tst, nsm, z in zip(
            pshell.property_id.tolist(),
            pshell.material_id.tolist(),
            pshell.t.tolist(),
            pshell.twelveIt3.tolist(),
            pshell.tst.tolist(),
            pshell.nsm.tolist(),
            pshell.z.tolist(),
        ):
            mid1 = None if mids[0] == -1 else mids[0]
            mid2 = None if mids[1] == -1 else mids[1]
            mid3 = None if mids[2] == -1 else mids[2]
            mid4 = None if mids[3] == -1 else mids[3]
            t = None if np.isnan(t) else t
            twelveIt3 = 1.0 if np.isnan(twelveIt3) else twelveIt3
            tst = 0.833333 if np.isnan(tst) else tst
            nsm = 0.0 if np.isnan(nsm) else nsm
            z1 = None if np.isnan(z[0]) else z[0]
            z2 = None if np.isnan(z[1]) else z[1]
            model.add_pshell(
                pid, mid1=mid1, t=t, mid2=mid2,
                twelveIt3=twelveIt3, mid3=mid3, tst=tst, nsm=nsm,
                z1=z1, z2=z2, mid4=mid4, comment='')
        model.card_count['PSHELL'] = len(pshell)

    pcomp = modelv.pcomp
    if len(pcomp):
        for pid, nsm, sb, ft, tref, ge, lam, z0, \
            ilayer in zip(
                pcomp.property_id.tolist(),
                pcomp.nsm.tolist(),
                pcomp.shear_bonding.tolist(),
                pcomp.failure_theory.tolist(),
                pcomp.tref.tolist(), pcomp.ge.tolist(),
                pcomp.lam.tolist(), pcomp.z0.tolist(),
                pcomp.ilayer):
            ilayer0, ilayer1 = ilayer
            material_ids = pcomp.material_id[ilayer0:ilayer1].tolist()
            thetas = pcomp.theta[ilayer0:ilayer1].tolist()
            thicknesses = pcomp.thickness[ilayer0:ilayer1].tolist()
            souts = pcomp.sout[ilayer0:ilayer1].tolist()
            ft = ft if ft != '' else None
            lam = lam if lam != '' else None
            total_t = 2.0 * sum(thicknesses) if lam == 'SYM' else sum(thicknesses)
            if np.isnan(z0) or np.isclose(z0, -0.5 * total_t):
                z0 = None
            model.add_pcomp(
                pid, mids=material_ids, thicknesses=thicknesses,
                thetas=thetas, souts=souts,
                nsm=nsm, sb=sb, ft=ft,
                tref=tref, ge=ge, lam=lam, z0=z0, comment='')
        model.card_count['PCOMP'] = len(pcomp)

    pcompg = modelv.pcompg
    if len(pcompg):
        for pid, nsm, sb, ft, tref, ge, lam, z0, \
            ilayer in zip(
                pcompg.property_id.tolist(),
                pcompg.nsm.tolist(),
                pcompg.shear_bonding.tolist(),
                pcompg.failure_theory.tolist(),
                pcompg.tref.tolist(), pcompg.ge.tolist(),
                pcompg.lam.tolist(), pcompg.z0.tolist(),
                pcompg.ilayer):
            ilayer0, ilayer1 = ilayer
            global_ply_ids = pcompg.global_ply_id[ilayer0:ilayer1].tolist()
            material_ids = pcompg.material_id[ilayer0:ilayer1].tolist()
            thetas = pcompg.theta[ilayer0:ilayer1].tolist()
            thicknesses = pcompg.thickness[ilayer0:ilayer1].tolist()
            souts = pcompg.sout[ilayer0:ilayer1].tolist()
            ft = ft if ft != '' else None
            lam = lam if lam != '' else None
            total_t = 2.0 * sum(thicknesses) if lam == 'SYM' else sum(thicknesses)
            if np.isnan(z0) or np.isclose(z0, -0.5 * total_t):
                z0 = None
            model.add_pcompg(
                pid, global_ply_ids=global_ply_ids,
                mids=material_ids, thicknesses=thicknesses,
                thetas=thetas, souts=souts,
                nsm=nsm, sb=sb, ft=ft,
                tref=tref, ge=ge, lam=lam, z0=z0, comment='')
        model.card_count['PCOMPG'] = len(pcompg)

    return ['pshell', 'pcomp', 'pcompg']


def _v2b_solid(modelv: BDFv, model: BDF) -> list[str]:
    solid_specs = [
        ('ctetra', 'CTETRA', 4, model.add_ctetra),
        ('chexa', 'CHEXA', 8, model.add_chexa),
        ('cpenta', 'CPENTA', 6, model.add_cpenta),
        ('cpyram', 'CPYRAM', 5, model.add_cpyram),
    ]
    for attr, card_name, nbase, add_fn in solid_specs:
        elem = getattr(modelv, attr)
        if not len(elem):
            continue
        has_mid = elem.midside_nodes.shape[1] > 0
        if not has_mid:
            for eid, pid, nids in zip(
                elem.element_id.tolist(),
                elem.property_id.tolist(),
                elem.base_nodes.tolist(),
            ):
                add_fn(eid, pid, nids, comment='')
        else:
            for eid, pid, nids in zip(
                elem.element_id.tolist(),
                elem.property_id.tolist(),
                elem.nodes.tolist(),
            ):
                mid = [None if n == 0 else n for n in nids[nbase:]]
                if all(n is None for n in mid):
                    add_fn(eid, pid, nids[:nbase], comment='')
                else:
                    add_fn(eid, pid, nids[:nbase] + mid, comment='')
        model.card_count[card_name] = len(elem)
    return ['ctetra', 'chexa', 'cpenta', 'cpyram']


def _v2b_shell(modelv: BDFv, model: BDF) -> list[str]:
    tria_specs = [
        ('ctria3', 'CTRIA3', 3, model.add_ctria3),
        ('ctria6', 'CTRIA6', 6, model.add_ctria6),
        ('ctriar', 'CTRIAR', 3, model.add_ctriar),
    ]
    for attr, card_name, nnodes, add_fn in tria_specs:
        elem = getattr(modelv, attr)
        if not len(elem):
            continue
        is_mid = (nnodes == 6)
        for eid, pid, nids, mcid, theta, zoffset, tflag, T in zip(
            elem.element_id.tolist(),
            elem.property_id.tolist(),
            elem.nodes.tolist(),
            elem.mcid.tolist(),
            elem.theta.tolist(),
            elem.zoffset.tolist(),
            elem.tflag.tolist(),
            elem.T.tolist(),
        ):
            if is_mid:
                nids = [None if n == 0 else n for n in nids]
            theta_mcid = mcid if mcid != -1 else theta
            zoffset = 0.0 if np.isnan(zoffset) else zoffset
            T1 = None if np.isnan(T[0]) else T[0]
            T2 = None if np.isnan(T[1]) else T[1]
            T3 = None if np.isnan(T[2]) else T[2]
            add_fn(
                eid, pid, nids,
                theta_mcid=theta_mcid, zoffset=zoffset, tflag=tflag,
                T1=T1, T2=T2, T3=T3, comment='')
        model.card_count[card_name] = len(elem)

    quad_specs = [
        ('cquad4', 'CQUAD4', 4, model.add_cquad4),
        ('cquad8', 'CQUAD8', 8, model.add_cquad8),
        ('cquadr', 'CQUADR', 4, model.add_cquadr),
    ]
    for attr, card_name, nnodes, add_fn in quad_specs:
        elem = getattr(modelv, attr)
        if not len(elem):
            continue
        is_mid = (nnodes == 8)
        for eid, pid, nids, mcid, theta, zoffset, tflag, T in zip(
            elem.element_id.tolist(),
            elem.property_id.tolist(),
            elem.nodes.tolist(),
            elem.mcid.tolist(),
            elem.theta.tolist(),
            elem.zoffset.tolist(),
            elem.tflag.tolist(),
            elem.T.tolist(),
        ):
            if is_mid:
                nids = [None if n == 0 else n for n in nids]
            theta_mcid = mcid if mcid != -1 else theta
            zoffset = 0.0 if np.isnan(zoffset) else zoffset
            T1 = None if np.isnan(T[0]) else T[0]
            T2 = None if np.isnan(T[1]) else T[1]
            T3 = None if np.isnan(T[2]) else T[2]
            T4 = None if np.isnan(T[3]) else T[3]
            add_fn(
                eid, pid, nids,
                theta_mcid=theta_mcid, zoffset=zoffset, tflag=tflag,
                T1=T1, T2=T2, T3=T3, T4=T4, comment='')
        model.card_count[card_name] = len(elem)

    cshear = modelv.cshear
    if len(cshear):
        for eid, pid, nids in zip(
            cshear.element_id.tolist(),
            cshear.property_id.tolist(),
            cshear.nodes.tolist(),
        ):
            model.add_cshear(eid, pid, nids, comment='')
        model.card_count['CSHEAR'] = len(cshear)

    return ['ctria3', 'ctria6', 'ctriar', 'cquad4', 'cquad8', 'cquadr', 'cshear']

def _v2b_mat(modelv: BDFv, model: BDF) -> None:
    mat1 = modelv.mat1
    if len(mat1):
        for mid, e, g, nu, rho, alpha, tref, st, sc, ss, mcsid in zip(
            mat1.material_id, mat1.E, mat1.G, mat1.nu, mat1.rho,
            mat1.alpha, mat1.tref,
            mat1.St, mat1.Sc, mat1.Ss, mat1.mcsid):
            mat1i = model.add_mat1(
                mid, e, g, nu, rho=rho, alpha=alpha, tref=tref,
                St=st, Sc=sc, Ss=ss, mcsid=mcsid,
                comment='')
        model.card_count['MAT1'] = len(mat1)

    #mat2 = modelv.mat2
    #mat4 = modelv.mat4
    #mat5 = modelv.mat5
    return ['mat1']

def _v2b_rigid(modelv: BDFv, model: BDF) -> None:
    rbe2 = modelv.rbe2
    if len(rbe2):
        for eid, ind_node, ind_dof, alpha, tref, idim in zip(
            rbe2.element_id.tolist(),
            rbe2.independent_node.tolist(),
            rbe2.independent_dof.tolist(),
            rbe2.alpha.tolist(), rbe2.tref.tolist(), rbe2.idim):
            idim0, idim1 = idim
            dep = rbe2.dependent_nodes[idim0:idim1].tolist()
            gn = ind_node
            cm = str(ind_dof)
            Gmi = dep
            elem = model.add_rbe2(eid,
                           gn, # independent
                           cm, Gmi,  # dependent
                           alpha=alpha, tref=tref, comment='',
                           # the GRIDs may not be converted (include_grid=False)
                           validate=False)
        model.card_count['RBE2'] = len(rbe2)

    rbe3 = modelv.rbe3
    if len(rbe3):
        iweight0_for_grids = 0
        igrid0 = 0
        for eid, ref_grid, refc, nweight, iweight, idependent, alpha, tref in zip(
            rbe3.element_id.tolist(),
            rbe3.ref_grid.tolist(),
            rbe3.ref_component.tolist(),
            rbe3.nweight.tolist(),
            rbe3.iweight,
            rbe3.idependent,
            rbe3.alpha.tolist(),
            rbe3.tref.tolist(),
        ):
            iweight0, iweight1 = iweight
            weights = rbe3.weight[iweight0:iweight1].tolist()
            comps = [str(c) for c in rbe3.independent_dofs[iweight0:iweight1].tolist()]
            Gijs = []
            for i in range(nweight):
                ngrid = int(rbe3.ngrid_per_weight[iweight0_for_grids + i])
                igrid1 = igrid0 + ngrid
                Gijs.append(rbe3.independent_nodes[igrid0:igrid1].tolist())
                igrid0 = igrid1
            iweight0_for_grids += nweight

            idep0, idep1 = idependent
            Gmi = rbe3.dependent_nodes[idep0:idep1].tolist()
            Cmi = [str(c) for c in rbe3.dependent_dofs[idep0:idep1].tolist()]
            model.add_rbe3(
                eid, ref_grid, str(refc), weights, comps, Gijs,
                Gmi=Gmi if Gmi else None,
                Cmi=Cmi if Cmi else None,
                alpha=alpha, tref=tref, comment='')
        model.card_count['RBE3'] = len(rbe3)

    return ['rbe2', 'rbe3']


def _v2b_thermal(modelv: BDFv, model: BDF) -> list[str]:
    chbdye = modelv.chbdye
    if len(chbdye):
        for eid, eid2, side, iview, rad_mid in zip(
            chbdye.element_id[:, 0].tolist(),
            chbdye.element_id[:, 1].tolist(),
            chbdye.side.tolist(),
            chbdye.iview.tolist(),
            chbdye.rad_mid.tolist(),
        ):
            model.add_chbdye(
                eid, eid2, side,
                iview_front=iview[0], iview_back=iview[1],
                rad_mid_front=rad_mid[0], rad_mid_back=rad_mid[1], comment='')
        model.card_count['CHBDYE'] = len(chbdye)

    chbdyg = modelv.chbdyg
    if len(chbdyg):
        for eid, (inode0, inode1), surface_type, iview, rad_mid in zip(
            chbdyg.element_id.tolist(),
            chbdyg.igrid,
            chbdyg.surface_type.tolist(),
            chbdyg.iview.tolist(),
            chbdyg.rad_mid.tolist(),
        ):
            nodes = chbdyg.grid[inode0:inode1].tolist()
            model.add_chbdyg(
                eid, surface_type, nodes,
                iview_front=iview[0], iview_back=iview[1],
                rad_mid_front=rad_mid[0], rad_mid_back=rad_mid[1], comment='')
        model.card_count['CHBDYG'] = len(chbdyg)

    chbdyp = modelv.chbdyp
    if len(chbdyp):
        for eid, pid, surface_type, nodes, g0, iview, rad_mid, ce, orient in zip(
            chbdyp.element_id.tolist(),
            chbdyp.property_id.tolist(),
            chbdyp.surface_type.tolist(),
            chbdyp.nodes.tolist(),
            chbdyp.g0.tolist(),
            chbdyp.iview.tolist(),
            chbdyp.rad_mid.tolist(),
            chbdyp.ce.tolist(),
            chbdyp.ce_orientation.tolist(),
        ):
            g1, g2, gmid = nodes
            gmid = None if gmid == 0 else gmid
            e1 = None if np.isnan(orient[0]) else orient[0]
            e2 = None if np.isnan(orient[1]) else orient[1]
            e3 = None if np.isnan(orient[2]) else orient[2]
            model.add_chbdyp(
                eid, pid, surface_type, g1, g2, g0=g0, gmid=gmid, ce=ce,
                iview_front=iview[0], iview_back=iview[1],
                rad_mid_front=rad_mid[0], rad_mid_back=rad_mid[1],
                e1=e1, e2=e2, e3=e3, comment='')
        model.card_count['CHBDYP'] = len(chbdyp)

    temp = modelv.temp
    if len(temp):
        for sid, (inode0, inode1) in zip(temp.load_id.tolist(), temp.inode):
            nodes = temp.node_id[inode0:inode1].tolist()
            temps = temp.temperature[inode0:inode1].tolist()
            model.add_temp(sid, dict(zip(nodes, temps)), comment='')
        model.card_count['TEMP'] = len(temp)

    qbdy1 = modelv.qbdy1
    if len(qbdy1):
        for sid, qflux, (ieid0, ieid1) in zip(
            qbdy1.load_id.tolist(), qbdy1.qflux.tolist(), qbdy1.ielement,
        ):
            eids = qbdy1.elements[ieid0:ieid1].tolist()
            model.add_qbdy1(sid, qflux, eids, comment='')
        model.card_count['QBDY1'] = len(qbdy1)

    qbdy2 = modelv.qbdy2
    if len(qbdy2):
        for sid, eid, (iflux0, iflux1) in zip(
            qbdy2.load_id.tolist(), qbdy2.element_id.tolist(), qbdy2.iflux,
        ):
            qfluxs = qbdy2.qflux[iflux0:iflux1].tolist()
            model.add_qbdy2(sid, eid, qfluxs, comment='')
        model.card_count['QBDY2'] = len(qbdy2)

    qbdy3 = modelv.qbdy3
    if len(qbdy3):
        for sid, q0, control_node, (ieid0, ieid1) in zip(
            qbdy3.load_id.tolist(), qbdy3.q0.tolist(),
            qbdy3.control_node.tolist(), qbdy3.ielement,
        ):
            eids = qbdy3.elements[ieid0:ieid1].tolist()
            model.add_qbdy3(sid, q0, eids, control_node=control_node, comment='')
        model.card_count['QBDY3'] = len(qbdy3)

    qhbdy = modelv.qhbdy
    if len(qhbdy):
        for sid, flag, q0, af, (inid0, inid1) in zip(
            qhbdy.load_id.tolist(), qhbdy.flag.tolist(), qhbdy.q0.tolist(),
            qhbdy.area_factor.tolist(), qhbdy.inode,
        ):
            grids = qhbdy.grids[inid0:inid1].tolist()
            af = None if np.isnan(af) else af
            model.add_qhbdy(sid, flag, q0, grids, af=af, comment='')
        model.card_count['QHBDY'] = len(qhbdy)

    qvol = modelv.qvol
    if len(qvol):
        for sid, qvoli, control_node, (ieid0, ieid1) in zip(
            qvol.load_id.tolist(), qvol.qvol.tolist(),
            qvol.control_node.tolist(), qvol.ielement,
        ):
            eids = qvol.elements[ieid0:ieid1].tolist()
            model.add_qvol(sid, qvoli, control_node, eids, comment='')
        model.card_count['QVOL'] = len(qvol)

    conv = modelv.conv
    if len(conv):
        for eid, pconid, film_node, control_node, tas in zip(
            conv.element_id.tolist(), conv.pconv_id.tolist(),
            conv.film_node.tolist(), conv.control_node.tolist(),
            conv.temp_ambient.tolist(),
        ):
            ta = [t for t in tas if t != 0]
            model.add_conv(
                eid, pconid, ta,
                film_node=film_node, control_node=control_node, comment='')
        model.card_count['CONV'] = len(conv)

    convm = modelv.convm
    if len(convm):
        for eid, pconvm_id, film_node, cntmdot, tas, mdot in zip(
            convm.element_id.tolist(), convm.pconvm_id.tolist(),
            convm.film_node.tolist(), convm.control_node_mdot.tolist(),
            convm.temp_ambient.tolist(), convm.mdot.tolist(),
        ):
            ta1 = tas[0]
            ta2 = None if tas[1] == 0 else tas[1]
            model.add_convm(
                eid, pconvm_id, ta1, film_node=film_node,
                cntmdot=cntmdot, ta2=ta2, mdot=mdot, comment='')
        model.card_count['CONVM'] = len(convm)

    radbc = modelv.radbc
    if len(radbc):
        for nid, famb, control_node, (ieid0, ieid1) in zip(
            radbc.node_id.tolist(), radbc.factor_ambient.tolist(),
            radbc.control_node.tolist(), radbc.ielement,
        ):
            eids = radbc.elements[ieid0:ieid1].tolist()
            model.add_radbc(nid, famb, control_node, eids, comment='')
        model.card_count['RADBC'] = len(radbc)

    radmtx = modelv.radmtx
    if len(radmtx):
        for icavity, index, (iex0, iex1) in zip(
            radmtx.icavity.tolist(), radmtx.index.tolist(),
            radmtx.iexchange_factor,
        ):
            factors = radmtx.exchange_factors[iex0:iex1].tolist()
            model.add_radmtx(icavity, index, factors, comment='')
        model.card_count['RADMTX'] = len(radmtx)

    radlst = modelv.radlst
    if len(radlst):
        for icavity, matrix_type, (ieid0, ieid1) in zip(
            radlst.icavity.tolist(), radlst.matrix_type.tolist(),
            radlst.ielement,
        ):
            eids = radlst.element_ids[ieid0:ieid1].tolist()
            model.add_radlst(icavity, eids, matrix_type=matrix_type, comment='')
        model.card_count['RADLST'] = len(radlst)

    return [
        'chbdye', 'chbdyg', 'chbdyp',
        'temp', 'qbdy1', 'qbdy2', 'qbdy3', 'qhbdy', 'qvol',
        'conv', 'convm', 'radbc', 'radmtx', 'radlst',
    ]


def _v2b_load(modelv: BDFv, model: BDF) -> list[str]:
    force = modelv.force
    if len(force):
        for sid, nid, cid, mag, xyz in zip(
            force.load_id.tolist(), force.node_id.tolist(),
            force.coord_id.tolist(), force.mag.tolist(), force.xyz,
        ):
            model.add_force(sid, nid, mag, xyz, cid=cid, comment='')
        model.card_count['FORCE'] = len(force)

    moment = modelv.moment
    if len(moment):
        for sid, nid, cid, mag, xyz in zip(
            moment.load_id.tolist(), moment.node_id.tolist(),
            moment.coord_id.tolist(), moment.mag.tolist(), moment.xyz,
        ):
            model.add_moment(sid, nid, mag, xyz, cid=cid, comment='')
        model.card_count['MOMENT'] = len(moment)

    pload2 = modelv.pload2
    if len(pload2):
        for sid, pressure, (idim0, idim1) in zip(
            pload2.load_id.tolist(), pload2.pressure.tolist(), pload2.idim,
        ):
            eids = pload2.element_ids[idim0:idim1].tolist()
            model.add_pload2(sid, pressure, eids, comment='')
        model.card_count['PLOAD2'] = len(pload2)

    pload4 = modelv.pload4
    if len(pload4):
        for sid, cid, pressures, g1_g34, nvector, surf_or_line, line_load_dir, (ieid0, ieid1) in zip(
            pload4.load_id.tolist(),
            pload4.coord_id.tolist(),
            pload4.pressure.tolist(),
            pload4.nodes_g1_g34.tolist(),
            pload4.nvector,
            pload4.surf_or_line.tolist(),
            pload4.line_load_dir.tolist(),
            pload4.ielement,
        ):
            eids = pload4.element_ids[ieid0:ieid1].tolist()
            g1 = None if g1_g34[0] == 0 else g1_g34[0]
            g34 = None if g1_g34[1] == 0 else g1_g34[1]
            has_vec = (cid != -1 or np.abs(nvector).max() > 0.0)
            cid_out = (0 if cid == -1 else cid) if has_vec else None
            nvec = nvector if has_vec else None
            model.add_pload4(
                sid, eids, pressures, g1=g1, g34=g34,
                cid=cid_out, nvector=nvec,
                surf_or_line=surf_or_line, line_load_dir=line_load_dir,
                comment='')
        model.card_count['PLOAD4'] = len(pload4)

    return ['force', 'moment', 'pload2', 'pload4']


def _v2b_spc(modelv: BDFv, model: BDF) -> list[str]:
    spc = modelv.spc
    if len(spc):
        for sid, nid, comp, enforced in zip(
            spc.spc_id.tolist(), spc.node_id.tolist(),
            spc.components.tolist(), spc.enforced.tolist(),
        ):
            comp_str = '' if comp == 0 else str(comp)
            model.add_spc(sid, [nid], [comp_str], [enforced], comment='')
        model.card_count['SPC'] = len(spc)

    spc1 = modelv.spc1
    if len(spc1):
        for sid, comp, (inode0, inode1) in zip(
            spc1.spc_id.tolist(), spc1.components.tolist(), spc1.inode,
        ):
            comp_str = '' if comp == 0 else str(comp)
            nodes = spc1.node_id[inode0:inode1].tolist()
            model.add_spc1(sid, comp_str, nodes, comment='')
        model.card_count['SPC1'] = len(spc1)

    spcd = modelv.spcd
    if len(spcd):
        for sid, nid, comp, enforced in zip(
            spcd.load_id.tolist(), spcd.nodes.tolist(),
            spcd.components.tolist(), spcd.enforced.tolist(),
        ):
            comp_str = '' if comp == 0 else str(comp)
            model.add_spcd(sid, [nid], [comp_str], [enforced], comment='')
        model.card_count['SPCD'] = len(spcd)

    return ['spc', 'spc1', 'spcd']

def _v2b_aero(modelv: BDFv, model: BDF) -> None:
    monpnt1 = modelv.monpnt1

    if len(monpnt1):
        for name, label, axes, comp, xyz, cp, cd in zip(
            monpnt1.name, monpnt1.label, monpnt1.axes, monpnt1.comp,
            monpnt1.xyz, monpnt1.cp, monpnt1.cd):
            model.add_monpnt1(
                name, label, axes, comp, xyz,
                cp=cp, cd=cd, comment='')
        model.card_count['MONPNT1'] = len(monpnt1)

    return ['monpnt1']


def _v2b_acoustic(modelv: BDFv, model: BDF) -> list[str]:
    """
    ACMODL, AMLREG, MICPNT

    Notes
    -----
    The AMLREG/MICPNT 48-character name spans fields 4-9, so the generic
    write -> ``to_fields`` path would split it; the cards are added directly.
    """
    acmodl = modelv.acmodl
    for i in range(acmodl.n):
        fset = acmodl.fset[i] if acmodl.fset[i] != 0 else None
        sset = acmodl.sset[i] if acmodl.sset[i] != 0 else None
        model.add_acmodl(
            acmodl.infor[i], fset, sset,
            normal=float(acmodl.normal[i]), olvpang=float(acmodl.olvpang[i]),
            search_unit=str(acmodl.search_unit[i]), intol=float(acmodl.intol[i]),
            area_op=int(acmodl.area_op[i]), ctype=acmodl.ctype[i],
            method=acmodl.method[i], sk_neps=float(acmodl.sk_neps[i]),
            dsk_neps=float(acmodl.dsk_neps[i]), all_set=acmodl.all_set[i],
            inter=acmodl.inter[i], nastran_version=acmodl.version[i],
            comment=acmodl.comment.get(acmodl.acmodl_id[i], ''))
    if acmodl.n:
        model.card_count['ACMODL'] = acmodl.n

    amlreg = modelv.amlreg
    for rid, sid, name, nlayers, radsurf, infid in zip(
            amlreg.region_id, amlreg.surface_id, amlreg.name,
            amlreg.nlayers, amlreg.radsurf, amlreg.infid):
        model.add_amlreg(int(rid), int(sid), str(name), infid.tolist(),
                         nlayers=int(nlayers), radsurf=str(radsurf),
                         comment=amlreg.comment.get(rid, ''))
    if amlreg.n:
        model.card_count['AMLREG'] = amlreg.n

    micpnt = modelv.micpnt
    for eid, nid, name in zip(micpnt.element_id, micpnt.node_id, micpnt.name):
        model.add_micpnt(int(eid), int(nid), str(name),
                         comment=micpnt.comment.get(eid, ''))
    if micpnt.n:
        model.card_count['MICPNT'] = micpnt.n
    return ['acmodl', 'amlreg', 'micpnt']

def bdfv_to_bdf(modelv: BDFv,
                clean_parent: bool=False,
                include_grid: bool=True) -> BDF:
    """
    Converts a vectorized BDF into a non-vectorized BDF

    Parameters
    ----------
    modelv : BDFv
        the vectorized model
    clean_parent : bool; default=False
        deletes the converted attributes from modelv
    include_grid : bool; default=True
        converts the GRID/CORDx cards; False skips them (e.g., when
        they're written separately in vectorized form)

    Returns
    -------
    model : BDF
        the non-vectorized model
    """
    model = BDF(log=modelv.log)
    log = model.log

    EXPLICITV = []

    # attributes that aren't converted (and aren't deleted by clean_parent)
    skipped_attrs = []
    if include_grid:
        EXPLICITV += _v2b_grid(modelv, model)
    else:
        skipped_attrs += ['grid', 'coord']
    EXPLICITV += _v2b_prop(modelv, model)
    EXPLICITV += _v2b_solid(modelv, model)
    EXPLICITV += _v2b_shell(modelv, model)
    EXPLICITV += _v2b_mat(modelv, model)
    EXPLICITV += _v2b_rigid(modelv, model)
    EXPLICITV += _v2b_thermal(modelv, model)
    EXPLICITV += _v2b_load(modelv, model)
    EXPLICITV += _v2b_spc(modelv, model)
    EXPLICITV += _v2b_aero(modelv, model)
    EXPLICITV += _v2b_acoustic(modelv, model)

    # the vectorized model stores these as non-vectorized cards, so they're shared
    for obj_name in OBJ_NAME_DICTSV:
        objv_dict = getattr(modelv, obj_name)
        assert isinstance(objv_dict, dict), (obj_name, objv_dict)
        obj_dict = getattr(model, obj_name)
        for key, value in objv_dict.items():
            obj_dict[key] = value
            for card in (value if isinstance(value, list) else [value]):
                model.card_count[card.type] = model.card_count.get(card.type, 0) + 1

    for attrv, attr in RENAMED_DICTSV:
        objv_dict = getattr(modelv, attrv)
        assert isinstance(objv_dict, dict), (attrv, objv_dict)
        obj_dict = getattr(model, attr)
        for key, value in objv_dict.items():
            obj_dict[key] = value
            for card in (value if isinstance(value, list) else [value]):
                model.card_count[card.type] = model.card_count.get(card.type, 0) + 1

    for obj_name in OBJ_NAME_LISTSV:
        lst = getattr(modelv, obj_name)
        assert isinstance(lst, list), (obj_name, lst)
        for obji in lst:
            fields = obji.raw_fields()  # mkaeros
            model.add_card(fields, fields[0], is_list=True)

    _copy_common(modelv, model, clean_parent=clean_parent)

    remove_attrs = (
        IGNORE_ATTRSV + OBJ_NAME_DICTSV + [attrv for attrv, _ in RENAMED_DICTSV] +
        REMOVE_ATTRSV + OBJ_NAME_LISTSV + EXPLICITV + skipped_attrs)

    # short & slow way of writing the cards
    # relies on using writelines
    all_attrs = object_attributes(modelv)
    all_attrs = list(set(all_attrs) - set(remove_attrs))
    all_attrs.sort()
    converted_attrs = []
    for attr in all_attrs:
        obj = getattr(modelv, attr)
        if not hasattr(obj, 'n'):
            continue
        if obj.n == 0:
            continue

        #debug = (attr in {'pcomp'})
        debug = False
        file_obj = CardStorageWriter(debug=debug)
        size = 8 if debug else 16

        obj.write_file(file_obj, size=size)
        for card in file_obj.cards:
            card_lines = card.split('\n')
            card_name = _get_card_name(card_lines, '')
            fields = to_fields(card_lines, card_name)
            model.add_card(fields, card_name)
        converted_attrs.append(attr)

    if clean_parent:
        for obj_name in EXPLICITV:
            delattr(modelv, obj_name)
        for obj_name in OBJ_NAME_DICTSV:
            delattr(modelv, obj_name)
        for attrv, _ in RENAMED_DICTSV:
            delattr(modelv, attrv)
        for obj_name in REMOVE_ATTRSV:
            delattr(modelv, obj_name)
        for obj_name in OBJ_NAME_LISTSV:
            delattr(modelv, obj_name)
        for obj_name in converted_attrs:
            delattr(modelv, obj_name)

        set_attrs = set(object_attributes(modelv)) - set(IGNORE_ATTRSV)
        attrs = list(set_attrs)
        attrs.sort()

        attrs2 = []
        for attr in attrs:
            obj = getattr(modelv, attr)
            if obj is None:
                #log.warning(f' {attr} is None')
                continue
            if isinstance(obj, dict) and len(obj) == 0:
                continue
            attrs2.append(attr)
        attrs = attrs2

        if len(attrs):
            #log.warning(str(attrs))
            for attr in attrs:
                obj = getattr(modelv, attr)

                try:
                    obj.n
                except AttributeError:
                    log.warning(f' {attr} is not a card; {str(obj.__class__.__name__)}')
                    log.warning(str(obj))
    return model


def _count_acoustic_objects(card_count: dict[str, int], obj) -> None:
    """counts a singleton, dict or dict of lists of acoustic objects"""
    if isinstance(obj, dict):
        cards = []
        for value in obj.values():
            cards.extend(value if isinstance(value, list) else [value])
    else:
        cards = [obj]
    for card in cards:
        card_count[card.type] = card_count.get(card.type, 0) + 1


def _copy_common(model: BDF | BDFv,
                 model_out: BDF | BDFv,
                 clean_parent: bool=False) -> None:
    #model_out.case_control_deck = model.case_control_deck
    COMMON = (
        COMMON_KEYS + COMMON_SINGLETON_CARDS +
        COMMON_CARDS + COMMON_LIST_CARDS + ACOUSTIC_OBJECTS
    )
    for key in COMMON:
        obj = getattr(model, key)
        objv = getattr(model_out, key)

        # verify they're the same base type
        # e.g., params is a dict
        if key == 'case_control_deck' and isinstance(obj, str):
            from pyNastran.bdf.case_control_deck import CaseControlDeck
            obj = CaseControlDeck(obj.splitlines(), log=model_out.log)
        if objv is not None and not (key == 'debug' and obj is None):
            assert obj is not None, key
            assert isinstance(obj, type(objv)), (key, type(obj), type(objv))

        if key in COMMON_SINGLETON_CARDS and obj is not None:
            assert obj is not None, obj
            assert objv is None, objv
            model_out.card_count[key.upper()] = 1
        elif key in COMMON_CARDS:
            assert isinstance(obj, dict), (key, obj)
            for idi, obji in obj.items():
                cards = obji if isinstance(obji, list) else [obji]
                for card in cards:
                    assert hasattr(card, 'type'), card
                    cls_type = card.type
                    if cls_type in model_out.card_count:
                        model_out.card_count[cls_type] += 1
                    else:
                        model_out.card_count[cls_type] = 1
        elif key in COMMON_LIST_CARDS:
            assert isinstance(obj, list), (key, obj)
            for card in obj:
                assert hasattr(card, 'type'), card
                cls_type = card.type
                model_out.card_count[cls_type] = model_out.card_count.get(cls_type, 0) + 1
        elif key in ACOUSTIC_OBJECTS and obj:
            _count_acoustic_objects(model_out.card_count, obj)
        #print(f'saving {key}')
        setattr(model_out, key, obj)
    if 'ENDDATA' in model.card_count:
        model_out.card_count['ENDDATA'] = model.card_count['ENDDATA']
    #print(model_out)

    if isinstance(model, BDF):
        func_to_model = bdf_to_bdfv
    else:
        func_to_model = bdfv_to_bdf

    for key, se_model in model.superelement_models.items():
        model_out.superelement_models[key] = func_to_model(
            se_model, clean_parent=clean_parent)

    for modeli in model.initial_superelement_models:
        if isinstance(modeli, (BDF, BDFv)):
            modelvi = func_to_model(
                modeli, clean_parent=clean_parent)
        else:
            modelvi = modeli
        model_out.initial_superelement_models.append(modelvi)

    if clean_parent:
        for key in COMMON:
            delattr(model, key)
        del model.initial_superelement_models


bdf_vectorized_to_bdf = bdfv_to_bdf
