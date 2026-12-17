"""tests writing the geometry tables of a vectorized (op2v) model"""
import os
import unittest
from collections import Counter
from io import StringIO
from pathlib import Path

import numpy as np
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdf.bdf import BDF as BDFnv
from pyNastran.bdf.cards.dmig import DTI_UNITS
from pyNastran.bdfv.bdf import BDF
from pyNastran.bdfv.to_bdf import CardStorageWriter, bdf_vectorized_to_bdf
from pyNastran.op2.op2_geom import read_op2_geom as read_op2_geom_nv
from pyNastran.op2v.op2_geom import OP2Geom, read_op2_geom

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'
DIRNAME = Path(os.path.dirname(__file__))

#: the BDF dicts that are compared after the round trip
ATTRS = [
    'nodes', 'coords', 'elements', 'rigid_elements', 'masses', 'properties',
    'materials', 'spoints', 'epoints', 'loads', 'spcs', 'mpcs', 'spcadds',
    'mpcadds', 'load_combinations', 'plotels', 'dti',
    # DIT/DYNAMICS
    'tables', 'tables_d', 'tables_m', 'random_tables', 'methods', 'cMethods',
    'frequencies', 'dloads', 'dload_entries', 'dareas', 'tics', 'nlparms',
    # thermal
    'bcs', 'convection_properties', 'thermal_materials', 'tempds', 'views',
    # EDT
    'aero', 'aeros', 'caeros', 'paeros', 'splines', 'sets', 'aesurf', 'aelists',
    'aecomps', 'aestats', 'trims', 'flutters', 'flfacts', 'monitor_points',
    'panels', 'group',
]
#: the cards that the op2v reader (not the writer) drops or merges
#:  - MAT2: the PCOMP-equivalent materials (mid > 1e8) are removed
#:  - TODO: reader gaps; PCOMPS (EPT), CBARAO (GEOM2), LSEQ (GEOM3),
#:    DESVAR (EDOM isn't read), GROUP (lost in bdf_vectorized_to_bdf)
READER_GAPS = {
    'materials:MAT2', 'properties:PCOMPS', 'ao_element_flags:CBARAO',
    'load_combinations:LSEQ', 'desvars:DESVAR', 'group:GROUP',
}


def _count_cards(model: BDFnv) -> Counter:
    """counts the cards by '<attr>:<card_type>'"""
    counter = Counter()
    for attr in ATTRS:
        obj = getattr(model, attr, None)
        if not obj:
            continue
        if isinstance(obj, dict):
            values = obj.values()
        else:  # list (monitor_points) or a single card (aero/aeros)
            values = obj if isinstance(obj, list) else [obj]
        for value in values:
            for card in (value if isinstance(value, list) else [value]):
                counter[f'{attr}:{card.type}'] += 1
    return counter


def _spc1_nodes(model: BDFnv) -> set[tuple[int, str, int]]:
    """gets the (sid, components, nid) of the SPC1s"""
    out = set()
    for sid, spcs in model.spcs.items():
        for spc in spcs:
            if spc.type == 'SPC1':
                out.update((sid, str(spc.components), nid) for nid in spc.node_ids)
    return out


def _check_grid_coord(test: unittest.TestCase, model: BDFnv, model2: BDFnv,
                      label: str) -> None:
    """compares GRID and CORDx to float32 precision"""
    test.assertEqual(sorted(model.nodes), sorted(model2.nodes), msg=label)
    for nid, node in model.nodes.items():
        node2 = model2.nodes[nid]
        test.assertEqual((node.Cp(), node.Cd()), (node2.Cp(), node2.Cd()), msg=f'{label} nid={nid}')
        assert np.allclose(node.xyz, node2.xyz, rtol=1e-6, atol=1e-6), (label, nid, node.xyz, node2.xyz)

    test.assertEqual(sorted(model.coords), sorted(model2.coords), msg=label)
    for cid, coord in model.coords.items():
        coord2 = model2.coords[cid]
        test.assertEqual(coord.type, coord2.type, msg=f'{label} cid={cid}')
        if cid == 0:
            continue
        if coord.type in {'CORD2R', 'CORD2C', 'CORD2S'}:
            test.assertEqual(coord.Rid(), coord2.Rid(), msg=f'{label} cid={cid}')
            for attr in ['e1', 'e2', 'e3']:
                assert np.allclose(getattr(coord, attr), getattr(coord2, attr), rtol=1e-6, atol=1e-6), (
                    label, cid, attr)
        else:
            test.assertEqual([coord.G1(), coord.G2(), coord.G3()],
                             [coord2.G1(), coord2.G2(), coord2.G3()], msg=f'{label} cid={cid}')


class TestOP2vGeomWriter(unittest.TestCase):
    def test_op2v_geom_write_built_model(self):
        """
        Writes a vectorized model with every CORD1x/CORD2x type, GRID cp/cd/ps,
        SPOINTs and a few elements in 32/64-bit and reads it back with the
        non-vectorized reader.

        Tests
        -----
        - card counts are exact
        - GRID/CORD2x floats to rtol=atol=1e-6 (32-bit floats); ints exact
        - 64-bit (size=8) for an NX model
        """
        log = SimpleLogger('error')
        model = OP2Geom(log=log, debug=False, mode='nx')
        model.add_grid(1, [0., 0., 0.])
        model.add_grid(2, [1., 0., 0.], cp=10, cd=11, ps=123)
        model.add_grid(3, [1., 1., 0.25], cd=12)
        model.add_grid(4, [0., 1., 0.])
        model.add_cord2r(10, [1., 2., 3.], [1., 2., 4.], [2., 2., 3.])
        model.add_cord2c(11, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.], rid=10)
        model.add_cord2s(12, [0., 0., 1.], [0., 0., 2.], [1., 0., 1.])
        model.add_cord1r(20, 1, 2, 3)
        model.add_cord1c(21, 1, 2, 4)
        model.add_cord1s(22, 4, 2, 3)
        model.add_spoint([100, 101])
        model.add_cquad4(1, 1, [1, 2, 3, 4])
        model.add_pshell(1, mid1=1, t=0.1)
        model.add_mat1(1, 3.0e7, None, 0.3)
        model.add_spc1(1, 123456, [1])
        model.add_celas2(5, 1.0e3, [100, 101])
        model.setup()

        expected = {
            'GRID': 4, 'CORD1C': 1, 'CORD1R': 1, 'CORD1S': 1,
            'CORD2C': 1, 'CORD2R': 1, 'CORD2S': 1,
            'SPOINT': 2, 'CQUAD4': 1, 'CELAS2': 1, 'PSHELL': 1, 'MAT1': 1, 'SPC1': 1,
        }
        op2_filename = DIRNAME / 'tmp_op2v_built.op2'
        for size in (4, 8):
            model.write_op2(op2_filename, size=size)
            model2 = read_op2_geom_nv(op2_filename, xref=False, debug=False, log=log)
            card_count = {key: value for key, value in model2.card_count.items()
                          if key not in {'PARAM', 'ENDDATA'}}
            self.assertEqual(card_count, expected, msg=f'size={size}')

            node = model2.nodes[2]
            self.assertEqual((node.cp, node.cd, str(node.ps)), (10, 11, '123'))
            self.assertEqual(model2.coords[11].rid, 10)
            self.assertEqual(sorted(model2.spoints), [100, 101])
            assert np.allclose(model2.nodes[3].xyz, [1., 1., 0.25])
            assert np.allclose(model2.coords[12].e2, [0., 0., 2.])
        os.remove(op2_filename)

    def test_op2v_geom_write_models(self):
        """
        Reads OP2s with the vectorized reader, writes them, and reads them
        back with the non-vectorized reader.

        Tests
        -----
        - the card types/counts match the non-vectorized read of the original
          OP2 (except READER_GAPS)
        - the SPC1 (sid, components, nid) sets match
        - GRID xyz and CORD2x e1/e2/e3 to rtol=atol=1e-6 (32-bit floats)
        - 64-bit (size=8) writing for every OP2; 32-bit MSC/OptiStruct OP2s
          are written as NX 64-bit OP2s (DTI,UNITS isn't written at size=8)
        - MSC, NX, OptiStruct; RBE2, SPOINT, CSHEAR, PCOMPG, DTI,UNITS
        - DIT (TABLED1/TABLEM1/TABRND1) and DYNAMICS (EIGRL, EIGC, FREQx,
          DLOAD, RLOADx, TLOAD1, TIC, RANDPS)
        - CBEND/PBEND, NLPARM, TEMPD, VIEW, RADM/PCONV/PHBDY/CONV (32/64-bit)
        - NX GRID (4501,45,810001)/CORD2R-NX; coord ids > 1e8
        - EDT aero (CAERO1, SPLINE1, AESURF, TRIM, FLUTTER, MONPNT1)
        - SUPORT1 with multiple (nid, comp) pairs, AECOMPL, SPLINE4 (freedlm)
        - acoustic CQUAD4F/CTRIAF faces (appended to CQUAD4/CTRIA3), MAT10, PANEL
        """
        log = SimpleLogger('error')
        op2_filenames = [
            MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar.op2',
            MODEL_PATH / 'elements' / 'static_elements.op2',
            MODEL_PATH / 'bugs' / 'msc_RBE_tests' / 'rigid_rbe2--v2021.1.op2',
            MODEL_PATH / 'msc' / 'units_mass_spring_damper' / 'units_mass_spring_damper.op2',
            MODEL_PATH / 'unit' / 'pload4' / 'chexa.op2',
            MODEL_PATH / 'optistruct' / 'hm14.op2',
            MODEL_PATH / 'nx' / 'composite_solids' / 'test.op2',
            MODEL_PATH / 'elements' / 'freq_elements.op2',
            MODEL_PATH / 'elements' / 'modes_elements.op2',
            MODEL_PATH / 'other' / 'tst1d3.op2',
            MODEL_PATH / 'op2fmt64' / 'geom_thermal_view.op2',
            MODEL_PATH / 'op2fmt64' / 'geom_thermal_view_op2fmt64.op2',
            MODEL_PATH / 'nx' / 'bolt' / 's402bolt304.op2',
            MODEL_PATH / 'aero' / 'bah_plane' / 'bah_plane.op2',
            MODEL_PATH / 'aero' / 'freedlm' / 'freedlm.op2',
            MODEL_PATH / 'aero' / '2_mode_flutter' / '0012_flutter.op2',
            MODEL_PATH / 'nx' / 'acoustic' / 'acoustic_capsule_modes.op2',
            MODEL_PATH / 'nx' / 'acoustic' / 'acoustic_duct_loads108.op2',
        ]
        op2_filename_out = DIRNAME / 'tmp_op2v_models.op2'
        nchecked = 0
        for op2_filename in op2_filenames:
            # the op2fmt64 OP2s aren't in git
            if not op2_filename.exists():
                continue
            nchecked += 1
            model = read_op2_geom(op2_filename, debug=False, log=log)
            model_ref = read_op2_geom_nv(op2_filename, xref=False, debug=False, log=log)
            count_ref = _count_cards(model_ref)
            sizes = (4, 8)
            for size in sizes:
                label = f'{op2_filename.name} size={size}'
                if size == 8 and not model.is_nx:
                    # 64-bit writing is NX only; a 32-bit MSC/OptiStruct OP2
                    # is written as an NX 64-bit OP2 and compared to the 32-bit read
                    model.set_as_nx()
                # the results aren't being tested
                model.write_op2(op2_filename_out, size=size,
                                skips=model.get_table_types())
                model2 = read_op2_geom_nv(op2_filename_out, xref=False, debug=False, log=log)
                count2 = _count_cards(model2)

                count_expected = count_ref.copy()
                if size == 8 and 'UNITS' in model_ref.dti:
                    # DTI,UNITS isn't written for 64-bit OP2s (op2_writer.write_units)
                    count_expected['dti:DTI'] -= 1
                diff = {key: (count_expected.get(key, 0), count2.get(key, 0))
                        for key in set(count_expected) | set(count2)
                        if key not in READER_GAPS and count_expected.get(key, 0) != count2.get(key, 0)}
                self.assertEqual(diff, {}, msg=label)
                self.assertEqual(_spc1_nodes(model_ref), _spc1_nodes(model2), msg=label)
                _check_grid_coord(self, model_ref, model2, label)
        if nchecked == 0:
            self.skipTest('no OP2s found')
        os.remove(op2_filename_out)

    def test_bdf_vectorized_to_bdf_include_grid(self):
        """
        Tests
        -----
        - include_grid=False skips GRID/CORDx and doesn't touch the parent
        - include_grid=True converts GRID/CORDx
        - an RBE2 converts without its GRIDs (no validation)
        """
        log = SimpleLogger('error')
        modelv = BDF(log=log, debug=False)
        modelv.add_grid(1, [0., 0., 0.])
        modelv.add_grid(2, [1., 0., 0.])
        modelv.add_cord2r(10, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        modelv.add_rbe2(3, 1, '123456', [2])
        modelv.setup()

        model = bdf_vectorized_to_bdf(modelv, include_grid=False)
        self.assertEqual(len(model.nodes), 0)
        self.assertEqual(sorted(model.coords), [0])
        self.assertEqual(sorted(model.rigid_elements), [3])
        self.assertEqual(len(modelv.grid), 2)

        model = bdf_vectorized_to_bdf(modelv, include_grid=True)
        self.assertEqual(sorted(model.nodes), [1, 2])
        self.assertEqual(sorted(model.coords), [0, 10])

    def test_card_storage_writer(self):
        """
        Tests
        -----
        - a card written line by line is one card
        - comments are dropped
        - large field continuations ('*') stay with their card
        """
        writer = CardStorageWriter()
        writer.write('$ a comment\n')
        writer.write('SPOINT*              100             101             102             200\n')
        writer.write('*\n')
        writer.writelines(['CORD2R  1       0       0.      0.      0.      0.      0.      1.\n',
                           '        1.      0.      0.\n'])
        cards = writer.cards
        self.assertEqual(len(cards), 2, msg=cards)
        assert cards[0].startswith('SPOINT*'), cards
        assert cards[1].startswith('CORD2R'), cards

    def test_cshear_write_16(self):
        """large field CSHEAR has its card name"""
        log = SimpleLogger('error')
        model = BDF(log=log, debug=False)
        model.add_cshear(10, 20, [1, 2, 3, 4])
        model.cshear.parse_cards()
        stringio = StringIO()
        model.cshear.write_file(stringio, size=16)
        assert stringio.getvalue().startswith('CSHEAR*'), stringio.getvalue()

    def test_dti_units_raw_fields(self):
        """DTI,UNITS from an OP2 doesn't have a STRESS/TEMPERATURE field"""
        fields = {'mass': 'MGG', 'force': 'N', 'length': 'MM', 'time': 'S'}
        dti = DTI_UNITS('UNITS', fields)
        self.assertEqual(dti.raw_fields(),
                         ['DTI', 'UNITS', '1', 'MGG', 'N', 'MM', 'S', None])


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
