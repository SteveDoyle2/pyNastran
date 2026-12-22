import os
import unittest
from io import StringIO
from pathlib import Path
from cpylog import get_logger

import pyNastran
from pyNastran.converters.abaqus.abaqus import read_abaqus
from pyNastran.converters.abaqus.reader import parse_abaqus_keyword
from pyNastran.converters.abaqus.abaqus_to_nastran import abaqus_to_nastran_filename, cmd_abaqus_to_nastran
from pyNastran.converters.abaqus.nastran_to_abaqus import nastran_to_abaqus_filename
from pyNastran.converters.format_converter import cmd_line_format_converter

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'

PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / 'converters' / 'abaqus' / 'models'
NASTRAN_MODEL_PATH = PKG_PATH / '..' / 'models'


class TestAbaqus(unittest.TestCase):
    def test_abaqus_to_nastran_1(self):
        """plate conversion"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        #log = get_logger(level='debug', encoding='utf-8')
        nastran_filename = os.path.join(NASTRAN_MODEL_PATH, 'plate', 'plate.bdf')
        abaqus_inp_filename = os.path.join(MODEL_PATH, 'plate_out.inp')
        nastran_to_abaqus_filename(nastran_filename, abaqus_inp_filename, log=log)

        #model = read_abaqus(abaqus_filename, debug=True)
        nastran_filename_out = os.path.join(MODEL_PATH, 'plate2_out.bdf')
        abaqus_to_nastran_filename(abaqus_inp_filename, nastran_filename_out, log=log)

    def test_abaqus_to_nastran_2(self):
        """plate conversion"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        #nastran_filename = os.path.join(MODEL_PATH, 'plate.inp')
        abaqus_inp_filename = MODEL_PATH / 'in.inp'
        #nastran_to_abaqus_filename(nastran_filename, abaqus_inp_filename)

        #model = read_abaqus(abaqus_filename, debug=True)
        nastran_filename_out = MODEL_PATH / 'out.bdf'
        abaqus_to_nastran_filename(abaqus_inp_filename, nastran_filename_out, log=log)

    def test_abaqus_to_nastran_3(self):
        """ctetra4 conversion"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        #nastran_filename = os.path.join(MODEL_PATH, 'plate.inp')
        abaqus_inp_filename = os.path.join(MODEL_PATH, 'test_bracket.inp')
        #nastran_to_abaqus_filename(nastran_filename, abaqus_inp_filename)

        #model = read_abaqus(abaqus_filename, debug=True)
        nastran_filename_out = os.path.join(MODEL_PATH, 'test_bracket_out.bdf')
        abaqus_to_nastran_filename(abaqus_inp_filename, nastran_filename_out, log=log)

    def test_abaqus_to_nastran_4(self):
        """ctetra4 conversion"""
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        #nastran_filename = os.path.join(MODEL_PATH, 'plate.inp')
        abaqus_inp_filename = os.path.join(MODEL_PATH, 'test_bracket_separate.inp')
        #nastran_to_abaqus_filename(nastran_filename, abaqus_inp_filename)

        #model = read_abaqus(abaqus_filename, debug=True)
        nastran_filename_out = os.path.join(MODEL_PATH, 'test_bracket_separate_out.bdf')
        abaqus_to_nastran_filename(abaqus_inp_filename, nastran_filename_out, log=log)

    def test_abaqus_1(self):
        """simple test"""
        lines = make_model()
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = read_abaqus(lines, log=log, debug=False)
        str(model)
        abaqus_inp_filename = os.path.join(MODEL_PATH, 'spike.inp')
        model.write(abaqus_inp_filename)
        os.remove(abaqus_inp_filename)

        abaqus_inp_filename = os.path.join(MODEL_PATH, 'abaqus_out.inp')
        with open(abaqus_inp_filename, 'w') as abaqus_file:
            abaqus_file.writelines('\n'.join(lines))

        bdf_filename = os.path.join(MODEL_PATH, 'spike.bdf')
        abaqus_to_nastran_filename(model, bdf_filename, log=log)
        os.remove(bdf_filename)

    def test_abaqus_2(self):
        """two hex blocks with duplicate node ids"""
        abaqus_filename = os.path.join(MODEL_PATH, 'single_block.inp')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')

        model = read_abaqus(abaqus_filename, log=log, debug=False)
        str(model)
        model.write('spike.inp')
        os.remove('spike.inp')

    def test_abaqus_3(self):  # pragma: no cover
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        lines = [
            '*part, name=test\n'
            '*NODE, NSET=NALL\n'
            '1,1.000000e+00,1.000000e+01,0.000000e+00\n'
            '2,1.000000e+00,1.000000e+01,1.000000e+02\n'
            '3,1.000000e+00,0.000000e+00,0.000000e+00\n'
            '*ELEMENT,TYPE=C3D10,ELSET=C3D10\n'
            '    82543,   13582,   49204,   12456,   13462,  182815,  182816,  100651,  100652,  182817,  100262,\n'
            '    82544,   50978,   16525,   15771,   15591,  182819,  109464,  182818,  182820,  109463,  107203,\n'
            '*NSET,NSET=FIX\n'
            '    7,\n'
            '    3,\n'
            '    1,\n'
            '    5,\n'
            '*NSET,NSET=LOAD\n'
            '    6,\n'
            '    2,\n'
            '    4,\n'
            '    8,\n'
            '*end part\n'
            '*BOUNDARY\n'
            'FIX,1,3\n'
            '*MATERIAL,NAME=EL\n'
            '*ELASTIC\n'
            '210000.,.3\n'
            '*SOLID SECTION,ELSET=C3D10,MATERIAL=EL\n'
            '*STEP\n'
            '*STATIC\n'
            '*CLOAD\n'
            'LOAD,2,-25\n'
            '*EL FILE\n'
            'U,S\n'
            '*NODE PRINT, NSET=LOAD\n'
            'U\n'
            '*END STEP\n'
        ]
        abaqus_file = StringIO()
        abaqus_file.writelines(lines)
        abaqus_file.seek(0)
        model = read_abaqus(abaqus_file, log=log, debug=True)
        str(model)
        del model

    def test_abaqus_to_nastran_5(self):
        """convert to nastran small field"""
        abaqus_filename = os.path.join(MODEL_PATH, 'solid2.inp')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = os.path.join(MODEL_PATH, 'solid2.bdf')

        argv = ['format_converter', 'abaqus', abaqus_filename,
                'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        cmd_line_format_converter(argv=argv, quiet=True, log=log)
        os.remove(bdf_filename)

    def test_abaqus_to_nastran_6(self):
        """convert to nastran small field"""
        abaqus_filename = os.path.join(MODEL_PATH, 'test_xform.inp')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = os.path.join(MODEL_PATH, 'test_xform.bdf')

        argv = ['format_converter', 'abaqus', abaqus_filename,
                'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        cmd_line_format_converter(argv=argv, quiet=True, log=log)
        os.remove(bdf_filename)

    def test_abaqus_to_nastran_pload4_chexa8(self):
        abaqus_filename = os.path.join(MODEL_PATH, 'pload4_chexa8.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'pload4_chexa8.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        argv = ['format_converter', 'abaqus', abaqus_filename,
                'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        cmd_line_format_converter(argv=argv, quiet=True, log=log)
        os.remove(bdf_filename)

    def test_abaqus_to_nastran_force_cquad4(self):
        abaqus_filename = os.path.join(MODEL_PATH, 'force_cquad4.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'force_cquad4.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        argv = ['format_converter', 'abaqus', abaqus_filename,
                'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        cmd_line_format_converter(argv=argv, quiet=True, log=log)
        os.remove(bdf_filename)

    def test_abaqus_to_nastran_grav_chexa8(self):
        abaqus_filename = os.path.join(MODEL_PATH, 'grav_chexa8.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'grav_chexa8.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        argv = ['format_converter', 'abaqus', abaqus_filename,
                'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        cmd_line_format_converter(argv=argv, quiet=True, log=log)
        os.remove(bdf_filename)

    def test_abaqus_to_nastran_pload4_chexa20(self):
        abaqus_filename = os.path.join(MODEL_PATH, 'pload4_chexa20.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'pload4_chexa20.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        argv = ['format_converter', 'abaqus', abaqus_filename,
                'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        cmd_line_format_converter(argv=argv, quiet=True, log=log)
        os.remove(bdf_filename)

    def test_abaqus_to_nastran_force_chexa8(self):
        abaqus_filename = os.path.join(MODEL_PATH, 'force_chexa8.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'force_chexa8.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        #argv = ['format_converter', 'abaqus', abaqus_filename,
                #'nastran', bdf_filename, '--encoding', 'utf-8-sig']
        #cmd_line_format_converter(argv=argv, quiet=True, log=log)
        argv = ['abaqus_to_nastran', abaqus_filename, bdf_filename, '--encoding', 'utf-8-sig']
        cmd_abaqus_to_nastran(argv, log=log, quiet=True)
        os.remove(bdf_filename)

    def test_b31h(self):
        """
        B31H - 3d euler-bernoulli beam element
        -> CBAR/PBARL
        """
        abaqus_filename = os.path.join(MODEL_PATH, 'b31h.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'b31h.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        argv = ['abaqus_to_nastran', abaqus_filename, bdf_filename, '--encoding', 'utf-8-sig']
        cmd_abaqus_to_nastran(argv, log=log, quiet=True)
        #os.remove(bdf_filename)

    def _test_beam_freq(self):
        """
        B31H - 3d euler-bernoulli beam element
        -> CBAR/PBARL
        """
        abaqus_filename = os.path.join(MODEL_PATH, 'beam_frequency_attached.inp')
        bdf_filename = os.path.join(MODEL_PATH, 'beam_frequency_attached.bdf')
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        argv = ['abaqus_to_nastran', abaqus_filename, bdf_filename, '--encoding', 'utf-8-sig']
        cmd_abaqus_to_nastran(argv, log=log, quiet=True)

    def test_composite(self):
        lines = [
            '*node',
            '1,0.,0.,0.',
            '2,1.,0.,0.',
            '3,1.,1.,0.',
            '4,0.,1.,0.',
            '*element, type=cpe4',
            '2,1,2,3,4',
            '*elset,elset="Laminate B"',
            '2',
            #*SHELL SECTION, ELSET=element_set_name, COMPOSITE, OFFSET=offset_value
            #thickness_1, orientation_1, material_name_B
            '*Shell Section, elset="Laminate B", composite',
            '0.005, 10., Carbon0',
            '0.005, 90, Carbon90',
            '0.005, 0, Carbon0',
            '*Material, name=Carbon0',
            '*Elastic, type=ENGINEERING CONSTANTS',
            '1.4e7, 1.2e6, 1.2e6, 0.3, 0.3, 0.4, 6.e5, 6.e5',
            '6.e5',
            '*Material, name=Carbon90',
            '*Elastic, type=ENGINEERING CONSTANTS',
            '1.2e6, 1.4e7, 1.2e6, 0.3, 0.3, 0.4, 6.e5, 6.e5',
            '6.e5',
          #'*end assembly',

          #'*step',
          #'*static',
          #'1,3,4,2.0',
          #'*end step',
        ]
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = read_abaqus(lines, log=log, debug=False)
        str(model)
        abaqus_inp_filename = os.path.join(MODEL_PATH, 'composite.inp')
        model.write(abaqus_inp_filename)
        os.remove(abaqus_inp_filename)

        abaqus_inp_filename = os.path.join(MODEL_PATH, 'composite_out.inp')
        with open(abaqus_inp_filename, 'w') as abaqus_file:
            abaqus_file.writelines('\n'.join(lines))

        bdf_filename = MODEL_PATH / 'composite.bdf'
        abaqus_to_nastran_filename(model, bdf_filename, log=log)

        abaqus_inp_filename2 = MODEL_PATH / 'composite_out2.inp'
        nastran_to_abaqus_filename(bdf_filename, abaqus_inp_filename2, log=log)
        os.remove(bdf_filename)
        os.remove(abaqus_inp_filename2)

    def test_parse_name_line(self):
        line = '*Shell Section, elset="Laminate 2", composite'
        keyword, parameters = parse_abaqus_keyword(line)
        #print(keyword, parameters)

        line = '*Shell Section, elset=Laminate 2, composite'
        keyword, parameters = parse_abaqus_keyword(line)
        #print(keyword, parameters)

        line = '*Shell Section, generate,elset=Laminate 2, composite'
        keyword, parameters = parse_abaqus_keyword(line)
        #print(keyword, parameters)

        line = '*Shell Section, generate,elset="Laminate 2,word", composite'
        keyword, parameters = parse_abaqus_keyword(line)
        #print(keyword, parameters)

    def test_shell_section_orientation_transform(self):
        """Tests standard *SHELL SECTION (with num_int_pts), *ORIENTATION, and *TRANSFORM."""
        lines = [
            '*NODE',
            '1, 0., 0., 0.',
            '2, 1., 0., 0.',
            '3, 1., 1., 0.',
            '4, 0., 1., 0.',
            '*NSET, NSET=NALL',
            '1, 2, 3, 4',
            '*ELEMENT, TYPE=S4R, ELSET=ESHELL',
            '1, 1, 2, 3, 4',
            '*ORIENTATION, NAME=ORI_1, DEFINITION=COORDINATES, SYSTEM=RECTANGULAR',
            '1., 0., 0., 0., 1., 0.',
            '*TRANSFORM, TYPE=RECTANGULAR, NSET=NALL',
            '1., 0., 0., 0., 1., 0.',
            '*MATERIAL, NAME=STEEL',
            '*ELASTIC',
            '210000., 0.3',
            '*SHELL SECTION, ELSET=ESHELL, MATERIAL=STEEL',
            '0.3, 5',
        ]
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = read_abaqus(lines, log=log, debug=False)
        assert len(model.shell_sections) == 1
        assert model.shell_sections[0].thickness == [0.3]
        assert 'ori_1' in model.orientations
        assert model.orientations['ori_1'].system == 'rectangular'

        from pyNastran.converters.abaqus.reader import read_transform
        tlines = [
            '*TRANSFORM, TYPE=RECTANGULAR, NSET=NALL',
            '1., 0., 0., 0., 1., 0.',
            '*END',
        ]
        _, _, transform = read_transform(0, tlines[0], tlines, log)
        assert transform.Type == 'R'
        assert transform.nset == 'nall'

    def test_orientation_cylindrical_spherical(self):
        """Tests *ORIENTATION SYSTEM=CYLINDRICAL and SPHERICAL reading and CORD2C/CORD2S conversion."""
        import numpy as np
        from pyNastran.bdf.bdf import BDF
        from pyNastran.converters.abaqus.abaqus_to_nastran import build_coord

        lines = [
            '*NODE',
            '1, 0., 0., 0.',
            '2, 1., 0., 0.',
            '3, 1., 1., 0.',
            '4, 0., 1., 0.',
            '*ELEMENT, TYPE=S4R, ELSET=E1',
            '1, 1, 2, 3, 4',
            '*ORIENTATION, NAME=ORI_CYL, DEFINITION=COORDINATES, SYSTEM=CYLINDRICAL',
            '1., 2., 3., 1., 2., 4.',
            '1, 0.',
            '*ORIENTATION, NAME=ORI_SPH, DEFINITION=COORDINATES, SYSTEM=SPHERICAL',
            '0., 0., 0., 0., 1., 0.',
        ]
        log = get_logger(level=LOG_LEVEL, encoding='utf-8')
        model = read_abaqus(lines, log=log, debug=False)
        assert 'ori_cyl' in model.orientations
        assert model.orientations['ori_cyl'].system == 'cylindrical'
        assert np.allclose(model.orientations['ori_cyl'].origin, [1., 2., 3.])
        assert np.allclose(model.orientations['ori_cyl'].z_axis, [1., 2., 4.])

        assert 'ori_sph' in model.orientations
        assert model.orientations['ori_sph'].system == 'spherical'
        assert np.allclose(model.orientations['ori_sph'].origin, [0., 0., 0.])
        assert np.allclose(model.orientations['ori_sph'].z_axis, [0., 1., 0.])

        bdf = BDF(log=log, debug=False)
        build_coord(model, bdf, cid=10, orientation_name='ori_cyl')
        build_coord(model, bdf, cid=20, orientation_name='ori_sph')
        assert bdf.coords[10].type == 'CORD2C'
        assert np.allclose(bdf.coords[10].origin, [1., 2., 3.])
        assert np.allclose(bdf.coords[10].k, [0., 0., 1.])
        # Verify cylindrical point (r=5, theta=90 deg, z=2) -> global (1, 7, 5)
        assert np.allclose(bdf.coords[10].transform_node_to_global([5., 90., 2.]), [1., 7., 5.])

        assert bdf.coords[20].type == 'CORD2S'
        assert np.allclose(bdf.coords[20].origin, [0., 0., 0.])
        assert np.allclose(bdf.coords[20].k, [0., 1., 0.])
        # Verify spherical point (r=2, theta=0 deg along +Z polar axis, phi=0) -> global (0, 2, 0)
        assert np.allclose(bdf.coords[20].transform_node_to_global([2., 0., 0.]), [0., 2., 0.])


def make_model():
    """makes a test model"""
    dummy_part1 = _make_part('dummy1')
    dummy_part2 = _make_part('dummy2')
    assembly_name = 'combo'
    lines = dummy_part1 + dummy_part2 + [
        '*material,elastic,name=steel',
        #'*elastic',
        #'*plastic',
        '*user material,constants=3',
        '1,2',
        '*assembly, name=%s' % assembly_name,
        '*instance',
        '1',
        '*end instance',
        '*node',
        '1,0.,0.,0.',
        '2,1.,0.,0.',
        '3,1.,1.,0.',
        '4,0.,1.,0.',
        #'*element, type=cpe3',
        #'1,1,2,3',
        '*nset,instance=dummy1',
        '1,2,3,4,5',
        '*elset,instance=dummy1',
        '1',
        '*elset,instance=dummy2,generate',
        '1,10,3',
        '*end assembly',

        '*step',
        '*static',
        '1,3,4,2.0',
        '*end step',
    ]
    return lines

def _make_part(part_name):
    """makes a test part"""
    part = [
        '*part, name=%s' % part_name,
        '*node',
        '1,0.,0.,0.',
        '2,1.,0.,0.',
        '3,1.,1.,0.',
        '4,0.,1.,0.',

        '5,0.,0.,1.',
        '6,1.,0.,1.',
        '7,1.,1.,1.',
        '8,0.,1.,1.',
        '*element, type=cpe3',
        '1,1,2,3',
        '*element, type=cpe4',
        '2,1,2,3,4',
        '*element, type=cpe4r',
        '3,1,2,3,4',
        '*element, type=r2d2',
        '4,1,2',
        '*element, type=cax3',
        '5,1,2,3',
        '*element, type=cpe4r',
        '6,1,2,3,4',
        '*element, type=cax4r',
        '7,1,2,3,4',
        '*element, type=cohax4',
        '8,1,2,3,4',
        '*element, type=coh2d4',
        '9,1,2,3,4',
        '*element, type=mass',
        '10,3',
        '11,3',
        '*element, type=b31',
        '12,3,4',
        '13,4,5',
        '*element, type=b31h',
        '14,3,4',
        '15,4,5',
        '*element, type=b31r',
        '16,3,4',
        '17,4,5',
        '*element, type=t3d2',
        '18,1,2',

        '*ELEMENT, TYPE=C3D8R, ELSET=Part-1-1-C3D8R-ALL',
        '    1,      1,      2,      3,      4,       5,       6,       7,       8,',
        #'*element, type=C3D20',
        #1,      19,      20,      29,      28,       1,       2,      11,      10,     166,
        #165,     164,     163,     167,     168,     169,     170,     172,     171,
        #173,     174,
        #C3D20
        '*mass,elset=mass_set1',
        '0.1',
        '*rotary inertia',
        'rotary_inertia_str',
        '*elset,elset=eset',
        '1',
        '*mass,elset=mass_set2',
        '0.2',
        '*solid section,material=steel',
        '42',
        #''
        '*end part',
        #'*material, name=steel',
        #'42',
    ]
    return part

if __name__ == '__main__':  #  pragma: no cover
    unittest.main()
