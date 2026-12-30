from pathlib import Path
import unittest
import numpy as np

import pyNastran
from pyNastran.bdf.bdf import BDF
from pyNastran.bdf.utils import (
    parse_patran_syntax, parse_patran_syntax_dict, parse_patran_syntax_dict_map,
    write_patran_syntax_dict, split_eids_along_nids,
    parse_femap_syntax, parse_femap_syntax_copy,
    split_comment_to_femap_comment,
    get_femap_property_comments_dict,
    get_femap_material_comments_dict,
    get_femap_title, get_patran_title, get_optistruct_title, get_comment_title,
    get_property_title, get_material_title)
PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = PKG_PATH / '..' / 'models'


class TestBdfUtils(unittest.TestCase):
    def test_split_comment_to_femap_comment(self):
        in1 = '$ Femap Region 12345 : Wing NSM'
        is_passed, error_msg, (word, idi, name) = split_comment_to_femap_comment(in1)
        assert is_passed, is_passed
        assert error_msg == '', error_msg
        assert word == 'Region', word
        assert idi == 12345, idi
        assert name == 'Wing NSM', name

        in2 = '$ Femap Property 100 : Wing Skin 20 Plies\n$\n$ Femap Layup 101 : 20 Ply\n'
        is_passed, error_msg, (word, idi, name) = split_comment_to_femap_comment(in2)
        assert not is_passed, is_passed
        # assert error_msg == '', error_msg
        # assert word == 'Property', word
        # assert idi == 100, idi
        # assert name == 'Wing Skin 20 Plies', name

        in3 = '$$ Femap Material 202 : Steel:42\n'
        is_passed, error_msg, (word, idi, name) = split_comment_to_femap_comment(in2)
        assert not is_passed, is_passed
        # assert error_msg == '', error_msg
        # assert word == 'Material', word
        # assert idi == 202, idi
        # assert name == 'Steel:42', name

        in4 = (
            '$ Femap Property 8000007 : Aileron, Steel Pin dia=.375\n'
            '$ Femap PropShape 8000007 : 5,0,0.1875,0.,0.,0.,0.,0.\n'
            '$ Femap PropMethod 8000007 : 5,0,1,0.\n'
            '$ Femap PropOrient 8000007 : 5,0,0.,1.,2.,3.,4.,-1.,0.,0.')
        split_comment_to_femap_comment(in4)

    def test_get_femap_comments_dict(self):
        """tests:
          - ``get_femap_property_comments_dict``
          - ``get_femap_material_comments_dict``
        """
        model = BDF(debug=False)
        model.add_pshell(2, 1, 0.1, comment='Femap Property: fake property')
        model.add_mat1(1, 3.0e7, None, 0.3, comment= 'Femap Material: fake material')
        model.add_mat1(2, 3.0e7, None, 0.3, comment= 'other comment')
        model.add_mat1(3, 3.0e7, None, 0.3, comment= '')
        # word = 'Femap Material'
        get_femap_property_comments_dict(model.properties)
        out = get_femap_material_comments_dict(model.materials)
        # {1: 'fake material'}
        print(out)

    def test_get_comment_title_femap_and_patran(self):
        """tests common Femap/Patran property and material comment title parsing"""
        # Femap property & material (with $, $$, and without $ like bdfv)
        self.assertEqual(get_property_title('$ Femap Property 2 : skin\n'), 'skin')
        self.assertEqual(get_property_title(' Femap Property 3 : stringer\n'), 'stringer')
        self.assertEqual(get_property_title('$ Femap Property 1: Ribs\n'), 'Ribs')
        self.assertEqual(get_property_title('$$ Femap Property 10 : Wing:Upper\n'), 'Wing:Upper')
        femap_multi = (
            '$ Femap Property 8000007 : Aileron, Steel Pin dia=.375\n'
            '$ Femap PropShape 8000007 : 5,0,0.1875,0.,0.,0.,0.,0.\n'
        )
        self.assertEqual(get_property_title(femap_multi), 'Aileron, Steel Pin dia=.375')
        self.assertEqual(get_material_title('$ Femap Material 1 : Al_7075_T73\n'), 'Al_7075_T73')
        self.assertEqual(get_material_title('$$ Femap Material 202 : Steel:42\n'), 'Steel:42')
        self.assertEqual(get_material_title(' Femap Material 1 : Al\n'), 'Al')

        # Patran property comments (region, Body, Part, Pset fallback, composite)
        self.assertEqual(
            get_property_title('$ Elements and Element Properties for region : plate\n'),
            'plate')
        self.assertEqual(
            get_property_title(' Elements and Element Properties for region : pbar.33\n'),
            'pbar.33')
        self.assertEqual(
            get_property_title('$ Elements and Element Properties for Body: Mesh_1\n'),
            'Mesh_1')
        self.assertEqual(
            get_property_title('$ Elements and Element Properties for Part: Part_1\n'),
            'Part_1')
        patran_pcomp = (
            '$ Elements and Element Properties for region : Composite_Shell_Props\n'
            '$ Composite Property Reference Material: T300_lay-up\n'
            '$ Composite Material Description :\n'
        )
        self.assertEqual(get_property_title(patran_pcomp), 'Composite_Shell_Props')
        self.assertEqual(
            get_property_title('$ Pset: "plate" will be imported as: "pshell.1"\n'),
            'plate')

        # Patran material comments (must ignore Description of Material)
        patran_mat = (
            '$ Referenced Material Records\n'
            '$ Material Record : Aluminum\n'
            '$ Description of Material : Date: 29-Nov-17           Time: 14:51:22\n'
        )
        self.assertEqual(get_material_title(patran_mat), 'Aluminum')
        self.assertEqual(get_material_title(' Material Record : mat1.1\n'), 'mat1.1')
        self.assertEqual(
            get_material_title('$ Description of Material : Date: 29-Nov-17\n'), '')
        self.assertEqual(get_material_title('$ Referenced Material Records\n'), '')

        # Femap entity forms accepted by get_comment_title / get_patran_title
        self.assertEqual(
            get_comment_title('$ Elements and Element Properties for region : wing\n',
                              'Femap Property'),
            'wing')
        self.assertEqual(
            get_comment_title('$ Material Record : Ti_6Al_4V\n', 'Femap Material'),
            'Ti_6Al_4V')
        self.assertEqual(get_patran_title('', 'property'), '')
        self.assertEqual(get_comment_title('$ just a plain comment\n', 'property'), '')
        self.assertEqual(get_femap_title('$ Femap Property 2 : skin\n', 'Femap Property'), 'skin')

        # OptiStruct / HyperMesh ($HMNAME PROP / $HMNAME MAT, with and without $)
        self.assertEqual(
            get_property_title('$HMNAME PROP                   1"composite_pcomp" 4\n$HWCOLOR PROP 1 40\n'),
            'composite_pcomp')
        self.assertEqual(
            get_property_title('HMNAME PROP                 102"pshell_Pan_Etoile"\n'),
            'pshell_Pan_Etoile')
        self.assertEqual(
            get_property_title('$HMNAME PROP 80001 "Outer Panel 1"\n'),
            'Outer Panel 1')
        self.assertEqual(
            get_property_title('$HMNAME PROPS 1solid element\n'),
            'solid element')
        opti_mat = (
            '$ Referenced Material Records\n'
            '$ Description of Material : Date: 22-May-12\n'
            '$HMNAME MAT                    1"Al Alloy (Elastic)" "MAT1"\n'
            '$HWCOLOR MAT                   1       11\n'
        )
        self.assertEqual(get_material_title(opti_mat), 'Al Alloy (Elastic)')
        self.assertEqual(
            get_material_title('HMNAME MAT                    2"fakemat" "MAT8"\n'),
            'fakemat')
        self.assertEqual(get_material_title('$HMNAME MATS 1foam\n'), 'foam')
        self.assertEqual(get_optistruct_title('', 'property'), '')
        self.assertEqual(
            get_optistruct_title('$HMNAME PROP 1"" 4\n', 'property'), '')

    def test_femap_syntax_copy(self):
        """tests ``parse_femap_syntax``"""
        lines = [
            '7203615,7203654,1 7203990,7204010,1 7204032,7204050,1',
            '7203594,7203614,1 7203655,7203675,1 7203969,7203989,1 7204011,7204031,1',
        ]
        out = parse_femap_syntax_copy(lines, combine_rows=False)
        assert len(out) == 2, out

        out = parse_femap_syntax_copy(lines, combine_rows=True)
        assert len(out) == 1, out

    def test_femap_syntax(self):
        """tests ``parse_femap_syntax``"""
        lines = [
            'Add            1646           0           1',
        ]
        out = parse_femap_syntax(lines)
        expected = np.array([1646])
        assert len(out) == len(expected)
        assert np.array_equal(out, expected)

        lines = [
            'Add            1422        1502           1',
        ]
        out = parse_femap_syntax(lines)
        expected = np.array(list(range(1422, 1502+1)))
        assert len(out) == len(expected)
        assert np.array_equal(out, expected)

        lines = [
            'Add            1646           0           1',
            'Add            1422        1502           1',
            'Add            1505        1645           1',
        ]
        out = parse_femap_syntax(lines)
        expected = np.unique([1646] + list(range(1422, 1502+1)) + list(range(1505, 1645+1)))
        assert len(out) == len(expected)
        assert np.array_equal(out, expected)

    def test_utils_parse_patran_syntax(self):
        """tests ``parse_patran_syntax``"""
        msg = '1:10  14:20:2  50:40:-1'
        output = parse_patran_syntax(msg, pound=None)
        expected = np.array(
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
             14, 16, 18, 20,
             40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50]
        )
        error_msg = 'expected equal; A-B=%s; B-A=%s' % (
            np.setdiff1d(output, expected), np.setdiff1d(expected, output))
        assert np.array_equal(output, expected), error_msg

        msg = '1:#'
        output = parse_patran_syntax(msg, pound=5)
        assert np.array_equal(output, [1, 2, 3, 4, 5])

        msg = '#:1'
        with self.assertRaises(ValueError):
            output = parse_patran_syntax(msg, pound=None)
        # assert array_equal(output, [1, 2, 3, 4, 5])

        msg = '1:#'
        output = parse_patran_syntax(msg, pound='5')
        assert np.array_equal(output, [1, 2, 3, 4, 5])

        # should this raise an error?
        msg = '#:1'
        # with self.assertRaises(ValueError):
        output = parse_patran_syntax(msg, pound='5')

    def test_utils_parse_patran_syntax_dict_1(self):
        """tests parse_patran_syntax_dict"""
        msg = 'n 1:10  14:20:2  50:40:-1 e 10 20'
        expected_nodes = np.array(
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
             14, 16, 18, 20,
             40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50]
        )
        expected_elements = np.array([10, 20])

        output_dict = parse_patran_syntax_dict(msg, pound_dict=None)
        assert np.array_equal(output_dict['n'], expected_nodes)
        assert np.array_equal(output_dict['e'], expected_elements)


        # messing with the order a bit
        msg = 'n 1:#  e 2:#:4 junk 1 7 12:#:2 3'
        expected_nodes = np.array([1, 2, 3, 4, 5])
        expected_elements = np.array([2, 6, 10, 14])
        expected_junk = np.array([1, 3, 7, 12, 14, 16, 18, 20])
        pound_dict = {
            'n' : 5,
            'e' : 14,
            'junk' : 20.,
        }

        output_dict = parse_patran_syntax_dict(msg, pound_dict=pound_dict)
        assert np.array_equal(output_dict['n'], expected_nodes)
        assert np.array_equal(output_dict['e'], expected_elements)

        error_msg = 'expected equal; A-B=%s; B-A=%s' % (
            np.setdiff1d(expected_junk, output_dict['junk']),
            np.setdiff1d(output_dict['junk'], expected_junk))
        assert np.array_equal(output_dict['junk'], expected_junk), error_msg

        msg = write_patran_syntax_dict({'e' : [2, 6, 10, 14]})
        assert msg == 'e 2:14:4', 'msg=%r' % msg

        msg = write_patran_syntax_dict({'e' : [1, 2, 6, 10, 14]})
        assert msg == 'e 1 2 6:14:4', 'msg=%r' % msg

        msg = write_patran_syntax_dict(
            {
                'n' : [1, 2, 6, 10, 14],
                'e' : [1, 2, 6, 10, 14],
            },
        )
        assert msg == 'e 1 2 6:14:4 n 1 2 6:14:4', 'msg=%r' % msg

        out = parse_patran_syntax_dict('')
        assert len(out) == 0, 'out=%s' % out

    def test_utils_parse_patran_syntax_dict_2(self):
        """tests parse_patran_syntax_dict"""
        node_sets = "e 1:3 n 2:6:2 Node 10:13 N 15 coord 1:10"
        type_map = {
            'n': 'Node',
            'Node': 'Node',
            'e': 'Element',
            'Elm': 'Element',
            'Element': 'Element',
        }

        data = parse_patran_syntax_dict(node_sets, type_map)
        data_expected = {
            'Element': np.array([1, 2, 3]),
            'Node': np.array([2, 4, 6, 10, 11, 12, 13, 15]),
        }

        data = parse_patran_syntax_dict_map(node_sets, type_map, msg='')
        assert len(data.keys()) == len(data_expected.keys()), 'data.keys=%s data_expected.keys=%s' % (data.keys(), data_expected.keys())
        for key, value in sorted(data.items()):
            assert key in data_expected, 'cant find key=%r' % key
            value_expected = data_expected[key]
            assert np.array_equal(value, value_expected), 'key=%r\nvalue=%r\nexpected=%r' % (key, value, value_expected)

    def test_utils_split_eids_along_nids(self):
        """tests split_eids_along_nids"""
        # 1------2------3     1------2  10-----3
        # |   1  |  4   |     |      |  |      |
        # 4------5------6  -> 4------5  11-----6
        # |   2  |  3   |     |      |  |      |
        # 7------8------9     7------8  12-----9
        #
        model = BDF()
        pid = 10
        model.add_cquad4(1, pid, [7, 8, 5, 4])
        model.add_cquad4(2, pid, [4, 5, 2, 1])

        model.add_cquad4(3, pid, [8, 9, 6, 5])
        model.add_cquad4(4, pid, [6, 5, 2, 3])
        model.add_grid(1, [0., 2., 0.])
        model.add_grid(2, [1., 2., 0.])
        model.add_grid(3, [2., 2., 0.])

        model.add_grid(4, [0., 1., 0.])
        model.add_grid(5, [1., 1., 0.])
        model.add_grid(6, [2., 1., 0.])

        model.add_grid(7, [0., 0., 0.])
        model.add_grid(8, [1., 0., 0.])
        model.add_grid(9, [2., 0., 0.])
        eids = [1, 2]
        nids = [2, 5, 8]
        split_eids_along_nids(model, eids, nids)
        # print(model.nodes)
        # print(model.elements)
        expected_element_nids = {
            1 : [7, 12, 11, 4],
            2 : [4, 11, 10, 1],
            3 : [8, 9, 6, 5],
            4 : [6, 5, 2, 3],
        }
        for eid, elem in model.elements.items():
            nids = elem.node_ids
            assert nids == expected_element_nids[eid]


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
