#pylint: disable=R0201
import struct
import unittest
import numpy as np
from pyNastran.op2.op2_geom import OP2Geom
from pyNastran.op2.tables.geom.geom4 import read_rbe3s_from_idata_fdata, ints_to_secset1s

class TestOP2GeomUnit(unittest.TestCase):
    """lots of small OP2-Geom tests"""
    def test_rbe3(self):
        """
        data = [99           99 123456 1.0    123    44    45  48  49  -1    -3]
        data = [61           71 123456 1.0    123    70    75  77      -1    -3
                62           71 123456 1.0    123    58    59  72      -1    -3]
        data = [1001100 1001100 123456 1.0 123456 10011 10002          -1 -2 -3
                1002500 1002500 123456 1.0 123456 10025 10020          -1 -2 -3]
                eid     refg    refc   wt  c      g     ...
        """
        model = OP2Geom()
        data = [99, 99, 123456, 1.0, 123, 44, 45, 48, 49, -1, -3]
        rbes = read_rbe3s_from_idata_fdata(
            model, np.array(data, dtype='int32'), np.array(data, dtype='float32'))
        assert len(rbes) == 1, rbes

        rbes_expected = [
            ['RBE3', '99', '99', '123456', '1.', '123', '44', '45',
             '48', '49',]
        ]
        for rbe, rbe_expected in zip(rbes, rbes_expected):
            msg = 'rbe:\n%s\nexpected:\n%s' % (rbe.rstrip().split(), rbe_expected)
            assert rbe.rstrip().split() == rbe_expected, msg
        #--------------------------------------------------------------


        data = [61, 71, 123456, 1.0, 123, 70, 75, 77, -1, -3,
                62, 71, 123456, 1.0, 123, 58, 59, 72, -1, -3]
        rbes = read_rbe3s_from_idata_fdata(
            model, np.array(data, dtype='int32'), np.array(data, dtype='float32'))
        assert len(rbes) == 2, rbes
        rbes_expected = [
            ['RBE3', '61', '71', '123456', '1.', '123', '70', '75',
            '77'],
            ['RBE3', '62', '71', '123456', '1.', '123', '58', '59',
            '72'],
        ]
        for rbe, rbe_expected in zip(rbes, rbes_expected):
            msg = 'rbe:\n%s\nexpected:\n%s' % (rbe.rstrip().split(), rbe_expected)
            assert rbe.rstrip().split() == rbe_expected, msg

        #--------------------------------------------------------------
        data = [11, 10, 123456, 1.0, 456, 111, 100, -1, -2, -3,
                25, 50, 123456, 1.0, 456, 125, 103, -1, -2, -3]
        rbes = read_rbe3s_from_idata_fdata(
            model, np.array(data, dtype='int32'), np.array(data, dtype='float32'))
        assert len(rbes) == 2, rbes

        rbes_expected = [
            'RBE3          11              10  123456      1.     456     111     100',
            'RBE3          25              50  123456      1.     456     125     103',
        ]
        for rbe, rbe_expected in zip(rbes, rbes_expected):
            assert rbe.rstrip() == rbe_expected, rbe
        #--------------------------------------------------------------
        data = [407, 4, 123, 1.0, 123, 41201, 41210, 41212, 41221, -1,
                -0.25, 123, 41200, 41202, 41220, 41222, -1, -2, -3, 0.0,
                408, 4, 456, 1.0, 123, 41201, 41210, 41212, 41221, -1,
                1.0, 123, 41200, 41202, 41220, 41222, -1, -2, -3, 0.0]
        rbes = read_rbe3s_from_idata_fdata(
            model, np.array(data, dtype='int32'), np.array(data, dtype='float32'))
        assert len(rbes) == 2, rbes

    def test_group(self):
        """reads a GROUP card"""
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2.op2_reader.factor = 1
        op2.idtype = 'int32'
        op2.idtype8 = 'int32'
        op2._uendian = '<'
        data = (17400, 174, 616,
                55, 0,
                -5, 90011, -1,
                -1,
                65, 0,
                -5, 90012, -1,
                -1,
                75, 0,
                -5, 90013, -1,
                -1)
        data_bytes1 = struct.pack(f'{len(data)}i', *data)
        op2.reader_edt.read_group(data_bytes1, 12)

        data2 = (
            17400, 174, 616,
            111, 5, b'THIS IS GROUP 111   ',
            -2, 5, b'THIS IS METADATA', -1,
            -5, 1, 0, 10, -1,
            -1)
        data_bytes2 = struct.pack(b'5i 20s 2i 16s 7i', *data2)
        op2.reader_edt.read_group(data_bytes2, 12)

        data3 = (17400, 174, 616,
                 55, 0,
                 -5, 90011, -1,
                 -1,
                 65, 0,
                 -5, 90012, -1,
                 -1,
                 75, 0,
                 -5, 90013, -1,
                 -1)
        data_bytes3 = struct.pack(f'{len(data)}i', *data3)
        op2.reader_edt.read_group(data_bytes3, 12)
        #print('done...')

    def test_uset1(self):
        """tests USET1"""
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2.op2_reader.factor = 1
        op2.idtype = 'int32'
        op2.idtype8 = 'int32'
        op2.fdtype8 = 'float32'
        op2._uendian = '<'
        data = (2110, 21, 194,
                2.0, 123456, 0, 44, 45, 48, 49, -1)
        data_bytes = struct.pack(b'3i f 7i', *data)
        op2.reader_geom4.read_uset1(data_bytes, 12)


        data_bytes = struct.pack(b'3i f 7i', *data)
        op2.reader_geom4.read_uset1(data_bytes, 12)

    def test_nsml1_nx(self):
        """tests NSML1-NX"""
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2.idtype8 = 'int32'
        op2.fdtype8 = 'float32'
        op2._uendian = '<'

        fmt1 = (b'<3i ' +
                b'i 8s f ' + b'2i8s2i ' * 4 + b' i ' +
                b'i 8s f ' + b'2i8s2i ' * 7 + b' i')
        data = (
            3701, 37, 995,
            1, b'ELEMENT ', 466.2,
            3, 249311, b'THRU    ', 250189, -1,
            3, 250656, b'THRU    ', 251905, -1,
            3, 270705, b'THRU    ', 275998, -1,
            3, 332687, b'THRU    ', 334734, -1,
            -2,

            2, b'ELEMENT ', 77.7,
            3, 225740, b'THRU    ', 227065, -1,
            3, 227602, b'THRU    ', 228898, -1,
            3, 229435, b'THRU    ', 230743, -1,
            3, 231280, b'THRU    ', 233789, -1,

            3, 233922, b'THRU    ', 235132, -1,
            3, 235265, b'THRU    ', 236463, -1,
            3, 338071, b'THRU    ', 341134, -1,
            -2)
        data_bytes = struct.pack(fmt1, *data)
        op2.reader_ept.read_nsml1_nx(data_bytes, 12)

    def test_seelt(self):
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2.idtype8 = 'int32'
        #op2.fdtype8 = 'float32'
        #op2._uendian = '<'

        data = (
            7902, 79, 302,
            5, 24, -1,
            66, 662001, 662003, 662007, 662019, -1,
            67, 672001, 672008, 672015, -1,
            68, 682001, 682019, -1)
        fmt1 = b'i' * len(data)
        data_bytes = struct.pack(fmt1, *data)
        op2.reader_geom1._read_seelt(data_bytes, 12)

    def test_seset(self):
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2.idtype8 = 'int32'
        data = (
            5601, 56, 296,
            1, 33, 34, 37, 38, -1,
            1, 93, -98, -1,
            7, 1, -8, -1)
        fmt1 = b'i' * len(data)
        data_bytes = struct.pack(fmt1, *data)
        op2.reader_geom1._read_seset(data_bytes, 12)

    def test_snorm(self):
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        #op2.idtype8 = 'int32'
        op2._endian = b'<'
        op2.op2_reader.factor = 1
        data = (5678, 71, 475,
                1059, 10, 0.0, 0.2, 0.0,
                -1059, 101000001, 0.0, 0.2, 0.0,
                )
        fmt1 = b'3i ' + b'2i3f ' * 2
        data_bytes = struct.pack(fmt1, *data)
        op2.reader_geom1._read_snorm(data_bytes, 12)

    def test_read_grid_8(self):
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2._endian = b'<'
        op2.op2_reader.factor = 1
        data = (
            4501, 45, 1,
            # nid, cp, x1, x2, x3, cd, ps, seid
            1, 0, 1., 0., 0., 1, 0, 0,
            2, 0, 2., 0., 0., 1, 0, 0,
            3, 0, 3., 0., 0., 1, 0, 0,
        )
        fmt = b'<3i ' + b'2i 3f 3i ' * 3
        data_bytes3 = struct.pack(fmt, *data)
        assert len(data_bytes3) == 108, len(data_bytes3)

        op2.table_name = b'GEOM1'
        op2.reader_geom1._read_grid(data_bytes3, 12)

        op2.table_name = b'GEOM1N'
        with self.assertRaises(AssertionError):
            op2.reader_geom1._read_grid_11(data_bytes3, 12)

        #-----------------------------------
    def test_read_grid_11(self):
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2._endian = b'<'
        op2.op2_reader.factor = 1
        data = (
            4501, 45, 1,
            # nid, cp, x1, x2, x3, cd, ps, seid
            1, 0, 1., 0., 0., 1, 0, 0,
            2, 0, 2., 0., 0., 1, 0, 0,
            3, 0, 3., 0., 0., 1, 0, 0,
        )
        fmt = b'<3i ' + b'2i 3d 3i ' * 3
        data_bytes = struct.pack(fmt, *data)
        assert len(data_bytes) == 144, len(data_bytes)

        op2.table_name = b'GEOM1'
        with self.assertRaises(AssertionError):
            op2.reader_geom1._read_grid(data_bytes, 12)

        op2.table_name = b'GEOM1N'
        op2.reader_geom1._read_grid(data_bytes, 12)

    def test_extrn(self):
        """reads an EXTRN"""
        op2 = OP2Geom(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
        op2.idtype8 = 'int32'
        #op2.fdtype8 = 'float32'
        #op2._uendian = '<'

        data = (
            1627, 16, 463,
            1, 123456, 2, 123456, 3, 123456, 4, 123456, 100001, 1, 100002, 1, 100003, 1, 100004, 1,
            -1, -1)
        fmt1 = b'i' * len(data)
        data_bytes = struct.pack(fmt1, *data)
        op2.reader_geom1._read_extrn(data_bytes, 12)

        # any sorted DOF 1-6 combination is valid, not just a small subset
        # (e.g. 456, 1234, 0); these must not raise an AssertionError (issue #876)
        data2 = (
            1627, 16, 463,
            1, 456, 2, 1234, 3, 123456, 4, 0,
            -1, -1)
        fmt2 = b'i' * len(data2)
        data_bytes2 = struct.pack(fmt2, *data2)
        op2.reader_geom1._read_extrn(data_bytes2, 12)
        assert len(op2.asets) == 2, op2.asets

    def test_ints_to_secset1s(self):
        ints_to_secset1s('SECSET1', [61,  123456,    1, 610101, 610124])
        ints_to_secset1s('SECSET1', [100,    123,    0,     41,     42,  -1,
                                     200,    123,    0,     35,     36,  -1])
        ints_to_secset1s('SECSET1', [ 1, 123456,    1,   1001,   1006,
                                      1, 123456,    0,   1066,     -1])

    def test_cbar_cbeam_map_offt(self):
        """Tests OP2 GEOM2 CBAR/CBEAM FE bitmask decoding to OFFT."""
        from pyNastran.op2.tables.geom.geom2 import _map_offt, BAR_FE_MAP
        # Verified directly against Simcenter NX Nastran 2412 OP2 GEOM2 output
        expected = {
            0: 'GGG', 1: 'GGG', 2: 'GGG',
            4: 'GOG', 5: 'GOG', 6: 'GOG',
            8: 'GBG', 9: 'GBG', 10: 'GBG',
            16: 'GGO', 17: 'GGO', 18: 'GGO',
            20: 'GOO', 21: 'GOO', 22: 'GOO',
            25: 'GBO', 33: 'GGB', 34: 'GGB', 37: 'GOB',
            41: 'GBB', 42: 'GBB',
            64: 'BGG', 65: 'BGG', 66: 'BGG',
            69: 'BOG', 73: 'BBG',
            81: 'BGO', 85: 'BOO', 86: 'BOO',
            89: 'BBO', 97: 'BGB', 101: 'BOB', 105: 'BBB',
        }
        for fe, offt in expected.items():
            self.assertEqual(_map_offt(fe), offt, f'fe={fe}')
            self.assertEqual(BAR_FE_MAP[fe], offt, f'BAR_FE_MAP[{fe}]')
        for bad_fe in (-1, 12, 48, 128, 256):
            with self.assertRaises(KeyError):
                _map_offt(bad_fe)

    def test_casecc_lcc_and_tail(self):
        """Tests CASECC LCC=600/1000/1200 without warning and SET/PARAM tail parsing (32/64-bit)."""
        from types import SimpleNamespace
        from pyNastran.op2.tables.geom.subcase import set_casecc

        warnings: list[str] = []
        dummy = SimpleNamespace(log=SimpleNamespace(warning=warnings.append))

        # 32-bit MSC LCC=1000 with SET (including THRU and internal >= 1e8) and PARA (char, int, float32, float64)
        header = np.zeros(1000, dtype='<i4')
        header[0] = 7        # subcase_id
        header[165] = 1000   # LCC = nwords_to_lsem
        # SET 2 (len 3: 1009, -1011, 1019) + internal SET 100000001 (len 2)
        tail_parts = [
            struct.pack('<5i', 2, 3, 1009, -1011, 1019),
            struct.pack('<2i', 100000001, 2) + b'MATK    ',
            # PARA char: PARAM,AUTOMSET,YES
            b'PARA' + struct.pack('<2i', 8, 3) + b'PARAM   AUTOMSETYES     ' + struct.pack('<i', -1),
            # PARA int: PARAM,POST,-1
            b'PARA' + struct.pack('<2i', 8, 2) + b'PARAM   POST    ' + struct.pack('<3i', -1, -1, -1),
            # PARA float32: PARAM,WTMASS,0.5
            b'PARA' + struct.pack('<2i', 8, 2) + b'PARAM   WTMASS  ' + struct.pack('<ifi', -2, 0.5, -1),
            # PARA float64 (parlen=9): PARAM,GRDPNT,2.25
            b'PARA' + struct.pack('<2i', 9, 2) + b'PARAM   GRDPNT  ' + struct.pack('<idi', -4, 2.25, -1),
        ]
        data32 = header.tobytes() + b''.join(tail_parts)
        sc = set_casecc(dummy, data32, np.dtype('<i4'), np.dtype('<f4'), size=4, nastran_format='msc')
        self.assertEqual(warnings, [])
        self.assertEqual(sc.id, 7)
        self.assertEqual(sc.params['SET 2'][0], [1009, 1010, 1011, 1019])
        self.assertNotIn('SET 100000001', sc.params)
        self.assertEqual(sc.params['PARAM,AUTOMSET'][0], 'PARAM,AUTOMSET,YES')
        self.assertEqual(sc.params['PARAM,POST'][0], 'PARAM,POST,-1')
        self.assertEqual(sc.params['PARAM,WTMASS'][0], 'PARAM,WTMASS,0.5')
        self.assertEqual(sc.params['PARAM,GRDPNT'][0], 'PARAM,GRDPNT,2.25')

        # 64-bit NX LCC=1200 with SET + PARA int (INT64_MAX terminator)
        header64 = np.zeros(1200, dtype='<i8')
        header64[0] = 3
        header64[165] = 1200
        tail64 = (
            struct.pack('<4q', 10, 2, 5, -7)
            + b'PARA    '
            + struct.pack('<2q', 8, 2)
            + b'PARA    M       POST            '
            + struct.pack('<3q', -1, 1, 9223372036854775807)
        )
        data64 = header64.tobytes() + tail64
        sc64 = set_casecc(dummy, data64, np.dtype('<i8'), np.dtype('<f8'), size=8, nastran_format='nx')
        self.assertEqual(warnings, [])
        self.assertEqual(sc64.id, 3)
        self.assertEqual(sc64.params['SET 10'][0], [5, 6, 7])
        self.assertEqual(sc64.params['PARAM,POST'][0], 'PARAM,POST,1')

    def test_stop_on_unparsed_geom_card(self):
        """Tests stop_on_unparsed_geom_card for both op2 and op2v OP2Geom."""
        from pyNastran.op2v.op2_geom import OP2Geom as OP2vGeom

        for cls in (OP2Geom, OP2vGeom):
            op2 = cls(make_geom=True, debug=False, log=None, debug_file=None, mode='msc')
            self.assertFalse(op2.stop_on_unparsed_geom_card)
            op2.read_mode = 2
            op2.struct_3i = struct.Struct('<3i')
            op2.table_name = b'GEOM1'
            op2.isubtable = -3

            # 1) unknown key not in mapper
            unknown_data = struct.pack('<5i', 99999, 99, 999, 1, 2)
            self.assertEqual(op2._read_geom_4({}, unknown_data, len(unknown_data)), 12)

            op2.stop_on_unparsed_geom_card = True
            with self.assertRaises(NotImplementedError):
                op2._read_geom_4({}, unknown_data, len(unknown_data))

            # 2) known key mapped to _read_fake
            fake_mapper = {(1234, 12, 34): ['FAKECARD', op2._read_fake]}
            fake_data = struct.pack('<5i', 1234, 12, 34, 1, 2)
            op2.stop_on_unparsed_geom_card = False
            self.assertEqual(op2._read_geom_4(fake_mapper, fake_data, len(fake_data)), len(fake_data))

            op2.stop_on_unparsed_geom_card = True
            with self.assertRaises(NotImplementedError):
                op2._read_geom_4(fake_mapper, fake_data, len(fake_data))

            # 3) known key mapped to _read_fake_nx
            fake_nx_mapper = {(1235, 12, 35): ['FAKENXCARD', op2._read_fake_nx]}
            fake_nx_data = struct.pack('<5i', 1235, 12, 35, 1, 2)
            op2.stop_on_unparsed_geom_card = False
            self.assertEqual(op2._read_geom_4(fake_nx_mapper, fake_nx_data, len(fake_nx_data)), len(fake_nx_data))

            op2.stop_on_unparsed_geom_card = True
            with self.assertRaises(NotImplementedError):
                op2._read_geom_4(fake_nx_mapper, fake_nx_data, len(fake_nx_data))

    def test_chexal_cpental_cload_contact(self):
        """Tests CHEXAL, CPENTAL, CLOAD (op2 & op2v) and NX CONTACT cards (op2)."""
        from pyNastran.op2v.op2_geom import OP2Geom as OP2vGeom

        # 1) CHEXAL & CPENTAL in both op2 and op2v
        chexal_data = struct.pack('<26i', 7708, 77, 9944, 3, 2, 0,
                                  1, 2, 4, 3, 15, 16, 18, 17, *([0] * 12))
        cpental_data = struct.pack('<21i', 7108, 71, 9943, 1, 2, 0,
                                   1, 2, 4, 5, 6, 8, *([0] * 9))
        cload_data = struct.pack('<3i i 2f i 2i', 6201, 62, 143,
                                 600, 1.0, 2.5, 666, -1, -1)

        for cls in (OP2Geom, OP2vGeom):
            op2 = cls(make_geom=True, debug=False, mode='nx')
            op2.stop_on_unparsed_geom_card = True
            op2.read_mode = 2
            op2.struct_3i = struct.Struct('<3i')
            op2.idtype8 = 'int32'
            op2.fdtype8 = 'float32'
            op2._endian = b'<'
            op2.table_name = b'GEOM2'
            op2.isubtable = -3
            self.assertEqual(op2.reader_geom2.read_geom2_4(chexal_data, len(chexal_data)), len(chexal_data))
            self.assertEqual(op2.reader_geom2.read_geom2_4(cpental_data, len(cpental_data)), len(cpental_data))
            op2.table_name = b'EDT'
            self.assertEqual(op2.reader_edt.read_edt_4(cload_data, len(cload_data)), len(cload_data))
            self.assertEqual(op2.card_count['CHEXA'], 1)
            self.assertEqual(op2.card_count['CPENTA'], 1)
            self.assertEqual(op2.card_count['CLOAD'], 1)

        # 2) NX CONTACT cards in op2
        op2 = OP2Geom(make_geom=True, debug=False, mode='nx')
        op2.stop_on_unparsed_geom_card = True
        op2.read_mode = 2
        op2.struct_3i = struct.Struct('<3i')
        op2.idtype8 = 'int32'
        op2.fdtype8 = 'float32'
        op2._endian = b'<'
        op2.table_name = b'CONTACTS'
        op2.isubtable = -3

        bsurf_data = struct.pack('<8i', 724, 7, 441, 1, 10, 11, 12, -1)
        blseg_data = struct.pack('<8i', 224, 2, 436, 2, 20, 21, 22, -1)
        bgadd_data = struct.pack('<6i', 8810, 88, 603, 100, 101, -1)
        bgset_data = struct.pack('<3i 3i f i f i', 1224, 12, 446, 101, 1, 2, 1.5, 0, 0.01, -1)
        bctset5_data = struct.pack('<3i 3i 3f i', 7410, 74, 591, 50, 1, 2, 0.1, 0.0, 0.6, -1)
        bctset6_data = struct.pack('<3i 3i 3f 2i', 7410, 74, 591, 51, 1, 2, 0.3, 0.0, 0.01, 0, -1)
        bcrpara_data = struct.pack('<3i 2i f 2i', 7710, 77, 594, 1, 1, 0.0, 1, 0)

        for blob in (bsurf_data, blseg_data, bgadd_data, bgset_data, bctset5_data, bctset6_data, bcrpara_data):
            self.assertEqual(op2.reader_contact.read_contact_4(blob, len(blob)), len(blob))
        self.assertEqual(op2.bsurf[1].eids, [10, 11, 12])
        self.assertEqual(op2.blseg[2].nodes, [20, 21, 22])
        self.assertEqual(op2.bgadds[100].glue_id, 100)
        self.assertEqual(op2.bgadds[100].contact_sets, [101])
        self.assertEqual(op2.bgsets[101].sids, [1])
        self.assertEqual(op2.bctsets[50].sids, [1])
        self.assertEqual(op2.bctsets[51].sids, [1])
        self.assertEqual(op2.bcrparas[1].surf, 'TOP')

    def test_real_models_stop_on_unparsed_geom_card(self):
        """End-to-end check that newly supported cards parse with stop_on_unparsed_geom_card=True."""
        from pathlib import Path
        import tempfile
        import pyNastran
        from pyNastran.op2.op2_geom import read_op2_geom
        from pyNastran.op2v.op2_geom import read_op2_geom as read_op2v_geom

        models = Path(pyNastran.__path__[0]).parent / 'models'
        for fn in (read_op2_geom, read_op2v_geom):
            for rel in (
                'msc/cantilever_2014.1.op2',
                'nx/composite_solids/test.op2',
            ):
                fn(str(models / rel), validate=False, xref=False, debug=False,
                   stop_on_unparsed_geom_card=True)

        for rel in (
            'nx/glue/n401gsh01.op2',
            'other/conedg01e.op2',
        ):
            read_op2_geom(str(models / rel), validate=False, xref=False, debug=False,
                          stop_on_unparsed_geom_card=True)

        # Synthetic 32- and 64-bit OP2 written by pyNastran covering hyperelastic,
        # FORCE2, MATT*/MATS1, TABLE*, and CONTACT cards
        synth = OP2Geom(mode='nx', debug=False)
        synth.add_cord2r(1, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        synth.add_cord2c(2, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        synth.add_cord2s(3, [0., 0., 0.], [0., 0., 1.], [1., 0., 0.])
        for nid, xyz in (
            (1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [1., 1., 0.]), (4, [0., 1., 0.]),
            (5, [0., 0., 1.]), (6, [1., 0., 1.]), (7, [1., 1., 1.]), (8, [0., 1., 1.]),
            (9, [0.5, 0., 0.]), (10, [1., 0.5, 0.]), (11, [0.5, 1., 0.]), (12, [0., 0.5, 0.]),
        ):
            synth.add_grid(nid, xyz)
        synth.add_mat1(1, 3.0e7, None, 0.3, rho=0.28)
        synth.add_mat4(2, k=10.0, cp=1.0, rho=0.1)
        synth.add_mathp(3, a10=1.0, a01=0.5, d1=0.01)
        synth.add_tablem1(11, [0., 100.], [1.0, 0.9])
        synth.add_tablem2(12, 0.0, [0., 100.], [1.0, 0.8])
        synth.add_tablem3(13, 0.0, 1.0, [0., 100.], [1.0, 0.7])
        synth.add_tablem4(14, 0.0, 1.0, 0.0, 100.0, [1.0, 0.1])
        synth.add_tabled1(15, [0., 10.], [1.0, 1.0])
        synth.add_matt1(1, e_table=11)
        synth.add_matt4(2, k_table=12)
        synth.add_mats1(1, 'PLASTIC', 0.1, 1, 1, 100.0, None, tid=11)
        synth.add_pbar(1, 1, A=1.0, i1=0.1, i2=0.1, j=0.1)
        synth.add_pshell(2, mid1=1, t=0.1)
        synth.add_psolid(3, 1)
        synth.add_plplane(4, 3)
        synth.add_cbar(1, 1, [1, 2], [0., 1., 0.], None)
        synth.add_chexa(2, 3, [1, 2, 3, 4, 5, 6, 7, 8])
        synth.add_cpenta(3, 3, [1, 2, 3, 5, 6, 7])
        synth.add_ctetra(4, 3, [1, 2, 3, 5])
        synth.add_cquad(5, 4, [1, 2, 3, 4, 9, 10, 11, 12, None])
        synth.add_cquad8(6, 2, [1, 2, 3, 4, 9, 10, 11, 12])
        synth.add_ctria6(7, 2, [1, 2, 3, 9, 10, 11])
        synth.add_cquadr(8, 2, [1, 2, 3, 4])
        synth.add_ctriar(9, 2, [1, 2, 3])
        synth.add_force(10, 2, 100.0, [1., 0., 0.])
        synth.add_force2(10, 2, 50.0, 1, 2, 3, 4)
        synth.add_grav(10, 9.81, [0., 0., -1.])
        synth.add_pload4(10, [8], [1.0, None, None, None])
        synth.add_load(11, 1.0, [1.0], [10])
        synth.add_temp(12, {1: 20.0, 2: 25.0})
        synth.add_tempd(12, 20.0)
        synth.add_spc(20, [1], ['123456'], [0.0])
        synth.add_spc1(21, '123', [4])
        synth.add_spcadd(22, [20, 21])
        synth.add_spcd(10, [2], ['1'], [0.01])
        synth.add_nlparm(30, ninc=10)
        synth.add_freq1(40, 1.0, 1.0, 5)
        synth.add_rload2(50, 10, tb=15)
        synth.add_bctset(60, [1], [2], [0.1], [0.0], [0.5])

        with tempfile.TemporaryDirectory() as tmpdir:
            for size in (4, 8):
                op2_filename = Path(tmpdir) / f'synth_geom_{size}.op2'
                synth.write_op2(str(op2_filename), size=size)
                for fn in (read_op2_geom, read_op2v_geom):
                    m_out = fn(str(op2_filename), validate=False, xref=False, debug=False,
                               stop_on_unparsed_geom_card=True)
                    self.assertEqual(m_out.card_count['PLPLANE'], 1)
                    self.assertEqual(m_out.card_count['MATHP'], 1)
                    self.assertEqual(m_out.card_count['NLPARM'], 1)

        # Verify IPLANE, ACPNVEL, ACPOLE1, ACPOLE2 parse cleanly on real NX acoustic OP2s
        m_box = read_op2_geom(str(models / 'nx/acoustic/acoustic_box_aml_femao108.op2'),
                              validate=False, xref=False, debug=False)
        self.assertEqual(m_box.card_count['IPLANE'], 1)
        self.assertEqual(m_box.card_count['ACPOLE1'], 1)
        self.assertEqual(m_box.card_count['ACPOLE2'], 1)

        m_duct = read_op2_geom(str(models / 'nx/acoustic/acoustic_duct_loads108.op2'),
                               validate=False, xref=False, debug=False)
        self.assertEqual(m_duct.card_count['ACPNVEL'], 1)
        self.assertEqual(m_duct.card_count['ACPOLE1'], 1)
        self.assertEqual(m_duct.card_count['ACPOLE2'], 1)

        m_duct_v = read_op2v_geom(str(models / 'nx/acoustic/acoustic_duct_loads108.op2'),
                                  validate=False, xref=False, debug=False)
        self.assertEqual(m_duct_v.card_count['ACPNVEL'], 1)
        self.assertEqual(m_duct_v.card_count['ACPOLE1'], 1)
        self.assertEqual(m_duct_v.card_count['ACPOLE2'], 1)

if __name__ == '__main__':  # pragma: no cover
    unittest.main()
