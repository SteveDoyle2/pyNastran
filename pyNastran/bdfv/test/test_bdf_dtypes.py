"""Unit tests for BDF(idtype=..., fdtype=...) and NastranV dtype propagation."""
from __future__ import annotations

from io import StringIO
import tempfile
import pathlib
import unittest

import numpy as np

from pyNastran.bdf.field_writer_16 import print_card_16
from pyNastran.bdfv.bdf import BDF, read_bdf


def _make_sample_bdf_text() -> str:
    cards = [
        ['CORD2R', 1, 0, 0., 0., 0., 0., 0., 1., 1., 0., 0.],
        ['GRID', 1, 0, 0., 0., 0.],
        ['GRID', 2, 1, 1., 0., 0.],
        ['GRID', 3, 0, 1., 1., 0.],
        ['GRID', 4, 0, 0., 1., 0.],
        ['GRID', 5, 0, 0., 0., 1.],
        ['CQUAD4', 1, 1, 1, 2, 3, 4],
        ['CTRIA3', 2, 1, 1, 2, 3],
        ['CBAR', 3, 2, 1, 2, 0., 1., 0.],
        ['CBEAM', 4, 3, 1, 2, 0., 1., 0.],
        ['CROD', 5, 4, 1, 2],
        ['CTETRA', 6, 5, 1, 2, 3, 5],
        ['CONM2', 7, 1, 0, 1.5],
        ['PSHELL', 1, 1, 0.1],
        ['PBAR', 2, 1, 1.0, 0.5, 0.5, 0.2],
        ['PBEAM', 3, 1, 1.0, 0.5, 0.5, 0.0, 0.2],
        ['PROD', 4, 1, 1.0],
        ['PSOLID', 5, 1],
        ['MAT1', 1, 3.0e7, None, 0.3, 0.1],
        ['FORCE', 1, 1, 0, 100., 1., 0., 0.],
        ['PLOAD4', 1, 1, 10.0],
        ['SPC1', 1, 123456, 1],
    ]
    return (
        'SOL 101\nCEND\nBEGIN BULK\n'
        + ''.join(print_card_16(card) for card in cards)
        + 'ENDDATA\n'
    )


class TestBDFDtypes(unittest.TestCase):
    def test_bdf_default_dtypes(self):
        model = BDF(debug=False)
        self.assertEqual(model.idtype, 'int64')
        self.assertEqual(model.fdtype, 'float64')
        self.assertEqual(model.grid.xyz.dtype, np.float64)
        self.assertEqual(model.grid.node_id.dtype, np.int64)
        self.assertEqual(model.mat1.E.dtype, np.float64)

    def test_bdf_float32_int32_empty_and_parsed(self):
        bdf_text = _make_sample_bdf_text()
        model = BDF(debug=False, idtype='int32', fdtype='float32')
        self.assertEqual(model.idtype, 'int32')
        self.assertEqual(model.fdtype, 'float32')

        # Empty (cleared) cards already respect fdtype
        for card in model._cards_to_setup:
            for attr_name, val in card.__dict__.items():
                if isinstance(val, np.ndarray) and np.issubdtype(val.dtype, np.floating):
                    self.assertEqual(
                        val.dtype, np.float32,
                        f'Empty {card.type}.{attr_name} has dtype {val.dtype}, expected float32',
                    )

        model.read_bdf(StringIO(bdf_text), xref=True)

        # All populated floating-point arrays follow float32
        for card in model._cards_to_setup:
            if card.n == 0:
                continue
            for attr_name, val in card.__dict__.items():
                if isinstance(val, np.ndarray) and np.issubdtype(val.dtype, np.floating):
                    self.assertEqual(
                        val.dtype, np.float32,
                        f'Parsed {card.type}.{attr_name} has dtype {val.dtype}, expected float32',
                    )

        self.assertEqual(model.grid.node_id.dtype, np.int32)
        self.assertEqual(model.grid.xyz.dtype, np.float32)
        self.assertEqual(model.grid.xyz_cid0().dtype, np.float32)
        self.assertEqual(model.coord.coord_id.dtype, np.int32)
        self.assertEqual(model.coord.origin.dtype, np.float32)
        self.assertEqual(model.cquad4.element_id.dtype, np.int32)
        self.assertEqual(model.cquad4.nodes.dtype, np.int32)
        self.assertEqual(model.cquad4.area().dtype, np.float32)
        self.assertEqual(model.mat1.E.dtype, np.float32)
        self.assertEqual(model.pshell.t.dtype, np.float32)
        self.assertEqual(model.force.mag.dtype, np.float32)

    def test_bdf_float64_int64_parsed(self):
        bdf_text = _make_sample_bdf_text()
        model = read_bdf(StringIO(bdf_text), debug=False, idtype='int64', fdtype='float64')
        self.assertEqual(model.idtype, 'int64')
        self.assertEqual(model.fdtype, 'float64')
        for card in model._cards_to_setup:
            if card.n == 0:
                continue
            for attr_name, val in card.__dict__.items():
                if isinstance(val, np.ndarray) and np.issubdtype(val.dtype, np.floating):
                    self.assertEqual(
                        val.dtype, np.float64,
                        f'Parsed {card.type}.{attr_name} has dtype {val.dtype}, expected float64',
                    )
        self.assertEqual(model.grid.xyz_cid0().dtype, np.float64)
        self.assertEqual(model.grid.node_id.dtype, np.int64)
        self.assertEqual(model.coord.coord_id.dtype, np.int64)

    def test_int32_overflow_upgrades_to_int64(self):
        big_id = 3_000_000_000
        cards = [
            ['GRID', 1, 0, 0., 0., 0.],
            ['GRID', 2, 0, 1., 0., 0.],
            ['SPOINT', big_id],
            ['CBUSH', 1, 1, 1, big_id, 0., 1., 0.],
            ['PBUSH', 1, 'K', 1.0],
        ]
        bdf_text = (
            'SOL 101\nCEND\nBEGIN BULK\n'
            + ''.join(print_card_16(card) for card in cards)
            + 'ENDDATA\n'
        )
        model = BDF(debug=False, idtype='int32', fdtype='float32')
        model.read_bdf(StringIO(bdf_text), xref=True)
        self.assertEqual(model.idtype, 'int64')
        self.assertEqual(model.fdtype, 'float32')
        self.assertEqual(model.spoint.ids.dtype, np.int64)
        self.assertEqual(model.cbush.nodes.dtype, np.int64)
        self.assertEqual(model.grid.xyz.dtype, np.float32)

    def test_nastran_io3_uses_int32_float32(self):
        from pyNastran.bdfv.nastran_io3 import NastranV

        nv = NastranV(None)
        self.assertEqual(nv.idtype, 'int32')
        self.assertEqual(nv.fdtype, 'float32')
        self.assertEqual(nv.model.idtype, 'int32')
        self.assertEqual(nv.model.fdtype, 'float32')

        bdf_text = _make_sample_bdf_text()
        with tempfile.TemporaryDirectory() as tmpdir:
            bdf_path = pathlib.Path(tmpdir) / 'sample.bdf'
            bdf_path.write_text(bdf_text, encoding='utf-8')
            model = nv.get_bdf_geometry(bdf_path)
            self.assertEqual(model.idtype, 'int32')
            self.assertEqual(model.fdtype, 'float32')
            self.assertEqual(model.grid.node_id.dtype, np.int32)
            self.assertEqual(model.grid.xyz.dtype, np.float32)
            self.assertEqual(model.grid.xyz_cid0().dtype, np.float32)
            self.assertEqual(model.cquad4.element_id.dtype, np.int32)
            self.assertEqual(model.mat1.E.dtype, np.float32)

            # Explicit override works
            model64 = nv.get_bdf_geometry(bdf_path, idtype='int64', fdtype='float64')
            self.assertEqual(model64.idtype, 'int64')
            self.assertEqual(model64.fdtype, 'float64')
            self.assertEqual(model64.grid.node_id.dtype, np.int64)
            self.assertEqual(model64.grid.xyz.dtype, np.float64)


if __name__ == '__main__':
    unittest.main()
