"""
Vectorized vs scalar (use_vector=False) readers for complex SORT1 results:
 - CBAR force (num_wide=17)
 - CBUSH force (num_wide=13)
 - grid point forces (num_wide=16)
 - CTRIA3 / CQUAD4-bilinear stress with von Mises (OESVM1; 17 words per layer pair)

Each result is built with add_freq_case, written with write_op2 and read back
with both readers.
"""
from __future__ import annotations
import os
import tempfile
import unittest
from typing import Any, Callable

import numpy as np
from cpylog import SimpleLogger

from pyNastran.op2.op2 import OP2
from pyNastran.op2.tables.oef_forces.oef_complex_force_objects import (
    ComplexCBarForceArray, ComplexCBushForceArray)
from pyNastran.op2.tables.ogf_gridPointForces.ogf_objects import ComplexGridPointForcesArray
from pyNastran.op2.tables.oes_stressStrain.complex.oes_plates_vm import ComplexPlateVMStressArray


def _complex_data(shape: tuple[int, ...], seed: int) -> np.ndarray:
    """random complex64 data"""
    rng = np.random.default_rng(seed)
    data = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    return data.astype('complex64')


def _read_both(op2_filename: str,
               get_slot: Callable[[OP2], dict],
               is_magnitude_phase: bool=False) -> tuple[Any, Any]:
    """reads the result with the vectorized and the scalar reader"""
    objs = []
    for use_vector in (True, False):
        model = OP2(log=SimpleLogger('error'))
        model.use_vector = use_vector
        if is_magnitude_phase:
            # reinterpret the real/imag data as mag/phase, so both readers
            # take the polar_to_real_imag path
            model.is_magnitude_phase = lambda: True
        model.read_op2(op2_filename, build_dataframe=False)
        objs.append(get_slot(model)[1])
    return objs[0], objs[1]


class TestVectorizedComplex(unittest.TestCase):
    """
    Tests
    -----
    - real/imag: both readers return exactly the data that was written
      (complex64 in, complex64 out; no tolerance)
    - mag/phase: the vectorized reader matches the scalar reader to a
      relative error of 1e-6 (both do the trig in float64; it's bitwise
      equal on Windows, but numpy's vs libm's cos/sin can differ by an ulp)

    """
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def _round_trip(self, name: str, obj: Any,
                    set_slot: Callable[[OP2], dict],
                    get_slot: Callable[[OP2], dict],
                    check: Callable[[Any], None]) -> None:
        """write obj, then check both readers (real/imag and mag/phase)"""
        model = OP2(log=SimpleLogger('error'), mode='msc')
        set_slot(model)[1] = obj
        op2_filename = os.path.join(self.tmp_dir.name, f'{name}.op2')
        model.write_op2(op2_filename)

        vector, scalar = _read_both(op2_filename, get_slot)
        for read_obj in (vector, scalar):
            self.assertEqual(type(read_obj), type(obj))
            check(read_obj)

        vector, scalar = _read_both(op2_filename, get_slot, is_magnitude_phase=True)
        assert not np.allclose(vector.data, obj.data)  # it was reinterpreted
        np.testing.assert_allclose(vector.data, scalar.data, rtol=1e-6,
                                   atol=1e-6 * np.abs(scalar.data).max())

    def test_complex_element_forces(self) -> None:
        """CBAR (8 complex terms) and CBUSH (6 complex terms) forces; 50 elements, 3 freqs"""
        freqs = np.array([1., 10., 100.], dtype='float32')
        element = np.arange(1, 51, dtype='int32') * 3
        cases = [
            ('cbar', ComplexCBarForceArray, 'CBAR', 8, 'cbar_force'),
            ('cbush', ComplexCBushForceArray, 'CBUSH', 6, 'cbush_force'),
        ]
        for name, cls, element_name, ncols, slot_name in cases:
            data = _complex_data((3, 50, ncols), seed=ncols)
            obj = cls.add_freq_case('OEF1X', element_name, element, data, 1, freqs)

            def check(read_obj: Any) -> None:
                assert np.array_equal(read_obj.element, element)
                assert np.array_equal(read_obj._times, freqs)
                assert np.array_equal(read_obj.data, data)

            slot = lambda model, slot_name=slot_name: getattr(model.op2_results.force, slot_name)
            self._round_trip(name, obj, slot, slot, check)

    def test_complex_grid_point_forces(self) -> None:
        """complex GPFORCE; 60 rows (node, element, name), 3 freqs"""
        nrows = 60
        freqs = np.array([1., 10., 100.], dtype='float32')
        node_element = np.column_stack([np.arange(nrows) // 3 + 1,
                                        np.arange(nrows) % 7]).astype('int32')
        names_all = np.array(['*TOTALS*', 'APP-LOAD', 'F-OF-SPC', 'BAR     ', 'ROD     '], dtype='U8')
        element_names = names_all[np.arange(nrows) % len(names_all)]
        data = _complex_data((3, nrows, 6), seed=1)
        obj = ComplexGridPointForcesArray.add_freq_case(
            'OGPFB1', node_element, element_names, data, 1, freqs)

        def check(read_obj: Any) -> None:
            # node_element/element_names are stored per frequency
            for itime in range(3):
                assert np.array_equal(read_obj.node_element[itime], node_element)
                assert np.array_equal(read_obj.element_names[itime], np.char.strip(element_names))
            assert np.array_equal(read_obj.data, data)

        slot = lambda model: model.grid_point_forces
        self._round_trip('gpforce', obj, slot, slot, check)

    def test_complex_plate_von_mises(self) -> None:
        """
        CTRIA3 (centroid) and CQUAD4-144 (centroid + 4 corners) stress with
        von Mises; 2 layers per node, 20 elements, 3 freqs.

        OESVM1 is read into op2_results.modal_contribution.
        """
        freqs = np.array([1., 10., 100.], dtype='float32')
        nelements = 20
        for element_name, nnodes, slot_name in [('CTRIA3', 1, 'ctria3_stress'),
                                                ('CQUAD4', 5, 'cquad4_stress')]:
            eids = np.arange(1, nelements + 1) * 2
            nids = np.zeros((nelements, nnodes), dtype='int32')
            nids[:, 1:] = np.arange(nelements * (nnodes - 1)).reshape(nelements, nnodes - 1) + 100
            element_node = np.column_stack([np.repeat(eids, 2 * nnodes),
                                            np.repeat(nids.ravel(), 2)]).astype('int32')
            nlayers = len(element_node)
            fiber = np.tile(np.array([-0.05, 0.05], dtype='float32'), nlayers // 2)
            data = _complex_data((3, nlayers, 4), seed=nnodes)
            data[:, :, 3] = data[:, :, 3].real  # von Mises is real
            obj = ComplexPlateVMStressArray.add_freq_case(
                'OESVM1', element_name, element_node, fiber, data, 1, freqs)

            def check(read_obj: Any) -> None:
                assert np.array_equal(read_obj.element_node, element_node)
                assert np.array_equal(read_obj.fiber_distance, fiber)
                assert np.array_equal(read_obj.data, data)

            set_slot = lambda model, s=slot_name: getattr(model.op2_results.stress, s)
            get_slot = lambda model, s=slot_name: getattr(model.op2_results.modal_contribution, s)
            self._round_trip(element_name, obj, set_slot, get_slot, check)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
