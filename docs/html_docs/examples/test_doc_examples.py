"""Unit tests that execute every runnable documentation example."""
import importlib.util
from pathlib import Path
import unittest

EXAMPLES_DIR = Path(__file__).resolve().parent


def _run_example(filename: str) -> None:
    path = EXAMPLES_DIR / filename
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None, f'Cannot load {path}'
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.main()


class TestDocExamples(unittest.TestCase):
    """Run all standalone documentation example scripts."""

    def test_bdf_read_edit_write(self) -> None:
        _run_example('bdf_read_edit_write.py')

    def test_bdf_mass_properties(self) -> None:
        _run_example('bdf_mass_properties.py')

    def test_bdf_mesh_utils(self) -> None:
        _run_example('bdf_mesh_utils.py')

    def test_bdfv_vectorized(self) -> None:
        _run_example('bdfv_vectorized.py')

    def test_op2_read_results(self) -> None:
        _run_example('op2_read_results.py')

    def test_op2v_geom(self) -> None:
        _run_example('op2v_geom.py')

    def test_op4_read_write(self) -> None:
        _run_example('op4_read_write.py')

    def test_f06_flutter(self) -> None:
        _run_example('f06_flutter.py')

    def test_pressure_map(self) -> None:
        _run_example('pressure_map_example.py')


if __name__ == '__main__':
    unittest.main()
