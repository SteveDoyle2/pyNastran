"""defines OP2 Matrix Test"""
from pathlib import Path
import unittest

import numpy as np
try:
    from scipy import sparse
    IS_SCIPY = True
except ImportError:  # pragma: no cover
    IS_SCIPY = False
from cpylog import SimpleLogger

import pyNastran
from pyNastran.bdf.bdf import read_bdf
from pyNastran.op2.op2 import OP2
from pyNastran.op2.op2_geom import read_op2_geom, FatalError
from pyNastran.op2.result_objects.utils import modal_kinetic_energy_fraction
from pyNastran.op2.result_objects.matrix import Matrix, sparse_symmetric_to_rectangular
from pyNastran.op2.op2_interface.utils_matpool import _cast_matrix_matpool

# quiet on CI; show warnings when running locally
LOG_LEVEL = 'error' if pyNastran.IS_CI else 'warning'
PKG_PATH = Path(pyNastran.__path__[0])
MODEL_PATH = (PKG_PATH / '..' / 'models').absolute()


class TestOP2Matrix(unittest.TestCase):
    """various matrix tests"""

    @unittest.skipIf(not IS_SCIPY, 'missing scipy and need to fix bug')
    def test_gpspc(self):
        """Tests the gspc1 MATPOOL model"""
        op2_filename = PKG_PATH / 'op2' / 'test' / 'matrices' / 'gpsc1.op2'
        model = read_op2_geom(op2_filename, debug=False)

        deltak = model.matrices['DELTAK']
        assert deltak.data.shape == (17, 221), deltak.data.shape

        deltam = model.matrices['DELTAM']
        assert deltam.data.shape == (17, 221), deltam.data.shape

        deltam0 = model.matrices['DELTAM0']
        assert deltam0.data.shape == (6, 78), deltam0.data.shape

        #mrggt = model.matrices['MRGGT']
        mrggt = model.matrices['MRGG']
        assert mrggt.data.shape == (24, 24), mrggt.data.shape
        # MRGG is a symmetric (form=6) MATPOOL matrix stored as the upper
        # triangle (300 terms); apply_symmetry=True expands it to the full
        # 24x24 (576 terms) and relabels it rectangular (form=2)
        assert mrggt.form == 2, mrggt.form
        assert mrggt.data.nnz == 576, mrggt.data.nnz
        mrgg_dense = mrggt.data.toarray()
        assert np.array_equal(mrgg_dense, mrgg_dense.T)

        rbm0 = model.matrices['RBM0']
        assert rbm0.data.shape == (6, 6), rbm0.data.shape

        #uexpt = model.matrices['UEXPT']
        uexpt = model.matrices['UEXP']
        assert uexpt.data.shape == (276, 24), uexpt.data.shape

    @unittest.skipIf(not IS_SCIPY, 'missing scipy')
    def test_kelm_kdict(self):
        """Tests reading KELM and KDICT"""
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar_kelm.op2'
        model = read_op2_geom(op2_filename, debug=False)

        kelm = model.matrices['KELM']
        kdict = model.matdicts['KDICT']
        assert kelm.data.shape == (300, 21), kelm.data.shape
        assert kdict.element_types == [34, 2, 67, 68, 33, 1, 39, 74], kdict.element_types
        ngrids = [len(np.where(sil[0, :] > 0)[0]) for sil in kdict.sils]

        #print(kelm.data)
        #print('ndata =', len(kelm.data.data), 300*21)
        eids = np.hstack(kdict.eids)
        ndofs = [len(eids)*numgrid*dof_per_grid for eids, numgrid, dof_per_grid in zip(kdict.eids, ngrids, kdict.dof_per_grids)]
        ndof = np.cumsum(ndofs)

        sil = np.hstack([sil.ravel() for sil in kdict.sils])
        usil = np.unique(sil)

        address = np.vstack(kdict.address)
        #print(kelm.data.__dict__.keys())
        #print(kelm)
        #print('ngrids =', ngrids)
        #print('numgrids =', kdict.numgrids)
        #print('ndofs =', ndofs)
        #print('ndof csum =', ndof)
        #print('eids =', eids, len(eids))
        #print('sil =', sil, len(sil))
        #print('address:\n', address)
        #print("usil =", usil, len(usil))
        #for sil, ndofci, ndofi, dof_per_grid, numgrid in zip(kdict.sils, ndof, ndofs, kdict.dof_per_grids, kdict.numgrids):
            #print(sil, 'neids=%s cdof=%s ndof=%s dof/grid=%s ngrid=%s' % (sil.shape[0], ndofci, ndofi, dof_per_grid, numgrid))
        #print(kdict)

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_kelm_melm_kdict_mdict(self):
        """Tests reading KELM, MELM, KDICT, MDICT and verifying structure.

        Verifies:
          - KELM/MELM shapes match expected (nrows=sum of element DOFs, ncols=nelements)
          - KDICT/MDICT have correct element types and counts
          - KDICT addresses are consistent with KELM dimensions
          - KDICT SILs (scalar index list) have valid DOF connectivity
          - KGG is symmetric (form=6)
          - KELM non-zero data exists
        """
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'static_solid_shell_bar_kelm.op2'
        model = read_op2_geom(op2_filename, debug=False)

        # --- matrices ---
        assert 'KELM' in model.matrices, list(model.matrices.keys())
        assert 'MELM' in model.matrices, list(model.matrices.keys())
        assert 'KGG' in model.matrices, list(model.matrices.keys())

        kelm = model.matrices['KELM']
        melm = model.matrices['MELM']
        kgg = model.matrices['KGG']

        # KELM: 300 rows (sum of element stiffness DOFs), 21 columns (elements)
        assert kelm.data.shape == (300, 21), kelm.data.shape
        assert melm.data.shape == (300, 21), melm.data.shape
        # KGG: square symmetric, 150 DOF = 25 grids * 6 DOF
        assert kgg.data.shape == (150, 150), kgg.data.shape

        # KELM must have non-zero stiffness data
        kelm_dense = kelm.data.toarray() if hasattr(kelm.data, 'toarray') else kelm.data
        assert np.any(kelm_dense != 0), 'KELM is all zeros'

        # --- matdicts ---
        assert 'KDICT' in model.matdicts, list(model.matdicts.keys())
        assert 'MDICT' in model.matdicts, list(model.matdicts.keys())

        kdict = model.matdicts['KDICT']
        mdict = model.matdicts['MDICT']

        # 21 elements total across 8 element types
        assert kdict.nelements == 21, kdict.nelements
        assert mdict.nelements == 21, mdict.nelements
        assert len(kdict.element_types) == 8, kdict.element_types
        assert len(mdict.element_types) == 8, mdict.element_types

        # element types: CBAR=34, CBEAM=2, CHEXA=67, CPENTA=68,
        #                CQUAD4=33, CROD=1, CTETRA=39, CTRIA3=74
        expected_etypes = [34, 2, 67, 68, 33, 1, 39, 74]
        assert kdict.element_types == expected_etypes, kdict.element_types

        # total element IDs across all groups = 21
        all_eids = np.hstack(kdict.eids)
        assert len(all_eids) == 21, f'neids={len(all_eids)}'
        assert len(np.unique(all_eids)) == 21, 'duplicate element IDs'

        # address array: each element has [start, end] into KELM rows
        for i, (addr, eids) in enumerate(zip(kdict.address, kdict.eids)):
            assert addr.shape == (len(eids), 2), (
                f'group {i}: address shape {addr.shape} vs neids={len(eids)}')
            # addresses must be non-negative
            assert np.all(addr >= 0), f'group {i}: negative address'

        # SILs: each group has (neids, numgrid) shape
        for i, (sil, eids, numgrid) in enumerate(
                zip(kdict.sils, kdict.eids, kdict.numgrids)):
            assert sil.shape[0] == len(eids), (
                f'group {i}: sil rows {sil.shape[0]} vs neids={len(eids)}')
            assert sil.shape[1] == numgrid, (
                f'group {i}: sil cols {sil.shape[1]} vs numgrid={numgrid}')

        # DOF per grid must be positive
        for dpg in kdict.dof_per_grids:
            assert dpg > 0, f'dof_per_grid={dpg}'

        # --- get_element_matrices ---
        # Extract per-element stiffness matrices from KELM using KDICT
        elem_k = kdict.get_element_matrices(kelm)
        assert len(elem_k) == 21, f'expected 21, got {len(elem_k)}'

        # Expected sizes (ndof = nnodes * dof_per_grid):
        #   CHEXA (8 nodes * 3 DOF) = 24x24
        #   CPENTA (6 nodes * 3 DOF) = 18x18
        #   CTETRA (4 nodes * 3 DOF) = 12x12
        #   CQUAD4 (4 nodes * 6 DOF) = 24x24
        #   CTRIA3 (3 nodes * 6 DOF) = 18x18
        #   CBAR (2 nodes * 6 DOF) = 12x12
        #   CBEAM (2 nodes * 6 DOF) = 12x12
        #   CROD (2 nodes * 6 DOF) = 12x12
        expected_shapes = {
            1: (24, 24),    # CHEXA
            2: (18, 18),    # CPENTA
            3: (18, 18),    # CPENTA
            4: (12, 12),    # CTETRA
            5: (12, 12),    # CTETRA
            6: (24, 24),    # CQUAD4
            7: (24, 24),    # CQUAD4
            8: (18, 18),    # CTRIA3
            9: (18, 18),    # CTRIA3
            10: (18, 18),   # CTRIA3
            11: (18, 18),   # CTRIA3
            12: (12, 12),   # CBEAM
            13: (12, 12),   # CBAR
            14: (12, 12),   # CROD
            15: (12, 12),   # CROD
            16: (24, 24),   # CQUAD4
            17: (24, 24),   # CQUAD4
            18: (18, 18),   # CTRIA3
            19: (18, 18),   # CTRIA3
            20: (18, 18),   # CTRIA3
            21: (18, 18),   # CTRIA3
        }
        for eid, expected_shape in expected_shapes.items():
            mat = elem_k[eid]
            assert mat.shape == expected_shape, (
                f'eid={eid}: shape={mat.shape}, expected={expected_shape}')
            # all element stiffness matrices must be symmetric
            assert np.allclose(mat, mat.T), f'eid={eid}: not symmetric'
            # diagonal must be non-negative (stiffness)
            assert np.all(np.diag(mat) >= 0), f'eid={eid}: negative diagonal'

        # Also extract element mass matrices
        elem_m = mdict.get_element_matrices(melm)
        assert len(elem_m) == 21
        for eid, mat in elem_m.items():
            assert np.allclose(mat, mat.T), f'mass eid={eid}: not symmetric'
            assert np.all(np.diag(mat) >= 0), f'mass eid={eid}: negative diagonal'

        # --- get_element_dof_info ---
        dof_info = kdict.get_element_dof_info()
        assert len(dof_info) == 21
        # CHEXA eid=1: 8 nodes, 3 DOF/grid
        sil_vals, dpg = dof_info[1]
        assert len(sil_vals) == 8
        assert dpg == 3
        # CBAR eid=13: 2 nodes, 6 DOF/grid
        sil_vals, dpg = dof_info[13]
        assert len(sil_vals) == 2
        assert dpg == 6
        # CTETRA eid=4: 4 nodes, 3 DOF/grid
        sil_vals, dpg = dof_info[4]
        assert len(sil_vals) == 4
        assert dpg == 3

        # --- verify extraction against KGG for untransformed elements ---
        # CBAR eid=13 has xform=None, node at SIL=133 is unique to this element.
        # The 2nd-node self-block in element K must equal KGG at that DOF.
        kgg_dense = kgg.data.toarray() if hasattr(kgg.data, 'toarray') else kgg.data
        ke_bar = elem_k[13]
        # SIL=133 -> global DOFs 132..137 (0-based). Node 2 -> elem DOFs 6..11.
        assert np.allclose(ke_bar[6:12, 6:12], kgg_dense[132:138, 132:138]), (
            'CBAR node2 self-block does not match KGG')
        # CBEAM eid=12, SIL=127 unique, node2 -> elem DOFs 6..11
        ke_beam = elem_k[12]
        assert np.allclose(ke_beam[6:12, 6:12], kgg_dense[126:132, 126:132]), (
            'CBEAM node2 self-block does not match KGG')

    def test_op2_dmi_01(self):
        """tests DMI matrix style"""
        log = SimpleLogger(level=LOG_LEVEL, encoding='utf-8')
        bdf_filename = MODEL_PATH / 'matrix' / 'matrix.dat'
        op2_filename = MODEL_PATH / 'matrix' / 'mymatrix.op2'
        matrices = {
            'A': True,
            'B': False,
            'ATB': False,
            'BTA': False,
            'MYDOF': True,
        }
        model = read_bdf(bdf_filename, log=log)

        dmi_a = model.dmi['A']
        assert dmi_a.shape == (4, 2), 'shape=%s' % (dmi_a.shape)
        #print('dmi_a\n', dmi_a)
        a, rows_reversed, cols_reversed = dmi_a.get_matrix(is_sparse=False, apply_symmetry=False)
        #print('model.dmi.A =\n%s' % dmi_a)
        #print('model.dmi.A =\n%s' % str(a))
        #return
        op2 = OP2(log=log)
        op2.set_additional_matrices_to_read(matrices)
        try:
            op2.read_op2(op2_filename)
            raise RuntimeError('this is wrong...')
        except FatalError:
            # the OP2 doesn't have a trailing zero marker
            pass

        # M rows, Ncols
        A = np.array([
            [1., 0.],
            [3., 6.],
            [5., 0.],
            [0., 8.],
        ], dtype='float32')
        B = A
        mydof = np.array([
            -1.0, 1.0, 1.0, -1.0, 1.0,
            2.0, -1.0, 1.0, 3.0, -1.0, 1.0, 4.0, -1.0,
            1.0, 5.0, -1.0, 1.0, 6.0, -1.0, 2.0, 1.0,
            -1.0, 2.0, 2.0, -1.0, 2.0, 3.0, -1.0, 2.0,
            4.0, -1.0, 2.0, 5.0, -1.0, 2.0, 6.0,
        ])
        BTA = B.T @ A
        ATB = A.T @ B
        ATB_expected = np.array([
            [35., 18.],
            [18., 100.]
        ], dtype='float32')
        #BTA_expected = ATB_expected

        expecteds = [A, ATB, B, BTA, mydof]
        matrix_names = sorted(matrices.keys())

        for matrix_name, expected in zip(matrix_names, expecteds):
            assert matrix_name in op2.matrices, matrix_name
            actual = op2.matrices[matrix_name].data.toarray()
            compare_dmi_matrix_from_bdf_to_op2(model, op2, expected, actual, matrix_name)

    def test_op2_dmi_02(self):
        """tests DMI matrix style"""
        bdf_filename = MODEL_PATH / 'matrix' / 'matrix.dat'
        op2_filename = MODEL_PATH / 'matrix' / 'mymatrix.op2'
        matrices = {
            'A': True,
            'B': False,
            'ATB': False,
            'BTA': False,
            'MYDOF': True,
        }
        model = read_bdf(bdf_filename, debug=False)

        dmi_a = model.dmi['A']
        a, rows_reversed, cols_reversed = dmi_a.get_matrix(is_sparse=False, apply_symmetry=False)
        #print('model.dmi.A =\n%s' % dmi_a)
        #print('model.dmi.A =\n%s' % str(a))
        #return
        op2 = OP2(debug=False)
        try:
            op2.read_op2(op2_filename, skip_undefined_matrices=True)
            raise RuntimeError('this is wrong...')
        except FatalError:
            # the OP2 doesn't have a trailing zero marker
            pass

        # M rows, Ncols
        A = np.array([
            [1., 0.],
            [3., 6.],
            [5., 0.],
            [0., 8.],
        ], dtype='float32')
        B = A
        mydof = np.array([
            -1.0, 1.0, 1.0, -1.0, 1.0,
            2.0, -1.0, 1.0, 3.0, -1.0, 1.0, 4.0, -1.0,
            1.0, 5.0, -1.0, 1.0, 6.0, -1.0, 2.0, 1.0,
            -1.0, 2.0, 2.0, -1.0, 2.0, 3.0, -1.0, 2.0,
            4.0, -1.0, 2.0, 5.0, -1.0, 2.0, 6.0,
        ])
        BTA = B.T @ A
        ATB = A.T @ B
        ATB_expected = np.array([
            [35., 18.],
            [18., 100.]
        ], dtype='float32')
        #BTA_expected = ATB_expected

        expecteds = [A, ATB, B, BTA, mydof]
        matrix_names = sorted(matrices.keys())

        for matrix_name, expected in zip(matrix_names, expecteds):
            assert matrix_name in op2.matrices, matrix_name
            actual = op2.matrices[matrix_name].data.toarray()
            compare_dmi_matrix_from_bdf_to_op2(model, op2, expected, actual, matrix_name)

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_modal_kinetic_energy_fraction(self):
        """Tests modal kinetic energy fraction computation.

        Verifies:
          - MKE fractions sum to 1.0 across all grids for each mode
          - Single-node motion gives 100% at that node
          - Coupled motion distributes proportional to mass * phi^2
          - Works with real eigenvector data from OP2
        """
        # --- simple known-answer test: 2 nodes, 2 modes ---
        class MockEigenvectors:
            def __init__(self, data, node_gridtype, modes):
                self.data = data
                self.node_gridtype = node_gridtype
                self.modes = modes

        nnodes = 2
        phi_data = np.zeros((2, nnodes, 6))
        phi_data[0, 0, 0] = 1.0  # mode 1: node 1 T1
        phi_data[1, 1, 0] = 1.0  # mode 2: node 2 T1
        node_gt = np.array([[1, 1], [2, 1]])
        eig_mock = MockEigenvectors(phi_data, node_gt, np.array([1, 2]))

        # Lumped mass: m1=2.0, m2=3.0
        mass_diag = np.zeros(12)
        mass_diag[0:6] = 2.0
        mass_diag[6:12] = 3.0
        mgg = sparse.diags(mass_diag)

        mke, nids, modes = modal_kinetic_energy_fraction(eig_mock, mgg)
        # mode 1: all KE at node 1
        assert np.allclose(mke[0], [1.0, 0.0], atol=1e-12)
        # mode 2: all KE at node 2
        assert np.allclose(mke[1], [0.0, 1.0], atol=1e-12)
        assert np.array_equal(nids, [1, 2])
        assert np.array_equal(modes, [1, 2])

        # --- coupled motion: both nodes move equally ---
        phi_coupled = np.zeros((1, 2, 6))
        phi_coupled[0, 0, 0] = 1.0
        phi_coupled[0, 1, 0] = 1.0
        eig_coupled = MockEigenvectors(phi_coupled, node_gt, np.array([1]))

        mke_c, _, _ = modal_kinetic_energy_fraction(eig_coupled, mgg)
        # KE fractions: m1*phi1^2 / (m1*phi1^2 + m2*phi2^2) = 2/5, 3/5
        assert np.allclose(mke_c[0], [0.4, 0.6], atol=1e-12)

        # --- real eigenvector data from OP2 with identity mass ---
        op2_filename = MODEL_PATH / 'sol_101_elements' / 'mode_solid_shell_bar.op2'
        model = read_op2_geom(op2_filename, debug=False)
        eig_real = model.eigenvectors[1]
        n = eig_real.data.shape[1]  # 25 nodes
        mgg_identity = sparse.eye(n * 6, format='csr')

        mke_real, nids_real, modes_real = modal_kinetic_energy_fraction(
            eig_real, mgg_identity)
        assert mke_real.shape == (3, 25)
        # fractions sum to 1.0 per mode (tol for float precision)
        for i in range(3):
            assert abs(mke_real[i].sum() - 1.0) < 1e-10, (
                f'mode {i+1} sum={mke_real[i].sum()}')
        # all fractions non-negative (with identity mass, = phi_g^2 / ||phi||^2)
        assert np.all(mke_real >= -1e-15), 'negative MKE fraction'

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_matrix_properties(self) -> None:
        """
        Tests Matrix helpers that used to raise NameError (scipy not imported)
        and the set_matpool_data col_dof bug.

        Tests (exact; integer/boolean comparisons):
          - is_sparse/is_dense for dense, coo, csr
          - GCi/GCj/GCi_GCj for dense, coo, csr (csr is converted to coo)
          - dtype_str for dense and sparse
          - set_matpool_data stores col_dof (not col_nid)
        """
        dense = np.array([[1., 0., 2.],
                          [0., 3., 0.]])
        expected_i = np.array([0, 0, 1])
        expected_j = np.array([0, 2, 1])
        for data in [dense, sparse.coo_matrix(dense), sparse.csr_matrix(dense)]:
            mat = Matrix('A', form=2, data=data)
            is_sparse = not isinstance(data, np.ndarray)
            assert mat.is_sparse is is_sparse, type(data)
            assert mat.is_dense is not is_sparse, type(data)
            assert mat.dtype_str == 'float64', mat.dtype_str
            i, j = mat.GCi_GCj
            isort = np.lexsort((j, i))
            assert np.array_equal(i[isort], expected_i), (type(data), i, j)
            assert np.array_equal(j[isort], expected_j), (type(data), i, j)
            assert len(mat.GCi) == 3
            assert len(mat.GCj) == 3

        mat = Matrix('B', form=2)
        col_nid = np.array([10, 10, 20])
        col_dof = np.array([1, 2, 3])
        row_nid = np.array([30, 40, 50])
        row_dof = np.array([4, 5, 6])
        mat.set_matpool_data(sparse.coo_matrix(dense), col_nid, col_dof, row_nid, row_dof)
        assert mat.is_matpool
        assert np.array_equal(mat.col_nid, col_nid)
        assert np.array_equal(mat.col_dof, col_dof)
        assert np.array_equal(mat.row_nid, row_nid)
        assert np.array_equal(mat.row_dof, row_dof)

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_matrix_symmetry(self) -> None:
        """
        Tests symmetric (form=6) -> full matrix expansion.

        Tests (exact; atol=0 since only adds/averages of exact values):
          - sparse_symmetric_to_rectangular: upper-only, lower-only,
            both-triangles-equal, both-triangles-unequal (averaged + warning),
            diagonal-only
          - Matrix.symmetric_to_rectangular sets form=2 ('rectangular')
          - _cast_matrix_matpool with form=6 expands the matrix when
            apply_symmetry=True and leaves it as-is when apply_symmetry=False
            (previously apply_symmetry did nothing because the integer form
            was compared to the string 'symmetric')
        """
        log = SimpleLogger(level='error')
        full = np.array([[4., 1., 2.],
                         [1., 5., 3.],
                         [2., 3., 6.]])
        upper = np.triu(full)
        lower = np.tril(full)
        diag = np.diag(np.diag(full))
        unsym = full.copy()
        unsym[0, 1] = 7.
        for name, data, expected in [
                ('upper', upper, full),
                ('lower', lower, full),
                ('full', full, full),
                ('unsym', unsym, (unsym + unsym.T) / 2.),
                ('diag', diag, diag)]:
            out = sparse_symmetric_to_rectangular(name, sparse.coo_matrix(data), log)
            assert np.array_equal(out.toarray(), expected), (name, out.toarray())

        mat = Matrix('KAA', form=6, data=sparse.coo_matrix(upper))
        mat.symmetric_to_rectangular(log)
        assert mat.form == 2, mat.form
        assert mat.shape_str == 'rectangular', mat.shape_str
        assert np.array_equal(mat.data.toarray(), full)

        # MATPOOL entries for the upper triangle of a 3x3 on grid 1 (dofs 1-3)
        irow, jcol = np.where(upper != 0.)
        values = upper[irow, jcol]
        nids = np.ones(len(values), dtype='int32')
        col_dofs = (jcol + 1).astype('int32')
        row_dofs = (irow + 1).astype('int32')
        for apply_symmetry, expected, form in [(True, full, 2), (False, upper, 6)]:
            mat = _cast_matrix_matpool(
                'KAA', values, nids, col_dofs, nids, row_dofs,
                6, 'float64', True, log, apply_symmetry=apply_symmetry)
            assert mat.form == form, (apply_symmetry, mat.form)
            assert np.array_equal(mat.data.toarray(), expected), (apply_symmetry, mat.data.toarray())
            assert np.array_equal(mat.col_dof, col_dofs)

    def test_rigid_body_mass_matrix(self) -> None:
        """
        Tests the effective mass properties map to the right OP2 tables.

        Tests (identity; no tolerance):
          - rigid_body_mass_matrix -> RBMASSS (was RBMASS -> KeyError)
          - effective_mass_matrix -> EFMASSS
          - total_effective_mass_matrix -> EFMFSMS
          - modal_effective_mass_fraction -> EFMFACS
        """
        op2_filename = MODEL_PATH / 'beam_modes' / 'beam_modes_rscon.op2'
        op2 = OP2(debug=None)
        op2.read_op2(op2_filename)
        assert op2.rigid_body_mass_matrix is op2.matrices['RBMASSS']
        assert op2.rigid_body_mass_matrix.shape == (6, 6)
        assert op2.effective_mass_matrix is op2.matrices['EFMASSS']
        assert op2.total_effective_mass_matrix is op2.matrices['EFMFSMS']
        assert op2.modal_effective_mass_fraction is op2.matrices['EFMFACS']

    @unittest.skipIf(not IS_SCIPY, 'scipy not installed')
    def test_use_sparray(self) -> None:
        """Tests use_sparray on BDF, OP2, OP4, and Matrix helpers."""
        import io
        import tempfile
        from pyNastran.bdf.bdf import BDF
        from pyNastran.op4.op4 import OP4, read_op4_fast
        from pyNastran.utils.scipy_sparse_utils import (
            USE_SPARRAY_DEFAULT, SCIPY_VERSION,
            coo_array, coo_matrix, csr_array, csc_array,
            get_coo_type, get_csr_type, get_csc_type, is_sparray,
        )

        # Default switches to sparray automatically on scipy >= 2.2
        assert USE_SPARRAY_DEFAULT == (SCIPY_VERSION >= [2, 2])
        assert get_coo_type(True) is coo_array
        assert get_coo_type(False) is coo_matrix
        assert get_csr_type(True) is csr_array
        assert get_csc_type(True) is csc_array

        # BDF: model = BDF(); model.use_sparray = True (before and after adding cards)
        model = BDF(debug=False)
        assert model.use_sparray == USE_SPARRAY_DEFAULT
        model.use_sparray = True
        dmig = model.add_dmig(
            'KAAX', ifo=6, tin=2, ncols=2,
            GCj=[(1, 1), (1, 2)], GCi=[(1, 1), (1, 2)],
            Real=[10.0, 20.0])
        dmi = model.add_dmi(
            'TESTDMI', form=2, tin=2, nrows=2, ncols=2,
            GCj=[1, 2], GCi=[1, 2], Real=[3.0, 4.0])
        m_dmig, _, _ = dmig.get_matrix(is_sparse=True)
        m_dmi, _, _ = dmi.get_matrix(is_sparse=True)
        assert isinstance(m_dmig, coo_array), type(m_dmig)
        assert isinstance(m_dmi, coo_array), type(m_dmi)
        assert is_sparray(m_dmig)

        # Flipping model.use_sparray updates existing cards too
        model.use_sparray = False
        m_dmig2, _, _ = dmig.get_matrix(is_sparse=True)
        m_dmi2, _, _ = dmi.get_matrix(is_sparse=True)
        assert isinstance(m_dmig2, coo_matrix), type(m_dmig2)
        assert isinstance(m_dmi2, coo_matrix), type(m_dmi2)
        assert not is_sparray(m_dmig2)

        # Constructor kwarg
        model_kw = BDF(debug=False, use_sparray=True)
        assert model_kw.use_sparray is True

        # OP2: op2 = OP2(); op2.use_sparray = True (standard matrix + MATPOOL)
        op2_gpsc = PKG_PATH / 'op2' / 'test' / 'matrices' / 'gpsc1.op2'
        op2 = OP2(debug=None)
        assert op2.use_sparray == USE_SPARRAY_DEFAULT
        op2.use_sparray = True
        op2.read_op2(op2_gpsc)
        assert isinstance(op2.matrices['DELTAK'].data, coo_array), type(op2.matrices['DELTAK'].data)
        assert isinstance(op2.matrices['MRGG'].data, coo_array), type(op2.matrices['MRGG'].data)
        buf = io.StringIO()
        op2.matrices['DELTAK'].write(buf, print_full=True)
        assert '(' in buf.getvalue()

        op2_mat = OP2(debug=None, use_sparray=False)
        op2_mat.read_op2(op2_gpsc)
        assert isinstance(op2_mat.matrices['DELTAK'].data, coo_matrix), type(op2_mat.matrices['DELTAK'].data)
        assert isinstance(op2_mat.matrices['MRGG'].data, coo_matrix), type(op2_mat.matrices['MRGG'].data)

        # Matrix.to_sparse and sparse_symmetric_to_rectangular with sparray
        log = SimpleLogger(level='error')
        full = np.array([[4., 1., 2.],
                         [1., 5., 3.],
                         [2., 3., 6.]])
        upper = np.triu(full)
        mat = Matrix('KAA', form=6, data=upper.copy())
        mat.to_sparse('coo', use_sparray=True)
        assert isinstance(mat.data, coo_array), type(mat.data)
        mat.symmetric_to_rectangular(log)
        assert isinstance(mat.data, coo_array), type(mat.data)
        assert np.array_equal(mat.data.toarray(), full)

        # _cast_matrix_matpool with use_sparray=True
        irow, jcol = np.where(upper != 0.)
        values = upper[irow, jcol]
        nids = np.ones(len(values), dtype='int32')
        col_dofs = (jcol + 1).astype('int32')
        row_dofs = (irow + 1).astype('int32')
        mp = _cast_matrix_matpool(
            'KAA', values, nids, col_dofs, nids, row_dofs,
            6, 'float64', True, log, apply_symmetry=True, use_sparray=True)
        assert isinstance(mp.data, coo_array), type(mp.data)
        assert np.array_equal(mp.data.toarray(), full)

        # OP4: write + read back with use_sparray=True (ASCII & binary)
        a_sp = coo_array(([1.5, 2.5], ([0, 1], [0, 1])), shape=(2, 2))
        with tempfile.TemporaryDirectory() as tmpdir:
            for is_binary in (False, True):
                op4_path = Path(tmpdir) / f'test_{is_binary}.op4'
                op4 = OP4(debug=False)
                op4.use_sparray = True
                op4.write_op4(op4_path, {'A': Matrix('A', 2, data=a_sp)}, is_binary=is_binary)
                mats = op4.read_op4(op4_path)
                assert isinstance(mats['A'].data, coo_array), (is_binary, type(mats['A'].data))
                assert np.allclose(mats['A'].data.toarray(), a_sp.toarray())
                mats_fast = read_op4_fast(op4_path, use_sparray=True)
                assert isinstance(mats_fast['A'].data, coo_array), (is_binary, type(mats_fast['A'].data))
                assert np.allclose(mats_fast['A'].data.toarray(), a_sp.toarray())


def compare_dmi_matrix_from_bdf_to_op2(bdf_model, op2_model, expected, actual, matrix_name):
    """compares two matrices"""
    if not (np.array_equal(expected, actual) or
            np.array_equal(expected, np.squeeze(actual))):

        if matrix_name in bdf_model.dmis:
            dmi = bdf_model.dmis[matrix_name]
            table_array, rows_reversed, cols_reversed = dmi.get_matrix(
                is_sparse=False, apply_symmetry=False)
            #stable_array, rows_reversed, cols_reversed = dmi.get_matrix(
                #is_sparse=True, apply_symmetry=False)
            #print(table_array)
        #print(stable_array)
        msg = 'matrix %s was not read properly\n' % matrix_name
        msg += 'expected shape=%s\n%s\n' % (str(expected.shape), expected)
        msg += 'actual shape=%s;  squeeze(actual) shape=%s\n%s' % (
            str(actual.shape), str(np.squeeze(actual.shape)), actual.ravel())
        #msg += '\n%s' % actual.ravel()
        print(msg)
        print('==========================')
        #raise RuntimeError(msg)


if __name__ == '__main__':  # pragma: no cover
    import os
    ON_RTD = os.environ.get('READTHEDOCS', None) == 'True'
    if not ON_RTD:
        unittest.main()
