=======================
OP2 Result Organization
=======================

When :func:`~pyNastran.op2.op2.read_op2` loads an OP2 file, results are stored
in dictionaries keyed by ``subcase_id`` (an ``int`` for standard static/modal
runs, or a tuple when multiple analysis parameters share a subcase).

Top-Level Nodal Results
-----------------------

Common nodal response tables are available directly on the ``OP2`` object:

- ``op2.displacements[subcase_id]``
- ``op2.velocities[subcase_id]``
- ``op2.accelerations[subcase_id]``
- ``op2.eigenvectors[subcase_id]``
- ``op2.spc_forces[subcase_id]``
- ``op2.mpc_forces[subcase_id]``
- ``op2.load_vectors[subcase_id]``
- ``op2.grid_point_forces[subcase_id]``
- ``op2.eigenvalues[title]``

Grouped Element Results (``op2.op2_results``)
---------------------------------------------

Element tables are grouped by category under ``op2.op2_results``:

- ``op2.op2_results.stress`` (e.g. ``cquad4_stress``, ``ctria3_stress``, ``ctetra_stress``, ``cbar_stress``)
- ``op2.op2_results.strain`` (e.g. ``cquad4_strain``, ``ctetra_strain``)
- ``op2.op2_results.force`` (e.g. ``cbar_force``, ``cbeam_force``, ``cquad4_force``, ``cbush_force``)
- ``op2.op2_results.strain_energy`` (e.g. ``cquad4_strain_energy``, ``ctetra_strain_energy``)
- ``op2.op2_results.responses`` (SOL 200 optimization responses)

Use ``op2.get_op2_stats(short=True)`` to print a concise inventory of every
populated table in a file.

Array Layout
------------

Every result object exposes a NumPy ``data`` array plus metadata arrays:

- **Nodal tables** (e.g. ``displacements``):
  ``data`` has shape ``(ntimes, nnodes, 6)`` with columns
  ``[t1, t2, t3, r1, r2, r3]``, paired with ``node_gridtype`` of shape
  ``(nnodes, 2)`` (``[node_id, grid_type]``).
- **Element tables** (e.g. ``ctetra_stress``, ``cquad4_stress``):
  ``data`` has shape ``(ntimes, nelements_or_rows, ncomponents)``, paired with
  ``element_node`` or ``element`` IDs and ``headers`` describing the columns.
- **Time / mode / frequency axis**:
  The first axis (``ntimes``) indexes load steps, mode numbers (``modes``),
  time steps (``times``), or frequencies (``freqs``).
