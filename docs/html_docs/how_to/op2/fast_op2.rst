=============================================
FastOP2: High-Performance Memory-Mapped Reader
=============================================

.. contents::
   :local:

Introduction
------------
``FastOP2`` is a high-performance, lightweight reader for Nastran OUTPUT2 (``.op2``) binary files.
Unlike the classical ``OP2`` class—which parses and instantiates the entire finite element model and result tables into RAM—``FastOP2`` relies on memory mapping (``mmap``).

Key Advantages
~~~~~~~~~~~~~~
* **Sub-Millisecond Opening:** Opens and indexes multi-gigabyte OP2 files in **less than 10 milliseconds**.
* **Near-Zero RAM Overhead:** Payload data remains on disk in the OS page cache and is decoded **only on demand**.
* **Selective Access:** Read only mode 1 or a specific stiffness sensitivity matrix (e.g. ``DELTAK``) without parsing hundreds of other records.
* **32-bit and 64-bit Support:** Automatically detects endianness and word size (``PARAM,OP2FMT,32`` and ``PARAM,OP2FMT,64``).
* **MSC & Simcenter / NX Nastran:** Automatically handles both traditional headers and MSC Nastran 2014+ extended records.

Quick Start
-----------

Instantiating FastOP2
~~~~~~~~~~~~~~~~~~~~~

You can use ``FastOP2`` directly or via ``read_op2`` with the ``method='mmap'`` argument:

.. code-block:: python

    from pyNastran.op2.fast_op2 import FastOP2

    with FastOP2("model.op2") as op2:
        print(op2)

Or alternatively:

.. code-block:: python

    from pyNastran.op2.op2 import read_op2

    op2 = read_op2("model.op2", method="mmap")

Inspecting File Contents
------------------------

To quickly see what tables and matrices are stored in an OP2 file, simply print the object or call ``op2.summary()``:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        print(op2.summary())

This prints a clear, human-readable table:

.. code-block:: text

    FastOP2: gpsc1.op2 (215.6 KB, 32-bit, Little-Endian, Label: 'NX8.0', Date: 03/02/11)
    ============================================================================
    Block Name   Type               Size       Details
    --------------------------------------------------------------------------------
    PVT0         Table              340 B      PARAM cards and run parameters
    CASECC       Table              2.5 KB     Case control deck
    EDOM         Table              1.4 KB     Optimization definitions
    GEOM1        Table              2.1 KB     Geometry: grids and coordinates
    GEOM2        Table              5.9 KB     Geometry: elements
    LAMA         Table: Eigenvalues 1.2 KB     Real eigenvalues / natural frequencies (17 modes)
    OUGV1        Table: Vectors     38.8 KB    Nodal displacements / real mode shapes
    DELTAK       Matrix             42.4 KB    (17, 221) float64 rectangular
    DELTAM       Matrix             26.5 KB    (17, 221) float64 rectangular
    RBM0         Matrix             756 B      (6, 6) float64 symmetric
    --------------------------------------------------------------------------------
    Total: 25 data blocks (215.6 KB)

Reading Data
------------

Universal Dictionary Access
~~~~~~~~~~~~~~~~~~~~~~~~~~~
``FastOP2`` provides intuitive dictionary-style access. The block type is resolved automatically:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        # Access matrices as NumPy 2D arrays:
        deltak = op2["DELTAK"]   # np.ndarray shape (17, 221)
        
        # Access real eigenvalues:
        lama = op2["LAMA"]       # Eigenvalues object
        print("Modes:", lama.modes)
        print("Frequencies (Hz):", lama.cycles)
        
        # Access displacements / mode shapes:
        modes = op2["OUGV1"]     # dict: {mode_id: (node_ids, dofs)}
        nodes, dof_table = modes[1]

Reading Matrices
~~~~~~~~~~~~~~~~
Nastran column-string matrices (GINO format) can be read with full control over symmetrization:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        # Read as NumPy 2D array
        mat = op2.read_matrix("DELTAK")
        
        # Convert to pyNastran Matrix object (op2.matrices compatible)
        pynastran_mat = op2.to_pyNastran_matrix("DELTAK")
        print(pynastran_mat.name, pynastran_mat.shape)

Reading Eigenvalues & Frequencies
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract natural frequencies, eigenvalues, and generalized mass/stiffness:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        eigs = op2.read_eigenvalues("LAMA")
        for mode, freq, eig in zip(eigs.modes, eigs.cycles, eigs.eigenvalues):
            print(f"Mode {mode:2d}: {freq:8.2f} Hz (eigenvalue={eig:10.2e})")

Reading Displacements & Mode Shapes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract nodal displacement or eigenvector vectors:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        disps = op2.read_displacements("OUGV1")
        for subcase_or_mode, (node_ids, dofs) in disps.items():
            print(f"Subcase/Mode {subcase_or_mode}: {len(node_ids)} nodes")
            # dofs has shape (nnodes, 6) corresponding to [T1, T2, T3, R1, R2, R3]

Reading Modal Flutter Eigenvectors (FPHH1 / FPHH)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract complex modal flutter eigenvectors per airspeed/root from SOL 145 flutter runs:

.. code-block:: python

    with FastOP2("flutter_model.op2") as op2:
        # Returns 2D complex NumPy array of shape (nmodes, nroots):
        fph = op2.read_modal_flutter_vectors()  # or op2["FPHH1"]
        print(f"Modal flutter vectors shape: {fph.shape}, dtype: {fph.dtype}")
        # Each column corresponds to a flutter root across all airspeeds:
        root_0_modal_participation = fph[:, 0]

Reading Composite Failure Indices & Strength Ratios
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract composite failure indices (OEFIT / OEFITSTN) or strength ratios (OESRT):

.. code-block:: python

    with FastOP2("model.op2") as op2:
        fi_dict = op2.read_failure_indices("OEFIT")
        fi = fi_dict[1]  # Subcase 1
        print(f"Read {len(fi.element_ids)} lamina entries across {len(set(fi.element_ids))} elements")
        # Direct failure index (FP), interlaminar shear (FB), and maximum index:
        print("Max failure index:", fi.max_index.max())

Reading Element Stresses, Strains & Forces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract element results (OES1, OSTR1, OEF1) grouped by element type:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        # Stresses (e.g. CQUAD4, CTRIA3, CBAR, CTETRA)
        stresses = op2.read_stresses("OES1")
        cbar_stress = stresses[1]["CBAR"]
        print(f"CBAR element IDs: {cbar_stress.element_ids}")
        print(f"CBAR stress data shape: {cbar_stress.data.shape}")

        # Forces (e.g. CBAR, CBEAM, CTRIA3)
        forces = op2.read_forces("OEF1")
        tria_force = forces[1]["CTRIA3"]
        print(f"CTRIA3 forces: {tria_force.data.shape}")

Reading Mass & Center of Gravity (OGPWG)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract rigid body mass properties, center of gravity, and principal inertias from the Grid Point Weight Generator:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        gpw = op2.read_grid_point_weight("OGPWG")
        print("Model Mass:", gpw.mass)
        print("Center of Gravity (CG):", gpw.cg)
        print("Principal Inertias:", gpw.IQ)

Reading Element Strain Energy (ONRGY1 / ONRGY2)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract modal or static element strain energy distributions:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        se_dict = op2.read_strain_energy("ONRGY1")
        bar_se = se_dict[1]["BAR"]
        print("BAR element IDs:", bar_se.element_ids)
        print("Energy per element:", bar_se.energy)
        print("Percent of total energy:", bar_se.percent)

Reading Grid Point Force Balance (OGPFB1 / OGPFB2)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Extract internal element forces and moments transferred through grid points for section-cut freebody diagrams:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        gpf_dict = op2.read_grid_point_forces("OGPFB1")
        gpf = gpf_dict[1]
        print(f"Extracted {len(gpf.node_ids)} grid point force entries")
        # gpf.data has columns [Fx, Fy, Fz, Mx, My, Mz]
        print("Forces and moments shape:", gpf.data.shape)

Low-Level Record Walking
~~~~~~~~~~~~~~~~~~~~~~~~
For unspecialized tables, logical records can be extracted and sliced on demand:

.. code-block:: python

    with FastOP2("model.op2") as op2:
        records = op2.records("GEOM1")
        for i, rec in enumerate(records):
            raw_bytes = op2.read_record_bytes(rec)
            print(f"Record {i}: type={rec.rtype}, length={len(raw_bytes)} bytes")

Known Limitations
-----------------

* **Read-only:** ``FastOP2`` is strictly a read-only reader; use ``OP2`` / ``OP2Writer`` for writing OP2 files.
* **Dense matrices only:** ``read_matrix()`` allocates dense 2D NumPy arrays (no sparse output yet, which can be memory-intensive for large ``KGG``/``MGG`` matrices) and indexes columns sequentially rather than by GINO column ID.
* **Element table multi-block grouping:** ``read_element_table()`` currently exposes only the first ``(table_code, se_id, design_cycle)`` entry per subcase in its returned dictionary.
* **Duplicate block names:** ``op2.blocks[name]`` retains only the last occurrence of a repeated block name; ``read_eigenvalues()``, ``read_matrix()``, ``records(name)``, and ``summary()`` inspect only that last block (use ``op2.get_blocks(name)`` to retrieve all occurrences).
* **Geometry coverage:** ``read_coords()`` supports ``CORD2R``/``CORD2C``/``CORD2S`` (including chained ``rid != 0``) but not ``CORD1*`` cards; ``read_pcomp()`` does not yet mirror symmetric laminates (``LAM='SYM'``, ``nplies < 0``).
* **Filter parameters:** ``subcases``, ``include_results``, ``exclude_results``, and ``load_geometry`` are accepted by ``FastOP2`` / ``read_op2(..., method='mmap')`` for API compatibility but do not yet filter decoded tables.
* **``method='auto'`` fallback:** ``read_op2(..., method='auto')`` only falls back to the legacy ``OP2`` reader if opening/scanning the binary OP2 header fails, not when an unsupported table is accessed later.
* **Result container API & caching:** ``FastOP2`` returns its own lightweight containers (``VectorTable``, ``ElementTable``, ``VectorDict``, etc.) rather than legacy ``OP2`` result objects. ``VectorDict`` stores multiple alias keys per table and prioritizes mode IDs over subcase IDs on integer lookup. Semantic properties (e.g., ``op2.displacements``, ``op2.matrices``) re-parse on each access rather than caching.
* **Large-model strain energy alignment:** ``read_strain_energy()`` currently performs linear membership checks when unioning element IDs across steps (``O(N^2)`` on large multi-step models).
