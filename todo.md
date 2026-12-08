# TODO: review notes on c987266f (corner shell forces, expand_rows), 2026-12-08

Code review of c987266f, confirmed by a downstream regression over 139 OP2 files (493 equal tables unchanged; nothing got worse).

- [ ] **(a) Grid ids of the corner shell forces - CONFIRMED:** `grid = data_cols[:, base:base+1] + 0j` takes the grid id from the
      float32 view; the ids come out as denormals (~1e-44) for CQUAD4-144, CQUAD8, CQUADR, CTRIA6, CTRIAR in freq_elements2,
      freq_random_elements, modes_complex_elements and the freq part of sol_101_elements. Take them from the int32 view of the same
      bytes (as `layer_ids` does) and keep them as a separate integer array (e.g. `element_node`) instead of a complex column.
- [ ] **(b) expand_rows() dtype for solids - confirmed by code:** complex vs real is decided by `imag.any()`, so a complex table whose
      imaginary parts happen to be zero yields a real array. Decide it by the table's format (format_code / is_complex).
- [ ] **(c) expand_rows() case 1 matched by width only - confirmed:** `ncols in (36, 45) and complex`, no element-name check; its
      `nnodes` variable is unused.
- [ ] **(d) expand_rows() cases 3 and 4 expand REAL tables - CONFIRMED:** the 86- and 16-column branches check neither dtype nor
      format, so real OES1X1/OSTR1X CQUAD4/CTRIA3 tables of those widths are expanded into garbage complex values (51 real tables
      turned "different" in the regression until the caller guarded the call). Apply the expansion only to complex/polar tables.
- [ ] **expand_rows() identifiers:** the expanded rows drop the grid / fibre-distance columns; expose the matching element_node /
      layer ids so a caller can align rows with read_op2.
- [ ] **Remaining differences on freq_elements2.op2 with expand_rows():** OESVM1 2 missing values (step 0, first value -0.125),
      OESVM1C different from step 4 (104 values), OSTRVM1/OSTRVM1C different (row layout).
- [ ] Minor: the docstring calls it a view, but it copies (concatenate / stack); say "copy".
