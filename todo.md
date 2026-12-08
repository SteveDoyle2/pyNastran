# TODO: review notes on c987266f (corner shell forces, expand_rows), 2026-12-08

Code review of c987266f; a downstream regression over 139 OP2 files is running and will confirm or clear each point.

- [ ] **Grid ids of the corner shell forces:** `grid = data_cols[:, base:base+1] + 0j` takes the grid id from the float32 view of the
      record. Grid ids are integers; take them from the int32 view of the same bytes (as `layer_ids` does), and keep them as a separate
      integer array (e.g. `element_node`) instead of a complex column.
- [ ] **expand_rows() dtype for solids:** complex vs real is decided by the data (`imag.any()`), so a complex table whose imaginary
      parts happen to be zero yields a real array of another shape. Decide it by the table's format (format_code / is_complex), never
      by the values.
- [ ] **expand_rows() case 1 matched by column count only:** `ncols in (36, 45) and complex` - add the element-name check
      (CQUAD4-144, CQUAD8, CTRIA6, CQUADR, CTRIAR) so another complex table with 36/45 columns is not reshaped by accident.
- [ ] **expand_rows() identifiers:** the expanded rows drop the grid / fibre-distance columns; return (or expose) the matching
      element_node / layer ids so a caller can align rows with read_op2 without recomputing them.
- [ ] Minor: the docstring calls it a view, but it copies (concatenate / stack). Fine for comparison tools; say "copy" in the docstring.
