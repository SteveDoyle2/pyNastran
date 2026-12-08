# TODO: open items after the complex element results review (2026-12-08)

Checked against 2aff3372 (all items of the previous todo.md are done except the two below).

- [ ] **Corner / nodal shell forces complex:** the bilinear and corner variants (CQUAD4 type 144, CQUAD8 64, CTRIA6 75, CQUADR 82,
      CTRIAR 70; `numwide` 70 / 87, kind F) are converted from magnitude/phase to real/imaginary, but stay as float32 pairs instead of
      being combined into complex64 like CQUAD4/CTRIA3 (33/74, `numwide` 17). Combine them per node the same way
      (`[grid, 8 complex]` per node), so downstream code sees one layout for all shell forces.
- [ ] **Optional `expand_rows()` view:** a non-copying view that yields the read_op2 row layout (shells: grid points x 2 surfaces;
      solids: centre + corners) from the one-row-per-element storage. Storage stays zero copy; comparison tools can then compare like
      with like (the downstream comparison still reports "different at step 4" on OESVM1/OESVM1C in freq_elements2.op2, which is the
      row layout, not the values).
