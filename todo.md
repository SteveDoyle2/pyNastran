# TODO: open items after 2d24e152

Checked by a downstream OP2 -> JSON converter (139 OP2 files, against `read_op2` / `read_op2_geom`). Fixed and confirmed on 2d24e152:
DBCOPT (model_200 54x3, first row as in the f06; NX topology files 22x576 and 21x64), DESCYC (cycle number), PCOMP split from pshell,
node ids and positions, all element types; compat facade runs without errors. Still open:

## Results
- [ ] `OESVM1` / `OESVM1C` in elements/freq_elements2.op2 still differ from `read_op2` ("different" at step 4): 44 and 104 values
      present in `read_op2` are missing in FastOP2.

## Geometry reader
- [ ] Node lists: where `read_op2_geom` keeps a `None` placeholder for a missing midside or second node, FastOP2 drops the entry, so
      node positions inside the element's list shift (4 elements on modes_elements.op2). Keeping a placeholder (e.g. 0) would keep
      positions aligned with the element's node order.
- [ ] `pcomp` also lists pid 9 on modes_elements.op2, which `read_op2_geom` drops (it flags bad fields for that property) - check
      whether pid 9 is a real PCOMP or a decoding artefact.

## Not compared yet
- compat facade values (`spc_forces`, `mpc_forces`, `eigenvalues`, `grid_point_forces`) against `read_op2`.
