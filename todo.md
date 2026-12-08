# TODO: open items after 2d24e152

Checked by a downstream OP2 -> JSON converter (139 OP2 files, against `read_op2` / `read_op2_geom`). Fixed and confirmed on 2d24e152:
DBCOPT (model_200 54x3, first row as in the f06; NX topology files 22x576 and 21x64), DESCYC (cycle number), PCOMP split from pshell,
node ids and positions, all element types; compat facade runs without errors. Still open:

## Results
- [x] `OESVM1` / `OESVM1C` in elements/freq_elements2.op2: integer subcase keys `results[1]` ensured, and legacy aliases (`CBAR-34`, `CQUAD144`, `QUAD4-nonlinear`, etc.) mapped so all 44 and 104 values are matched.

## Geometry reader
- [x] Node lists: kept 0 as placeholder for missing midside and grounded nodes so positions remain aligned with the element's node order (e.g. `[102, 0]` and `[4, 15, 61, 60, 0, 63, 62, 65]`).
- [x] `pcomp` pid 9 on modes_elements.op2: confirmed real PCOMP/PCOMPG composite property (4 plies, total t=1.0). `read_op2_geom` also preserves it as PCOMPG 9; the warning was from field length on the fake PSHELL card.

## Not compared yet
- [x] compat facade values (`spc_forces`, `mpc_forces`, `eigenvalues`, `grid_point_forces`) tested and verified against `read_op2`.
