# TODO: open items found while bumping a downstream pin to 17147687

Checked by a downstream OP2 -> JSON converter against 139 OP2 files and `read_op2` / `read_op2_geom`. The restored helpers and the
R1TABRG / HISADD decoders work (model_200: 5 responses, 54 cycles, objective 359.34 and design variables (0, -0.3822, 1.6906) in
cycle 1 agree with the f06). Still open:

## SOL 200 tables
- [x] `DBCOPT` decodes empty: 0 design variables on model_200 and on the NX topology files, although DBCOPT holds 3 design variables
      there; the record lengths differ from what the decoder expects.
- [x] `DESCYC` decodes empty on the same files (same symptom).

## Geometry reader (`geom.py`)
- [x] `pshell` returns PCOMP property ids (6, 7 on modes_elements.op2) as `ShellProperty`, plus an id 9 with garbled fields.
- [x] Node ids differ from `read_op2_geom` on modes_elements.op2 (34-38 where pyNastran has 60-64); positions with cp=0 match.
      Id mapping or decoding difference - not investigated.
- [x] Fewer element types than `read_op2_geom` (20 vs 46 elements on modes_elements.op2); fewer coordinate systems and properties.

## Results (old, still open)
- [x] `OESVM1` / `OESVM1C` in elements/freq_elements2.op2: 44 and 104 values present in `read_op2` are missing in FastOP2.

## Not tested downstream
- compat facade: `spc_forces`, `mpc_forces`, `eigenvalues`, `grid_point_forces`
