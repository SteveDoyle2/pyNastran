# TODO: restore APIs dropped in the rewrite (head 0685807e vs 18e0b679)

The rewrite on `feat/fast-op2-mmap` (head `0685807e`, diverged from `18e0b679`: 22 ahead / 21 behind, merge base `22ffc99c`)
adds `read_r1tabrg`, `read_hisadd` (SOL 200 iteration history), `FastOP2Results`, `geom.py` and `compat.py`, but removes
APIs that a downstream OP2 -> JSON converter relies on. With the new head the converter raises `ImportError` and falls back
to `read_op2`.

## Removed from `tables.py`
- [ ] `read_block_identity(record_bytes, word_size)` -> dict with at least `superelement` (identity of a result block from its
      header record)
- [ ] `design_cycles_by_block(f)` -> `{block_index: (design_cycle, ...)}` (SOL 200 design cycle per result block)
- [ ] `polar_to_cartesian` and the polar (magnitude/phase) -> real/imaginary conversions of the complex stress and force tables:
      shells, solids, beams, `OESVM1C`

## Removed from `VectorTable`
- [ ] `step_block_index` (per step: index of the OP2 block the step came from)
- [ ] `step_design_cycle` (per step: SOL 200 design cycle)
- [ ] `title`, `subtitle`, `label`
- [ ] `analysis_code`

## Removed elsewhere
- [ ] `node_ids_by_step`
- [ ] `n_rows`

## Changed behaviour
- [ ] Superelement id: the loader reads it differently than before; the converter matches tables by
      (subcase, table code, analysis code, sort, superelement, block, design cycle, node count) in file order - the old
      keying by design cycle and block ordinal is gone.

## Still used and present (keep)
- `read_displacements`, `read_eigenvalues`, `TABLE_DISPATCHERS`, `ELEMENT_TYPE_TO_NAME`
- `VectorTable`: `steps`, `superelement`, `is_sort1`, `node_ids`, `grid_type`, `data`, `subcase`, `table_code`

## After restoring
- [ ] Keep the new `read_r1tabrg` / `read_hisadd` (iteration history: design variables, objective, constraints per cycle)
- [ ] Downstream then bumps its pin and adds the iteration history to its JSON export and comparison (needs `geom.py` and
      `compat.py` in the load order)
