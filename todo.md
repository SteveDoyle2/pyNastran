# TODO: Complex Element Results & Type Handling Fixes

Identified during downstream OP2 -> JSON converter audit across complex frequency response models (`freq_elements2.op2`, `api3.op2`, `ranco07a.op2`, etc.):

## 1. Bug Fixes in `tables.py`
- [ ] **`CaseElementDict.__getitem__` alias lookup:**
      Change `if key in self:` to `if super().__contains__(key):`.
      Because `CaseElementDict` overrides `__contains__` to return `True` for aliases, `key in self` called the overridden method and then invoked `super().__getitem__(alias)` on the underlying dict, raising `KeyError` on every alias lookup (e.g. `'CBAR-34'`).
- [ ] **Missing element name mapping for `CBEND`:**
      Add `69: "CBEND"` to `ELEMENT_TYPE_TO_NAME`.
      Currently, `CBEND` (present in `api3.op2`) is named `TYPE_69`, preventing downstream converters from finding it.
- [ ] **Missing table dispatchers for strain von Mises:**
      Add `"OSTRVM1": read_element_table` and `"OSTRVM1C": read_element_table` to `TABLE_DISPATCHERS`.
      Currently, `OESVM1` and `OESVM1C` are registered, but their strain counterparts are missing, causing `KeyError: 'OSTRVM1'` on models with von Mises strain output.

## 2. Complex Element Data Type & Layout Conversions (`format_code in (2, 3)`)
- [ ] **Standard Composite Stress & Strain (`OES1C`, `OSTR1C`, `numwide == 12`):**
      For element types `95, 97, 232, 233`, convert the 11 float columns `[layer, 5 real, 5 imag]` into 5 complex values of dtype `complex64` (`data_cols[:, 1:6] + 1j * data_cols[:, 6:11]`), preserving `layer_ids` separately.
      Currently left as `(nsteps, nplies, 11)` of `float32`, differing from `read_op2`'s `(nsteps, nplies, 5)` of `complex64` (e.g. in `ranco07a.op2`, `extfib_fr1.op2`).
- [ ] **Shell Element Forces (`OEF1`, `OEF1X`, `etype in (33, 74)`, `numwide == 17`):**
      For `CQUAD4` (33) and `CTRIA3` (74) with `numwide == 17`, convert the 16 float columns (8 real, 8 imag) into 8 complex forces of dtype `complex64` (`data_cols[:, :8] + 1j * data_cols[:, 8:]`).
      Currently left as `float32`, differing from `read_op2`'s `(nsteps, N, 8)` of `complex64` (e.g. in `freq_elements2.op2`, `api3.op2`).

## 3. Subcase Type Safety in `core.py`
- [ ] **Numpy integer handling in `FastOP2(..., subcases=...)`:**
      In `core.py`, update `if isinstance(subcases, int):` to `if isinstance(subcases, (int, np.integer)): self.subcases = {int(subcases)}`.
      Passing `np.int64` currently bypasses the integer branch and raises `TypeError: 'numpy.int64' object is not iterable`.

## 4. Architectural Note (Zero-Copy Design vs. Row Expansion)
- [ ] **Multi-node Shells & Solids in `OES1X` / `OESVM1`:**
      `read_op2` expands records into multiple rows per element (e.g., CQUAD4: 10 rows per element = 5 grid points x 2 surfaces; CHEXA: 9 rows per element = 1 center + 8 corners).
      `FastOP2` intentionally stores 1 contiguous row per element (`numwide - 1` columns) for zero-copy memory mapping.
      All numerical values (real and imaginary) are 100% verified present via `_assert_steps_contained`.

## 5. Review notes (downstream converter, 2026-12-08)
- [ ] **1a alias lookup:** check the same pattern in any overridden `get()` / `pop()` / `setdefault()` of `CaseElementDict`
      (an overridden `__contains__` used inside them recurses the same way).
- [ ] **1c von Mises tables:** register all von Mises variants symmetrically with the stress ones, including the SORT2 forms
      (`OESVM2` / `OSTRVM2` and their `C` variants, if the reader supports them), so the next model does not hit the same KeyError.
- [ ] **2a/2b polar data:** `format_code == 2` is real/imaginary, `format_code == 3` is magnitude/phase. `re + 1j*im` is only valid for
      2; for 3 the new paths must reuse the existing `polar_to_cartesian` conversion used by the other stress/force tables, otherwise
      polar files are silently wrong. Add one test file with format_code 3 if one exists in the set.
- [ ] **2a layer ids:** the layer id is an integer in the record; take `layer_ids` from the int32 view of the same bytes, not from a
      float32 cast of the column. Verify the composite `numwide` against the reference files instead of assuming 12.
- [ ] **2b corner forces:** the bilinear / corner variants (CQUAD4 type 144, CQUAD8 64, CTRIA6 75, ...) have other `numwide` values
      and stay float32 after this change - either convert them the same way or list them here as open.
- [ ] **3 subcases:** accept an iterable of numpy integers as well: `{int(s) for s in subcases}`.
- [ ] **4 row layout:** the one-row-per-element design is right (zero copy). It probably explains the remaining "different at step 4"
      on OESVM1/OESVM1C in freq_elements2.op2 in the downstream comparison (different row layout, same values). Proposal: an optional,
      non-copying `expand_rows()` view that yields the read_op2 shape (grid/surface rows), so comparison tools compare like with like
      while storage stays unchanged.
