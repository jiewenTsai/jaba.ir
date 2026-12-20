# jaba.ir 0.3.1

* Fixed a bug left by the 2026-12-10 split from jaba: `dist_spec_of()`, `ir_row_logdens()` and `ir_fun_env()` looked up
  jaba's distribution registry (`.jaba_reg`) and density and function tables (`vec_dist`, `vec_fun`) as if they were
  still in the same package, so registered distributions and the log density of a row failed inside jaba. They now read
  these tables from jaba's namespace when jaba is loaded (`jaba_side()`, `jaba_table()`), and `ir_row_logdens()` says
  that it needs jaba when jaba is not loaded.
* Fixed a silent error from 0.2.0: with no category axis to go by, `categorical(logit = g0 + z, dim = n)` read the data
  covariate `z` (length n) as the K class logits, so every unit got the whole vector `z`. A data column of length N now
  always stays per observation; such a model stops with "needs a slice" as before 0.2.0. Write the class axis with a
  length-K vector, e.g. `k01 * (g0 + z)` with `k01 = c(0, 1)`.

# jaba.ir 0.3.0

* The namespace exports only what jaba (RTMB) and jaba.torch call: 43 functions, down from 121. The other DSL and IR
  helpers stay in the package as internal functions (`jaba.ir:::name`). jaba's `import(jaba.ir, except = c(jaba))`
  keeps working: every name its `R/` and `tests/` use without a prefix is still exported.
* Removed from the exports, among others: the `dsl_*` building blocks except `dsl_dists()`, `dsl_translate()` and
  `dsl_set_inference()`; `ir_to_rtmb()`, `transform_plan()`, `marg_setup()`, `standardize_dist()`.

# jaba.ir 0.2.1

* `R/torch_ir_lower.R` (no callers) moved to the jaba.torch-legacy archive; `RTMB` declared in `Suggests`.
