# jaba.ir 0.3.0

* The namespace exports only what jaba (RTMB) and jaba.torch call: 43 functions, down from 121. The other DSL and IR
  helpers stay in the package as internal functions (`jaba.ir:::name`). jaba's `import(jaba.ir, except = c(jaba))`
  keeps working: every name its `R/` and `tests/` use without a prefix is still exported.
* Removed from the exports, among others: the `dsl_*` building blocks except `dsl_dists()`, `dsl_translate()` and
  `dsl_set_inference()`; `ir_to_rtmb()`, `transform_plan()`, `marg_setup()`, `standardize_dist()`.

# jaba.ir 0.2.1

* `R/torch_ir_lower.R` (no callers) moved to the jaba.torch-legacy archive; `RTMB` declared in `Suggests`.
