# jaba.ir

Standalone Layer 1 package for `jaba` and `jaba.torch`:
- Embedded model DSL (`jaba_model()`, `dsl_translate()`)
- Graph IR & layer/transform planning (`build_ir()`, `ir_layer()`, `transform_plan()`)
- Dual-backend contract (`ir_validate()`, `ir_to_rtmb()`) and pure-R static sparse AST lowering (`ir_lower_linear()`, `ir_lower_scale()`, `ir_lower_x()`).
