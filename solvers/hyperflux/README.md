# `solvers/hyperflux`

Pure-Rust linear-circuit synthesis tools and portable Python modules for exact ODC S-box optimization, Tellegen transposition, matrix automorphisms, and CP-SAT extraction.

## Building the Rust Binaries

```bash
cd solvers/hyperflux
cargo build --release
./target/release/hyperflux selftest
```

Binaries built in `target/release/`:

- `hyperflux` — Incremental ValueSet `d-XOR`/`g-XOR` optimizer with non-local associative pivot hoisting (`move_global_hoist`), global FO1/FO2 intersection collapse (`R(u1) cap R(u2)`), slack-aware reparenting, context-aware submatrix BnB, and internal slice dualization.
- `sl_reduce_beam` — Two-sided `SL(n, F_2) x SL(n, F_2)` row-and-column lookahead beam reducer.
- `gxor_beam` — Two-sided general `g-XOR` middle-meet beam synthesizer.
- `quotient_rnbp`, `quotient_hf` — Equivariant orbit-quotient solvers over subgroups of `Aut(M)`.
- `xiang_bp`, `half_dag_rnbp`, `tensor_flip_v2` — Cancellation-aware constructive synthesis, half-DAG tail resynthesis, and incremental bilinear tensor flip-graph search.

## Python Modules (`python/`)

All modules in `python/` use repo-relative paths and import cleanly with Python 3.10+ (`ortools` is optional and only needed for the `*_cpsat.py` / `superbank_colgen.py` solvers):

- `circuit_core.py`, `sbox_core.py` — NCFF/SLP I/O, matrix parsing, and exact linear / 256-input S-box verifiers.
- `sbox_odc.py` — Exact 256-bit observability care-set computation, 0-gate ODC substitution, fanout-1 ODC pair collapse, joint ODC wire fusion, global associative hoisting, and nonlinear FO1 intersection collapse.
- `tellegen_dual.py`, `kuznyechik_dual_cpsat.py` — Exact rectangular Tellegen transposition (`G(M^T) = G(M) + m - n`) and 255-universe CP-SAT synthesis.
- `matrix_automorphism.py`, `quotient_solver.py` — Exact `Aut(M)` detection and quotient lifting.
- `superbank_colgen.py` — Dual-priced column generation over pooled DAG banks.
