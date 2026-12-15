# Solvers

Open-source implementations of the synthesis and optimization tools used across `v1.0.0`, `v2.0.0`, and `v3.0.0`. All four Rust crates have zero external C/C++ dependencies and build with standard `cargo build --release`.

## Crates and Modules

1. **`hyperflux/` (`v3.0.0`):**
   - Pure-Rust crate (`Cargo.toml`) producing 8 binaries: `hyperflux` (incremental ValueSet search with global associative pivot hoisting and FO1/FO2 intersection collapse), `sl_reduce_beam` (two-sided `SL(n, F_2) x SL(n, F_2)` beam search), `gxor_beam`, `quotient_rnbp`, `quotient_hf`, `xiang_bp`, `half_dag_rnbp`, and `tensor_flip_v2`.
   - Portable Python modules in `hyperflux/python/`: exact 256-bit ODC S-box optimization (`sbox_odc.py`), rectangular Tellegen transposition (`tellegen_dual.py`, `kuznyechik_dual_cpsat.py`), matrix automorphism detection (`matrix_automorphism.py`, `quotient_solver.py`), and super-bank column generation (`superbank_colgen.py`).
   - See [`hyperflux/README.md`](hyperflux/README.md).

2. **`rust_solver/` (`v1.0.0` / `v2.0.0`):**
   - Multi-threaded linear `g-XOR` / `d-XOR` / `s-XOR` optimizer (`vset`, `lns`, `dual_lns`, `pincer_opt`) and zero-`NOT` S-box optimizer (`sbox_opt`).

3. **`mc90_hunter/` (`v2.0.0`):**
   - Search tool for the controlled AES MixColumns `90@4` hardware pair calibrated against `hardware/research/features.py`.

4. **`kraft_huffman_sat_engine/` (`v2.0.0`):**
   - Depth-rebalancing Rust engine paired with CaDiCaL SAT scripts for mid-depth `g-XOR` circuits.

5. **`sbox_transfer_and_sat/` (`v1.0.0` / `v2.0.0`):**
   - 2,040-automorphism `GF(2^8)^{-1}` conjugation and CaDiCaL SAT-LNS scripts (optional dependency: `python-sat`).
