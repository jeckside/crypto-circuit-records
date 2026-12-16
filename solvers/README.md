# Solvers

Open-source implementations of the synthesis and optimization tools used across `v1.0.0`, `v2.0.0`, `v3.0.0`, and `v4.0.0`. All Rust crates have zero external C/C++ dependencies and build with standard `cargo build --release`.

## Crates and Modules

1. **`boolhyperflux/` (`v4.0.0`, G48 / G48-v3):**
   - Pure-Rust AVX2 256-bit (`[u64; 4]`) zero-`NOT` 8-bit S-box optimizer (`boolhyperflux`). Implements incremental `O(1)` FO1 exact `care[w]`, 12 zero-alloc ODC/MITM/Hoist/Collision/Twist/Saddle passes, and **OP 12 `pass_linear_subdag_lns`** (`49.4x` geomean CPU speedup over Python `G45-v2`).

2. **`hyperflux_v25/` (`v4.0.0`, G49 / G57):**
   - Next-generation linear `GF(2)` Rust AVX2 optimizer (`hyperflux`) adding `O(V)` exact `d_req` pre-filtering, FO3 collisions, `move_layer_cut_resynth`, online `M <-> M^T` island flips, 4-role Macro-Basin Low-Depth Jumper, and Consensus-Core Bridge Path Relinking.

3. **`tensor_flip_v3/` (`v4.0.0`, G55-v2):**
   - `u64` binary tensor flip-graph with `O(1)` `u128` 2-step triangle lookahead and two-stage `(rank -> --sparse)` annealing (`32x7x7` `(3+3+2)` S-box factorization breaking the 82-AND barrier on Kuznyechik Pi and Whirlpool AD=4).

4. **`g50_slbeam/` (`v4.0.0`, G50):**
   - Depth-bounded two-sided `SL(m, F_2) x SL(n, F_2)` beam search for arbitrary rectangular and square `GF(2)` matrices.

5. **`quad_and_flip/` (`v4.0.0`, G54-B):**
   - Exterior-algebra (`\Lambda^2 F_2^n`) quadratic `#AND` flip-graph (`100M–10.9B flips/s`).

6. **`hyperflux/` (`v3.0.0`):**
   - Pure-Rust crate (`Cargo.toml`) producing 8 binaries: `hyperflux` (v23b), `sl_reduce_beam`, `gxor_beam`, `quotient_rnbp`, `quotient_hf`, `xiang_bp`, `half_dag_rnbp`, and `tensor_flip_v2`, plus portable Python ODC/CP-SAT modules in `hyperflux/python/`. See [`hyperflux/README.md`](hyperflux/README.md).

7. **`rust_solver/` (`v1.0.0` / `v2.0.0`):**
   - Multi-threaded linear `g-XOR` / `d-XOR` / `s-XOR` optimizer (`vset`, `lns`, `dual_lns`, `pincer_opt`) and zero-`NOT` S-box optimizer (`sbox_opt`).

8. **`mc90_hunter/` (`v2.0.0`):**
   - Search tool for the controlled AES MixColumns `90@4` hardware pair calibrated against `hardware/research/features.py`.

9. **`kraft_huffman_sat_engine/` (`v2.0.0`):**
   - Depth-rebalancing Rust engine paired with CaDiCaL SAT scripts for mid-depth `g-XOR` circuits.

10. **`sbox_transfer_and_sat/` (`v1.0.0` / `v2.0.0`):**
    - 2,040-automorphism `GF(2^8)^{-1}` conjugation and CaDiCaL SAT-LNS scripts (optional dependency: `python-sat`).
