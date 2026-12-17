# Solvers

Open-source implementations of the synthesis and optimization tools used across `v1.0.0`, `v2.0.0`, `v3.0.0`, `v4.0.0`, and `v5.0.0`. All Rust crates have zero external C/C++ dependencies and build with standard `cargo build --release`.

## Crates and Modules

1. **`gl8_tensor_v4/` (`v5.0.0`, G59-v2):**
   - Pure-Rust `GL(8, F_2)` + `(4+2+2)` Multi-Block Birthday-Collision Bilinear Rank-Drop + flip-graph rank/sparsity engine (`gl8_tensor_v4`). Packs linearly independent birthday collisions of the `32 x 15 x 3` cross-bilinear tensor into `P in GL(15, F_2)` with per-block `Q_m in GL(3, F_2)`, breaking GOST Kuznyechik Pi (`80 -> 74 AND`, `437 -> 428G`) and ISO Whirlpool `AD=4` (`79 -> 75 AND`). Wins `4W-0L-0T` (`-7 AND` on all 4 standards) in equal-CPU A/B testing vs `tensor_flip_v3`.

2. **`boolhyperflux_v2/` (`v5.0.0`, G60):**
   - Next-generation pure-Rust AVX2 256-bit (`[u64; 4]`) zero-`NOT` 8-bit S-box optimizer (`boolhyperflux_v2`) extending `boolhyperflux` (`G48-v3`) with **OP 13** exact 256-bit ODC superset-filtered cone collapse, **OP 14** non-local distributive AND factoring, and **OP 15** layer-slice exact BnB linear sub-DAG LNS with 3-input free global context wires (zero throughput penalty; `5W-3L-2T` on fresh basins vs `G48-v3`).

3. **`hyperflux_v26/` (`v5.0.0`, G63):**
   - Next-generation linear `GF(2)` Rust AVX2 optimizer (`hyperflux`) extending `hyperflux_v25` with 3-Layer Mid-Layer Bottleneck Sandwich (`move_midlayer_bottleneck_swap`), 3-input free global context harvesting, and 1,400-node exact local BnB (`1W-0L-7T` vs `v25`, zero CPU regression).

4. **`boolhyperflux/` (`v4.0.0`, G48 / G48-v3):**
   - Pure-Rust AVX2 256-bit (`[u64; 4]`) zero-`NOT` 8-bit S-box optimizer (`boolhyperflux`). Implements incremental `O(1)` FO1 exact `care[w]`, 12 zero-alloc ODC/MITM/Hoist/Collision/Twist/Saddle passes, and **OP 12 `pass_linear_subdag_lns`** (`49.4x` geomean CPU speedup over Python `G45-v2`).

5. **`hyperflux_v25/` (`v4.0.0`, G49 / G57):**
   - Next-generation linear `GF(2)` Rust AVX2 optimizer (`hyperflux`) adding `O(V)` exact `d_req` pre-filtering, FO3 collisions, `move_layer_cut_resynth`, online `M <-> M^T` island flips, 4-role Macro-Basin Low-Depth Jumper, and Consensus-Core Bridge Path Relinking.

6. **`tensor_flip_v3/` (`v4.0.0`, G55-v2):**
   - `u64` binary tensor flip-graph with `O(1)` `u128` 2-step triangle lookahead and two-stage `(rank -> --sparse)` annealing (`32x7x7` `(3+3+2)` S-box factorization breaking the 82-AND barrier on Kuznyechik Pi and Whirlpool AD=4).

7. **`g50_slbeam/` (`v4.0.0`, G50):**
   - Depth-bounded two-sided `SL(m, F_2) x SL(n, F_2)` beam search for arbitrary rectangular and square `GF(2)` matrices.

8. **`quad_and_flip/` (`v4.0.0`, G54-B):**
   - Exterior-algebra (`\Lambda^2 F_2^n`) quadratic `#AND` flip-graph (`100M–10.9B flips/s`).

9. **`hyperflux/` (`v3.0.0`):**
   - Pure-Rust crate (`Cargo.toml`) producing 8 binaries: `hyperflux` (v23b), `sl_reduce_beam`, `gxor_beam`, `quotient_rnbp`, `quotient_hf`, `xiang_bp`, `half_dag_rnbp`, and `tensor_flip_v2`, plus portable Python ODC/CP-SAT modules in `hyperflux/python/`. See [`hyperflux/README.md`](hyperflux/README.md).

10. **`rust_solver/` (`v1.0.0` / `v2.0.0`):**
    - Multi-threaded linear `g-XOR` / `d-XOR` / `s-XOR` optimizer (`vset`, `lns`, `dual_lns`, `pincer_opt`) and zero-`NOT` S-box optimizer (`sbox_opt`).

11. **`mc90_hunter/` (`v2.0.0`):**
    - Search tool for the controlled AES MixColumns `90@4` hardware pair calibrated against `hardware/research/features.py`.

12. **`kraft_huffman_sat_engine/` (`v2.0.0`):**
    - Depth-rebalancing Rust engine paired with CaDiCaL SAT scripts for mid-depth `g-XOR` circuits.

13. **`sbox_transfer_and_sat/` (`v1.0.0` / `v2.0.0`):**
    - 2,040-automorphism `GF(2^8)^{-1}` conjugation and CaDiCaL SAT-LNS scripts (optional dependency: `python-sat`).
