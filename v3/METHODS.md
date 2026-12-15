# Methods and Benchmarks (v3.0.0)

This note summarizes the synthesis and optimization methods behind the 346 circuits in `v3/`, along with controlled equal-CPU comparisons and open questions.

## 1. Linear GF(2) Circuit Optimization

### 1.1 Pure-Rust Incremental ValueSet Search (`solvers/hyperflux`)

`hyperflux` is a cache-local Rust implementation of depth-bounded (`d-XOR`) and unconstrained (`g-XOR`) incremental ValueSet search using flat arenas, `u32` wire identifiers, and SIMD-friendly bitmasks. In a controlled 25-second equal-CPU benchmark across six calibration matrices (`benchmarks/equal_cpu/hyperflux_vs_xorflux9.json`), it reaches 5.7x to 16.7x higher proposal throughput per core than the C++17 `XORFlux v9` kernel and improves on all six benchmarks under equal CPU time.

Two non-local operators account for most improvements on saturated DAGs:

1. **Global associative pivot hoisting (`move_global_hoist`):** Scans all fanout-1 linear chains `z = (a ^ b) ^ c` in `O(G)` time and groups missing intermediate masks `a ^ c` across the entire circuit. Any mask already present yields an immediate single-gate deletion; any missing mask appearing in `k >= 2` distant chains is materialized once for a net reduction of `k - 1` gates.
2. **Global fanout-1/2 intersection collapse (`R(u1) cap R(u2)`):** Deterministically computes valid slack-respecting replacement sets for fanout-1 and fanout-2 gates and identifies pairs sharing a common single-gate replacement or free deletion. In an equal-CPU A/B comparison (`benchmarks/equal_cpu/ab_fo1_collision.json`), this strictly improved over the prior revision (`1W-0L-5T`, e.g., `grostl` `371@11` vs `373@12` from cold start).

### 1.2 Two-Sided `SL(n, F_2) x SL(n, F_2)` Beam Search (`sl_reduce_beam`, `gxor_beam`)

Standard row-reduction heuristics (Xiang 2020, Lin 2021) factor a matrix from one side only. `sl_reduce_beam` applies both left row operations and right column operations (`L_k ... L_1 M R_1 ... R_l = P`), meeting in the middle. In equal-CPU benchmarks (`benchmarks/equal_cpu/ab_sl_beam_vs_rnbp.json`), two-sided beam reduction beat one-sided reduction `8W-0L` by 20 to 42 gates, beat full `RNBP + Xiang` on 3 of 4 `32x32` benchmarks, and found `clefia-m1` `98@13` from scratch. `gxor_beam` lifts this two-sided search to general non-in-place `g-XOR` circuits (`5x-10x` faster than RNBP on `64x64` and `128x128` matrices; `benchmarks/equal_cpu/ab_gxor_beam_vs_rnbp.json`).

### 1.3 Rectangular Tellegen Transposition and Orbit-Quotient Synthesis

Reversing all edges of a linear DAG yields a circuit for the transposed matrix `M^T` with exact gate count `G(M^T) = G(M) + m - n` (accounting for zero rows, unit rows, and duplicate columns). Two applications stand out:

- **GOST Kuznyechik single-step `l`-function (`8 x 128` -> `128 x 8`):** In the transposed direction, every possible intermediate wire lies in the finite 255-element space `F_2^8 \ {0}`. Solving the complete 255-variable time-indexed CP-SAT formulation directly produced the exact distinct-mask Pareto points `168@7`, `167@8`, `166@9`, and `165@20`.
- **Orthogonal transposition ping-pong (`M <-> M^T`):** Because bottom-up local search moves from inputs toward outputs, local minima of `M` are generally not local minima of `M^T`. Alternating search in primal and transposed space reduced the global `g-XOR` minimum on 14 of 14 targeted square matrices.
- **Matrix automorphism quotients (`quotient_rnbp`, `quotient_hf`):** Detecting `Aut(M)` automatically and synthesizing over subgroups (`|G| = 8 -> 4 -> 2 -> 1`) compresses symmetric `64x64` matrices into 20 to 65 canonical orbit gates before symmetry breaking.

### 1.4 Controlled Three-Arm Strict vs. Repair Ablation (`benchmarks/ablation/`)

Starting from `Joe-b-20/xor-circuit-research@b1583caa` seeds on `khazad@5`, `fox-mu8@6`, `whirlpool-maelstrom@5`, and `bkl16-8x8-gf256@4` (20 workers x 600 s = 3.33 CPU-h per arm):

| Arm | Configuration | Total gates saved | Final results |
|---|---|---:|---|
| A | 100% strict `XORFlux v9` | -7 | `466@5`, `536@6`, `418@5`, `508@4` |
| B | 80% strict / 20% `+1`-depth repair | -13 | `465@5`, `535@6`, `416@5`, `506@4` |
| C | Ping-pong (30 s SAT/Rust/dual kick + 170 s strict `v9`) | -18 | `463@5`, `534@6`, `415@5`, `505@4` |

Telemetry from `bench9/analyze.py` (`benchmarks/ablation/analyze_arm{A,B,C}.md`) shows that in Arm B, `depth.repair` generated 2,459,000 proposals (5.3% of total CPU) with 0.00% acceptance (0 accepted moves, 0 of 29 target-depth wins, 393 repair restarts). External non-local kicks (CaDiCaL SAT-LNS, Rust dual-LNS, or transpose-dual rebalancing) jump between basins at fixed depth `D` without triggering repair-revert loops.

## 2. Nonlinear 8-Bit S-Box Synthesis (`{AND, XOR, XNOR}`, `#NOT = 0`)

### 2.1 Exact 256-Bit Observability Don't-Care (ODC) Optimization (`solvers/hyperflux/python/sbox_odc.py`)

For every internal wire `w` of an 8-bit S-box circuit, bit-parallel forward toggle propagation computes the exact 256-bit observability care-set `care[w]` (the set of inputs `x in {0..255}` for which inverting `w(x)` changes at least one primary output bit `y_0..y_7`). This enables four exact rewrite operators that preserve `256/256` correctness and `#NOT = 0`:

1. **0-gate ODC substitution:** Replace wire `u2` with an existing wire `u1` whenever `((val[u1] ^ val[u2]) & care[u2]) == 0` (or with free `XOR <-> XNOR` polarity absorption at linear consumers).
2. **Fanout-1 ODC pair collapse and AND elimination:** Replace a gate `z` and its fanout-1 parent `u` by a single gate `p op q` matching `val[z]` on `care[z]`.
3. **Joint ODC-compatible wire fusion:** Replace two distinct gates `(u1, u2)` satisfying `(((val[u1] ^ s1) ^ (val[u2] ^ s2)) & care[u1] & care[u2]) == 0` by a single gate matching their union care-set `care[u1] | care[u2]`.
4. **Global associative hoisting and FO1 intersection collapse** lifted to the `{AND, XOR, XNOR}` basis via canonical truth tables `min(tt, ~tt)`.

Running joint ODC fusion on every step introduces per-step overhead (`benchmarks/equal_cpu/ab_odc_fusion.json`); scheduling it periodically (1 in 12 iterations) alongside fast pair collapse and hoisting yielded `clefia-s1` `32/7/103/27`, `aes-sbox` `28/5/124/27`, `sm4-sbox` `32/7/106/28` and `28/5/127/28`, `camellia-s1..s4` `32/5/108/26`, and `whirlpool-sbox` `25/9/105/30`.

### 2.2 Exact Linear-Zone CP-SAT and 2,040-Automorphism Conjugation

- **255-universe Top/Bottom zone CP-SAT:** Solves the exact optimal 8-bit input and output linear layers over all 255 nonzero vectors of `F_2^8`.
- **Zero-AD-constraint multi-zone CP-SAT:** When every `AND` gate's minimum multiplicative depth already satisfies the target `AD` and candidate linear recipes are filtered by `AD` legality beforehand, explicit `ad_v` constraints can be omitted without loss of soundness. This reduces recipe counts by 46% to 59% and speeds up CP-SAT optimality proofs by ~4.5x (`benchmarks/equal_cpu/ab_zero_ad_cpsat.json`).
- **2,040-automorphism conjugation:** Conjugates compact `GF(2^8)^{-1}` cores across all `255 x 8 = 2,040` field automorphisms with exact affine-constant transport (`e' = B_m(0x63) ^ e_b`), followed by exact 0-gate bit-rotation derivation for `Camellia S2..S4`.

## 3. Rejected Approaches and Open Questions

- **Rejected during A/B testing:** Random 15 to 30-gate macro-subDAG window replacement (`Delta = 0` on mature `64x64` circuits), random 3-to-2 cluster deletion (`0 / 17,595` acceptances; `benchmarks/equal_cpu/ab_v22_vs_v21b.json`), and per-step full ODC fusion (replaced by periodic scheduling).
- **Open questions:** Whether `GF(2^8)^{-1}` admits an implementation with `A <= 27` `AND` gates, whether `AES S-Box` reaches `32/7/102`, and whether `AES MixColumns` admits `88@4`, `96@3`, or `87@*` remain open. Super-bank CP-SAT certificates confirm local optimality within 5,000 to 12,000 pooled recipes for `aes-mixcolumns` (`89@4`, `97@3`) and `aes-invmixcolumns` (`118@5`), and a subspace argument proves layer-1 helper dimension `K_1 >= 10` at depth 3 for `aes-mixcolumns`.
