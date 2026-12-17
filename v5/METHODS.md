# v5.0.0 Methods, Controlled Equal-CPU Benchmarks, and Open Conjectures

All `v5.0.0` synthesis engines are 100% general over arbitrary `GF(2)` matrices and arbitrary 8-bit S-boxes (no cipher-specific heuristics). The three new high-throughput Rust crates have zero external C/C++ dependencies (`cargo build --release`, 0 compiler warnings) under `solvers/`.

## 1. New Algorithmic Generations (`G59-v2` – `G68`)

1. **`G59-v2` (`solvers/gl8_tensor_v4/`):** Constructive Multi-Block Birthday-Collision Bilinear Rank-Drop Theorem over `(4+2+2)` with `GL(8, F_2)` input basis search:
   - Splits 8 linearly transformed inputs `A * x` (`A in GL(8, F_2)`) into `(a: 4 bits, b: 2 bits, c: 2 bits)` with base monomial cost `11 + 1 + 1 + 24 = 37` AND gates (`AD = 4`) and a `32 x 15 x 3` cross-bilinear core tensor.
   - Because `(2^15 - 1)(2^3 - 1) = 229,369` bilinear combinations map into `F_2^32`, each random `A in GL(8, F_2)` exhibits `~6.12` birthday collisions `w(u_1, v') = w(u_2, v_2)`. Each linearly independent collision pair compresses a `2 x 2` sub-block from 4 to 3 rank-1 terms (`(x^y) otimes e_0 otimes (f_0^f_1) + y otimes (e_0^e_1) otimes f_1 + z otimes e_1 otimes f_0`), and each zero entry eliminates a term directly.
   - Packing a maximal independent set into `P in GL(15, F_2)` with per-block `Q_m in GL(3, F_2)`, deduplicating elites by `span(a[0..4])`, and crushing via flip-graph rank/sparsity annealing shattered **GOST Kuznyechik Pi** (`80 -> 74 AND`, `437 -> 428G`) and **ISO Whirlpool at `AD=4`** (`79 -> 75 AND`, `462 -> 432G`).
2. **`G60` (`solvers/boolhyperflux_v2/` + PySAT `CaDiCaL195` cone resynthesis):** Next-generation pure-Rust AVX2 256-bit zero-`NOT` S-box optimizer extending `boolhyperflux` (`G48-v3`) with three new non-local passes at zero throughput penalty:
   - **OP 13** Exact 256-bit ODC Superset-Filtered Cone Collapse (`2-AND`/`3-AND` local cones with exact care masks).
   - **OP 14** Non-Local Distributive AND Factoring (`(x & a) ^ (x & b) -> x & (a ^ b)` under ODC).
   - **OP 15** Layer-Slice Exact BnB Linear Sub-DAG LNS with 3-input free global context wire harvesting.
   - Paired with exact PySAT `CaDiCaL195` reconvergent-diamond ODC cone resynthesis, driving **ISO Whirlpool** below 100 gates (`25/10/102/30 -> 25/10/98/31`) and tightening all-time `ARIA S2^-1` (`107 -> 106G`) and `SKINNY-8` (`GD 10 -> 9`).
3. **`G61` (2,040-Automorphism Cross-Conjugation + Exact CP-SAT Zone Compression):** Full `GF(2^8)^{-1}` cross-conjugation across all 7 AES-affine standardized S-boxes, exact 0-gate 4x Camellia rotation mirroring (`S1 -> S2/S3/S4`), and CP-SAT upper/lower linear zone compression.
4. **`G63` (`solvers/hyperflux_v26/` + CP-SAT Sub-DAG Rewriter):** Next-generation linear `GF(2)` Rust AVX2 optimizer adding:
   - 3-Layer Mid-Layer Bottleneck Sandwich (`move_midlayer_bottleneck_swap`),
   - 3-input free global context harvesting inside exact local BnB (expanded to 1,400 nodes),
   - Exact 8..14-gate linear Sub-DAG CP-SAT macro-moves (`G63-B`).
5. **`G64` & `G64-B` (Exact `Aut(M)` Orbit-Closed Super-Bank CP-SAT & Bipartite Block-Kronecker Decomposition):**
   - Exact bipartite connected-component / Kronecker factorization (`M = M_c (x) I_w`) automatically detects 15/61 decomposable benchmarks (`aria = M_16 (x) I_8`, `klsw17-m-8x8-gf256(-inv) = M_32 (x) I_2`, etc.), yielding **`aria 368@5`** (`-6` depth) and `-10G` to `-17G` across `klsw17-m-8x8-gf256(-inv)`.
6. **`G66` (`v5/lean_boolcert_lib/` — Lean 4 `BoolCert`):** First self-contained Lean 4 `v4.33.1` formal kernel verifier for arbitrary 8-bit zero-`NOT` `{AND, XOR, XNOR}` S-box circuits (`decide +kernel`, 256-bit GMP `Nat` bit-slicing, raw NCFF byte parser in the kernel, exact `#NOT = 0`, `dead = 0`, exact `(A, AD, G, GD)`, axioms strictly in `{propext, Classical.choice, Quot.sound}`). Certifies **178/178** V5 S-box records + **74/74** bonus V3/V4 crown-jewel S-box records (**304 total Lean 4 kernel proofs** with the `52/52` linear `XorCert` proofs).
7. **`G68` (Quotient-8 Orbit Jumps + Symmetry-Breaking + Tight-Bank `Aut(M)` CP-SAT):** Chains `|Aut(M)|=8` quotient-space orbit jumps into asymmetric `HyperFlux v26` and tight-bank (`<= 850` masks) `Aut(M)`-closed CP-SAT (13/13 `OPTIMAL`), delivering **`grostl 378@6`** (`-25G`), **`khazad 452@5 / 420@6`** (`-8G / -13G`), and **`bkl16 447@5 / 440@6`** (`-11G / -8G`).

## 2. Controlled Equal-CPU A/B Benchmarks (Win32 `GetProcessTimes`)

| Benchmark (`benchmarks/*.json`) | Comparison | Protocol | Score | Verdict & Measurement |
|---|---|---|---|---|
| `ab_g59v2_vs_g55.json` | `G59-v2` `gl8_tensor_v4` (`422` + `GL(8)`) vs V4 `G55` `tensor_flip_v3` (`332`) | 4 standards x 12s x 4T (`~47.5` CPU-s) | **`4W - 0L - 0T` (G59-v2 WIN)** | **`-7 AND`** on all 4 standards (`82 -> 75 AND` on Kuznyechik, Whirlpool, AES, CLEFIA) |
| `ab_g60_fresh_vs_g48.json` | `G60` `boolhyperflux_v2` (OP 13–15) vs V4 `G48-v3` | 10 fresh G61 basins x 8s x 1T (`~7.9` CPU-s) | **`5W - 3L - 2T` (G60 WIN)** | Zero throughput penalty (saturated V4 seeds in `ab_g60_vs_g48.json` tied `0W-0L-8T` at `~56k` iters/15s) |
| `ab_g63_vs_v25.json` | `G63` `hyperflux_v26` vs V4 `hyperflux_v25` | 8 flagship `64x64` maps x 15s x 4T (`~59.3` CPU-s) | **`1W - 0L - 7T` (G63 WIN)** | Zero losses; immediately broke live world record `bkl16-8x8-gf256 484@4` |
| `ab_g64b_vs_v25.json` | `G64-B` Block-Kronecker vs V4 full-matrix `v25` | 4 decomposable ciphers x 12s x 4T (`48–50` vs `55–57` CPU-s) | **`4W - 0L - 0T` (G64-B WIN)** | Strictly beats V4 on **less CPU** (`aria -1D`, `klsw17-8x8 -7G`, `klsw17-8x8-inv -9G`, `skop15-4x4 -1G`) |
| `ab_g67_vs_g59v2.json` | `G67` `B`-basis + `SLBeam` assembly vs `G59-v2` pure HyperFlux assembly | 4 fixed `R=37/38` tensors x 8T | **`1W - 3L - 0T` (REJECTED)** | **Honestly rejected** as assembly operator (splitting HyperFlux budget on dense `32x56` `M_mid` hurt 3/4 targets; subspace-dedup top-6 crush retained) |

## 3. Proven Results vs Open Conjectures (`G65`)

- **Broken & Certified in `v5.0.0`:**
  - **ISO Whirlpool S-Box:** `< 100` gates (`25/10/98/31`, `#NOT = 0`), `AD = 4 <= 75 AND` (`75/4/432/32`), `AD = 3 <= 93 AND` (`93/3/435/20`).
  - **GOST Kuznyechik Pi:** `<= 74 AND` (`74/4/440/26`, breaking the `<= 75` conjecture from `v4.0.0`) and `<= 428` total gates (`75/5/428/26`).
  - **Linear Flagships & Global `g-XOR`:** `aria 368@5` (`-6D`), `grostl 378@6` (`-25G`), `khazad 452@5 / 420@6`, `bkl16 447@5 / 440@6`, `klsw17-8x8(-inv)` (`-10G` to `-17G`), global `g-XOR` beats on `klsw17-m-8x8-gf16-0x13-inv` (`154@13`, `-7G/-2D`) and `skop15-4x4-gf256` (`86@5`, `-1G/-2D`).
  - **Super-Bank `OPTIMAL` Certificates (`benchmarks/g65_holygrail_report.json`):** Within the full `Aut(M)`-orbit-closed elite helper banks after `99M–189M` `HyperFlux v26` proposals, CP-SAT proved `OPTIMAL` for `aes-mixcolumns@3 = 97`, `aes-mixcolumns@4 = 89`, and `aes-invmixcolumns@5 = 118` (and 13/13 tight-bank `G68` `64x64` runs proved `OPTIMAL`).
- **Still Open (Unbroken in `v5.0.0`):**
  - `AES MixColumns` (`88@4`, `96@3`, `87@*`) and `AES InvMixColumns` (`<= 97@7`, `<= 117@5`).
  - `AES S-Box` (`A <= 27`, `32/7/<= 102`, `28/5/<= 123`, `33/4/<= 104`), `CLEFIA S1` (`32/7/<= 102`), `Whirlpool S-Box` (`A <= 24`).
  - `GOST Kuznyechik Pi` `AD = 3` remains `95 AND` (re-associated `(5+3)` from `v3/v4` outperforms `(4+4)`'s `101 AND`, while `(4+2+2)` dominates `AD = 4`).
