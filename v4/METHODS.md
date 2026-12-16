# v4.0.0 Methods, Controlled Equal-CPU Benchmarks, and Open Conjectures

All `v4.0.0` synthesis engines are 100% general over arbitrary `GF(2)` matrices and arbitrary 8-bit S-boxes (no cipher-specific heuristics), implemented in zero-dependency pure Rust (`-C target-cpu=native`, 0 compiler warnings) under `solvers/`.

## 1. New Algorithmic Generations (`G48` – `G58`)

1. **`G48` / `G48-v3` (`solvers/boolhyperflux/`):** Native Rust AVX2 256-bit (`[u64; 4]`) zero-`NOT` S-box engine replacing Python ODC loops (`G39`/`G45-v2`):
   - Exact 256-bit `care[w]` via `O(1)` FO1 propagation theorem + bitset-restricted descendant-cone toggle (`26–29 us` on 103-gate S-boxes; `161 us` on 437-gate Kuznyechik Pi, bit-for-bit verified against brute force in `selftest`).
   - 12 zero-allocation passes: ODC 0-gate merge, ODC AND-killer, ODC AND-input/depth shrink, ODC FO1 pair collapse/tunnel, Joint ODC Fusion (`2-AND -> 1-AND/1-XOR`), exact MITM 3-for-2 & `2-AND -> 1-AND+XOR` ODC resynthesis, global k-way associative hoist, nonlinear `R(u1) \cap R(u2)` FO1+FO2 collision engine, `GL(2, F_2)` AND-star twist + 2-AND bilinear shear + polarity twist, critical-path depth tree-balance, chained `+1` FO2 saddle bursts, and **OP 12 `pass_linear_subdag_lns`** (extracting connected `5..12`-gate linear sub-DAGs weaving between AND layers, harvesting zero-cost 256-bit global context wires, resynthesizing via arrival-AD RNBP, and absorbing parities via `XNOR` with `#NOT = 0`).
2. **`G55` / `G55-v2` (`solvers/tensor_flip_v3/`):** Hierarchical `(3 + 3 + 2)` `32 x 7 x 7` binary tensor-rank factorization for arbitrary 8-bit S-boxes:
   - Splits 8 inputs into `a` (3 bits, 4 ANDs), `b` (3 bits, 4 ANDs), `c` (2 bits, 1 AND), expanding `S_i(a,b,c)` into 32 6-bit functions whose bilinear cross-terms form an exact `32 x 7 x 7` tensor over `F_2` (`#AND = 9 + R(32x7x7) + 24 = 33 + R`, `AD <= 4`).
   - Because `d1 = d2 = 7` has only 127 nonzero vectors, `tensor_flip_v3` maintains an `O(1)` `u128` bitset for 2-step triangle lookahead (`a[i]^a[j] == a[k]` / `b[i]^b[j] == b[k]`), followed by a second `--sparse` annealing phase at fixed minimum rank `R` that reduces output-matrix Hamming weight by `~31%` (`-51` XOR gates in `M_mid`).
   - Shattered the `82-AND` `(6+2)` barrier on both **GOST Kuznyechik Pi** (`82 -> 80` ANDs) and **ISO Whirlpool** at `AD = 4` (`82 -> 79` ANDs).
3. **`G49` (`HyperFlux v24`) & `G57` (`solvers/hyperflux_v25/`):** Next-generation linear `GF(2)` Rust AVX2 engine:
   - Exact `O(V)` required-depth `d_req[v]` pre-filtering in `hoist`/`col`, FO3 collisions, new `move_layer_cut_resynth` (middle-cut `M = R * L` exact local BnB + Primal/Dual RNBP), online full-state `M <-> M^T` island flips, 4-role parallel tempering with a Macro-Basin Low-Depth Jumper (`k=7..14`, `saddle=4..9` even at `d=4..7`), and Consensus-Core Weighted + Cross-Parent Bridge Path Relinking.
4. **`G50` (`solvers/g50_slbeam/`):** Generalized two-sided `SL(m, F_2) x SL(n, F_2)` beam search for arbitrary rectangular and square matrices with exact `O(1)` depth-bounded pruning (`r_depth + l_tail <= cap`).
5. **`G54-B` (`solvers/quad_and_flip/`):** Exterior-algebra (`\Lambda^2 F_2^n`) quadratic `#AND` flip-graph (`100M–10.9B flips/s`), verifying Layer-1 quadratic `#AND` minimality across `Kuznyechik`, `Whirlpool`, `AES`, and `CLEFIA`.

## 2. Controlled Equal-CPU A/B Benchmarks (Win32 `GetProcessTimes`)

| Benchmark (`benchmarks/*.json`) | Comparison | Protocol | Score | Key Measurement |
|---|---|---|---|---|
| `ab_g48_vs_g45.json` | Rust AVX2 `boolhyperflux` (`G48`) vs Python `G45-v2` | 6 S-boxes x 15s x 1T (equal CPU) | **`3W - 0L - 3T` (G48 WIN)** | **`49.4x`** geomean iter/CPU-s speedup (`45.4x–64.6x` on 103–140g; **`536x`** wall-rate on 437g Kuznyechik); strict wins on `clefia-s1`, `camellia-s1`, `whirlpool-sbox` |
| `ab_v24_vs_v23b.json` | `HyperFlux v24` vs `HyperFlux v23b` | 8 flagships x 15s x 4T (`--dual`, ~59 CPU-s) | **`1W - 0L - 7T` (v24 WIN)** | Strict win on `whirlpool-maelstrom 403@5 -> 402@5` via `move_layer_cut_resynth`; `+33%..+49%` throughput gain |
| `ab_v25_vs_v24.json` | `HyperFlux v25` vs `HyperFlux v24` | 8 tight flagships x 15s x 4T (`--dual`, ~58 CPU-s) | **`0W - 0L - 8T` (parity)** | Zero CPU regression; `v25` yielded +25 strict linear records in the 61-map sweep and flagship waves |

## 3. Proven Results vs Open Conjectures

- **Proven & Certified:** All **216** new circuits (`25` linear + `191` S-box) pass 5-layer zero-trust certification (`verify_v4.py`, `verify_circuit_independent.py --tamper-test`, `circuits/check.py`, `circuits/crosscheck.py`, and **25/25** Lean 4 `XorCert`). Super-bank CP-SAT (`G18`) proved `OPTIMAL` over 878–2,009-mask multi-basin banks for `whirlpool-maelstrom 401@5`, `grostl 439@5`, `bkl16 485@4`, and `aes-invmixcolumns 118@5`. `tensor_flip_v3` independently reproduced the exact minimal bilinear rank `R = 9` for `GF(2^4)` multiplication (`conjecture_tensors_v4.json`).
- **Open Conjectures (Unbroken in `v4.0.0`):** `AES S-Box A <= 27` (`GF(2^8)` unstructured flip-graph reached `R = 35` vs composite-tower `24`), `Whirlpool A <= 24`, `AES/CLEFIA 32/7/<=102`, `AES MixColumns 88@4 / 96@3 / 87@*`, `AES InvMixColumns <= 97@7`, and `Kuznyechik Pi A <= 75 / G <= 390` remain open.
