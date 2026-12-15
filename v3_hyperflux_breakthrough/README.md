# Release `v3.0.0` — HyperFlux Rust AVX2, Exact 256-Bit ODC S-Box Synthesis, & Lean 4 Certified Linear/S-Box World Records

**Author:** Eugene Volokitin (`volokitineugene@gmail.com`), Saint Petersburg State University of Aerospace Instrumentation (SUAI)  
**Date:** December 15, 2026  
**License:** MIT (matching `v1.0.0` / `v2.0.0`)  
**Attribution:** Built in open scientific collaboration with **Joe Bachir** ([`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research) @ `b1583caa`, `XORFlux v9`, `BoolFlux`, Lean 4 `XorCert`, `circuits/check.py` / `crosscheck.py`) and benchmarked against [`usnistgov/Circuits`](https://github.com/usnistgov/Circuits) @ `12030e3`.

---

## Executive Summary (`346` Strictly Non-Dominated Records — `100%` Verified)

This release unifies two complementary autonomous research campaigns (**V3 Ping-Pong + Orthogonal Transposition-Dual** and **HyperFlux `v23b` + Exact 256-Bit ODC Breakthrough Lab**) into a single strictly non-dominated Pareto archive (all `36` overlapping points dominated across campaigns were pruned):

- **`141` Linear `GF(2)` XOR World Records across `40` Standardized Ciphers (`0` dead gates):**
  - **`141 / 141` (100%) formally certified in Lean 4 (`XorCert`, `decide +kernel`)** — zero `sorry`, zero `native_decide`, axioms strictly subset of `{propext, Classical.choice, Quot.sound}` (including all 5 `128×128` ARIA circuits and all 4 `128→8` GOST Kuznyechik circuits).
  - **`41` strict global `g-XOR` world-record beats across `22` ciphers** (beating both Joe `HEAD b1583caa` and NIST `12030e3`).
  - *Transparency note:* The 4 `aes-invmixcolumns` circuits (`88@16, 91@11, 92@10, 99@7`) strictly beat Joe `HEAD b1583caa` (`88@17, 92@11, 93@10, 101@7`), while matching NIST `12030e3` at `d=10,11,16` (NIST still holds `98@7`). All other `137 / 141` circuits across 39 ciphers strictly dominate both Joe `HEAD b1583caa` and NIST `12030e3`.
- **`205` Nonlinear 8-Bit S-Box World Records across `13` Standardized S-Boxes (`{AND, XOR, XNOR}`, `#NOT = 0`, `256/256` verified):**
  - **`CLEFIA S1`:** **`32/7/103/27`** (shattering previous `105` SOTA by `-2` gates!), `35/3/138/29`, `32/4/112/23`, `31/5/111/23`, `29/4/128/29`.
  - **`AES S-Box`:** **`28/5/124/27`** (shattering all-time `28-AND` `125` gate minimum!), `33/4/105/25`, `31/5/110/31`, `32/5/104/28`.
  - **`SM4 S-Box`:** **`32/7/106/28`** (`-2` vs `108`), **`28/5/127/28`** (`-3` vs `130`), `28/5/130/22`, `35/3/140/31`.
  - **`Camellia S1–S4`:** **`32/5/108/26`** (`-2` ×4 via exact 0-gate bit-rotation), `28/5/128/35`, `35/3/140/26`.
  - **`Whirlpool S-Box`:** **`25/9/105/30`** (`-10` gates!), `26/8/111/37` (`-5`), `29/7/118/29` (`-8`), `82/4/422/15`, `94/3/434/18`.
  - **`GOST Kuznyechik Pi` & `SKINNY-8`:** `kuznyechik-pi` `82/4/437/16`, `95/3/448/15`, `123/4/561/12` (depth-12 record); `skinny8` `8/4/28/10`, `8/4/29/9`.

---

## One-Command Zero-Dependency Verification

```bash
python v3_hyperflux_breakthrough/verify_v3.py
```

Additionally, `linear_records/` and `sbox_records/` are directly compatible with Joe Bachir's official verifiers:
```bash
python3 circuits/check.py v3_hyperflux_breakthrough/linear_records
python3 circuits/crosscheck.py v3_hyperflux_breakthrough/linear_records
python3 circuits/check.py v3_hyperflux_breakthrough/sbox_records
```

---

## Headline Linear `GF(2)` Breakthroughs (vs Joe `HEAD b1583caa` & NIST `12030e3`)

| Cipher (`m×n`) | New `v3.0.0` Low-Depth & Global Records (`G@D`) | Previous Best (Joe `b1583caa` / NIST) | Key Gains |
|---|---|---|---|
| **Khazad** (`64×64`) | **`460@5`**, `433@6`, `412@7`, `362@8`, `346@9`, `338@12`, `334@13`, `333@14`, **`332@15`** | `467@5`, `338@15` / `366@18` | `-7` @ d=5; `-72` @ d=8; **`-6` global (`-34` vs NIST)** |
| **FOX MU8** (`64×64`) | **`572@5`**, **`528@6`**, **`494@7`**, **`489@8`** | `612@5`, `496@8` / `540@14` | **`-40` @ d=5**; `-14` @ d=6; **`-7` global (`-51` vs NIST)** |
| **Grøstl** (`64×64`) | **`439@5`**, **`403@6`**, **`368@7`**, `356@8`, `354@9`, `340@12`, **`339@13`** | `460@5`, `347@10` / `410@12` | **`-21` @ d=5**; **`-92` @ d=7**; **`-8` global (`-71` vs NIST)** |
| **Whirlpool** (`64×64`) | **`403@5`**, `388@6`, **`380@7`**, **`376@8`** | `418@5`, `383@9` / `425@11` | **`-15` @ d=5**; **`-7` global at `-1` depth (`-49` vs NIST)** |
| **BKL16** (`64×64`) | **`485@4`**, **`458@5`**, `457@6`, `435@7`, **`433@8`** | `508@4`, `439@9` / `465@10` | **`-23` @ d=4**; `-36` @ d=5; **`-6` global (`-32` vs NIST)** |
| **JPST17-Inv** (`64×64`) | **`525@5`**, `518@6`, `499@7`, `488@8`, **`484@10`** | `573@5`, `492@12` / `528@11` | **`-48` @ d=5**; **`-8` global (`-44` vs NIST)** |
| **KLSW17-M-Inv** (`64×64`) | **`394@5`**, `364@6`, `354@7`, `332@8`, `327@10`, `325@11`, `310@12`, **`308@13`** | `402@5`, `324@21` / `368@12` | `-8` @ d=5; **`-16` global at `-8` depth (`-60` vs NIST)** |
| **KLSW17-M** (`64×64`) | `356@5`, `338@6`, `333@7`, `325@8`, `317@9`, `316@10`, `313@12`, **`311@13`** | `347@6`, `321@10` / `364@11` | **`-10` global (`-53` vs NIST)** |
| **LS16** (`64×64`) | **`429@4`**, `407@5`, `403@6`, **`396@7`** | `444@4`, `403@8` / `427@9` | **`-15` @ d=4**; **`-7` global at `-1` depth (`-31` vs NIST)** |
| **SS17** (`64×64`) | **`415@4`**, **`399@5`**, `392@6`, **`382@7`** | `437@4`, `389@10` / `418@9` | **`-22` @ d=4**; **`-7` global at `-3` depth (`-36` vs NIST)** |
| **SKOP15-Inv** (`64×64`) | **`366@5`**, `358@6`, `348@7`, `320@9`, **`314@12`** | `378@5`, `318@14` / `348@13` | `-12` @ d=5; `-58` @ d=9; **`-4` global (`-34` vs NIST)** |
| **ARIA** (`128×128`) | `382@6`, `378@8`, `373@9`, `369@10`, **`368@11`** | `384@4`, `382@10` / `387@7` | **`-14` global (`-19` vs NIST)** |
| **Kuznyechik `l`-step** (`128→8`) | **`168@7`**, **`167@8`**, **`166@9`**, **`165@20`** | `178@7` / `415` direct | **`-10` @ exact `D_min=7`**, **`-13` global** (255-universe exact dual!) |
| **Combined AES `[MC;InvMC]`** (`32→64`) | **`149@5`** (first exact `D_min=5`!), `136@7`, **`129@14`** | `139@7`, `129@15` | First `D_min=5`; `-3` @ d=7; `-1` depth @ `129` |
| **CLEFIA M1** (`32×32`) | `112@4`, **`98@13`** | `99@14` / `103@10` | **New global minimum `98@13`** via `G34v2 SL×SL` beam |

---

## Headline Nonlinear 8-Bit S-Box Summary (`#NOT = 0`, `256/256`)

| S-Box | Unified Records | Min Gates (`A/AD/G/GD`) | Min `#AND` (`A/AD/G/GD`) | Best `AD=3` (`A/AD/G/GD`) |
|---|---:|---|---|---|
| `aes-invsbox` | `10` | `31/5/113/34` | `28/5/126/27` | `35/3/140/28` |
| `aes-sbox` | `4` | `33/4/105/25` | `28/5/124/27` | — |
| `aria-s2` | `25` | `32/5/106/27` | `28/5/129/23` | `35/3/142/24` |
| `aria-s2inv` | `10` | `32/5/109/21` | `31/5/116/25` | `35/3/151/19` |
| `camellia-s1` | `19` | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `camellia-s2` | `19` | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `camellia-s3` | `19` | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `camellia-s4` | `19` | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `clefia-s1` | `24` | `32/7/103/27` | `29/4/128/29` | `35/3/138/29` |
| `kuznyechik-pi` | `5` | `82/4/437/16` | `82/4/437/16` | `95/3/448/15` |
| `skinny8` | `2` | `8/4/28/10` | `8/4/28/10` | — |
| `sm4-sbox` | `27` | `32/7/106/28` | `28/5/127/28` | `35/3/140/31` |
| `whirlpool-sbox` | `22` | `25/9/105/30` | `25/9/105/30` | `94/3/434/18` |

---

## Algorithmic Breakthroughs & Controlled Equal-CPU Evidence

Full source code is included in [`../solvers/hyperflux_v3/`](../solvers/hyperflux_v3/README.md):

1. **Pure-Rust AVX2 `HyperFlux v23b` (`G10–G43`):** **`5.7×–16.7×` faster** (`proposals/s/core`) than `XORFlux v9` C++17 and **`6W–0L`** at equal CPU-seconds (`benchmarks/equal_cpu_ab/ab_v9_tree_25s.json`). Powered by `G35` Global $O(G)$ Associative Pivot-Hoisting (`move_global_hoist`) and `G43` Global Exact `R(u₁) ∩ R(u₂)` FO1/FO2 Collision Engine (`1W–0L–5T` vs `v21b` at equal Win32 CPU-s).
2. **Two-Sided `SL(n, F₂) × SL(n, F₂)` Middle-Meet Beam (`G34v2` / `G37`):** `8W–0L` vs one-sided Xiang (`-20..-42` gates), `5×–10×` faster than RNBP on `64×64`/`128×128`, discovered `CLEFIA M1 98@13` cold.
3. **Exact Rectangular Tellegen Transposition (`G1`):** $G(M^T) = G(M) + m - n$ collapses `128→8` GOST Kuznyechik into the complete 255-vector universe $\mathbb{F}_2^8 \setminus \{0\}$, yielding exact Pareto `168@7, 167@8, 166@9, 165@20`.
4. **3-Arm Controlled Equal-CPU Ablation (`benchmarks/ablation_v3/`):** Pinpointed via `bench9/analyze.py` why `depth.repair` had `0.00%` acceptance across `2,459,000` proposals (`0/29` target-depth wins), while Ping-Pong macro-kicks + Transposition-Dual swept `4/4` maps (`-18` gates vs `-7` strict / `-13` repair).
5. **Exact 256-Bit Observability Don't-Care (`care[z]`) S-Box Synthesis (`G38-v2` + `G39-B/C` + `G45-v2`):** Exact Zero-AD-Constraint Theorem (`4.5×` CP-SAT speedup) + 256-bit `care[z]` AND-killer, 0-gate ODC wire fusion, and nonlinear `R(u₁) ∩ R(u₂)` collision engine — shattering `CLEFIA S1 → 103`, `AES 28-AND → 124`, `SM4 → 106 & 127`, `Whirlpool S-Box → 105 (-10)`.
6. **Directory Layout:**
   - `linear_records/`, `linear_records_slp/`, `lean_certs/` — `141` linear circuits + `141` Lean 4 `XorCert` proofs
   - `sbox_records/`, `sbox_records_slp/` — `205` zero-`NOT` S-box circuits
   - `benchmarks/ablation_v3/`, `benchmarks/equal_cpu_ab/` — full reproducible A/B telemetry & SVG plots
   - `reports/` — `BREAKTHROUGH_REPORT.md`, `OVERNIGHT_DELTA_REPORT.md`, `V3_REPORT.md`, `UNIFIED_V3_MANIFEST.json`
   - `verify_v3.py`, `SHA256SUMS.txt`
