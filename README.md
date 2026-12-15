# World-Record Cryptographic Boolean & XOR Circuits (December 2026)

**Author:** Eugene Volokitin (`volokitineugene@gmail.com`), Saint Petersburg State University of Aerospace Instrumentation (SUAI)

## Update `v3.0.0` (2026-12-15) — HyperFlux AVX2, Exact 256-Bit ODC S-Box Synthesis, & 346 Unified World Records (141/141 Lean 4 `XorCert` Certified!)

Added [`v3_hyperflux_breakthrough/`](v3_hyperflux_breakthrough/README.md) and [`solvers/hyperflux_v3/`](solvers/hyperflux_v3/README.md), unifying our **V3 Ping-Pong + Orthogonal Transposition-Dual** campaign and **HyperFlux `v23b` + Exact 256-Bit ODC Breakthrough Lab** into **346 strictly non-dominated world records** (explicitly attributing **Joe Bachir**'s [`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research) @ `b1583caa`, `XORFlux v9`, `BoolFlux`, and Lean 4 `XorCert`, leaving all `v1.0.0` and `v2.0.0` files untouched):

- **`141` Strictly Non-Dominated Linear `GF(2)` Records Across `40` Standardized Ciphers (`141/141` Lean 4 `XorCert` kernel-certified, `decide +kernel`, `0` `sorry`, `0` dead gates):**
  - **`41` strict global `g-XOR` world-record beats across `22` ciphers:** `Khazad 332@15` (`-6` global, `-34` vs NIST), `FOX MU8 489@8` (`-7` global, `-51` vs NIST), `Grøstl 339@13` (`-8` global, `-71` vs NIST), `Whirlpool 376@8` (`-7` global @ `-1d`, `-49` vs NIST), `ARIA (128×128) 368@11` (`-14` global, `-19` vs NIST), `KLSW17-M-Inv 308@13` (`-16` global @ `-8d`, `-60` vs NIST), `KLSW17-M 311@13` (`-10` global), `JPST17-Inv 484@10` (`-8` global), `BKL16 433@8` (`-6` global), `LS16 396@7` (`-7` global), `SS17 382@7` (`-7` global), `SKOP15-Inv 314@12` (`-4` global), `CLEFIA M1 98@13` (`-1` global), and **GOST Kuznyechik `l`-step `168@7, 167@8, 166@9, 165@20`** (exact 255-universe Rectangular Tellegen dual Pareto!).
  - **Massive low-depth `64×64` breakthroughs vs Joe `HEAD b1583caa`:** `JPST17-Inv 525@5` (`-48`), `FOX MU8 572@5` (`-40`), `BKL16 485@4` (`-23`), `SS17 415@4` (`-22`), `Grøstl 439@5` (`-21`) & `368@7` (`-92`!), `LS16 429@4` (`-15`), `Whirlpool 403@5` (`-15`), `Khazad 460@5` (`-7`) & `362@8` (`-72`!), plus first-ever exact `D_min=5` **Combined AES `[MC; InvMC]` `149@5`**.
- **`205` Strictly Non-Dominated Zero-`NOT` 8-Bit S-Box Records Across `13` Standards (`{AND, XOR, XNOR}`, `#NOT = 0`, `256/256` verified):**
  - **`CLEFIA S1`:** **`32/7/103/27`** (breaking previous `105` SOTA by `-2` gates!), `35/3/138/29`, `32/4/112/23`, `29/4/128/29`.
  - **`AES S-Box`:** **`28/5/124/27`** (breaking all-time `28-AND` `125` gate minimum!), `33/4/105/25`, `31/5/110/31`, `32/5/104/28`.
  - **`SM4 S-Box`:** **`32/7/106/28`** (`-2`), **`28/5/127/28`** (`-3` vs `130`), `28/5/130/22`, `35/3/140/31`.
  - **`Camellia S1–S4`:** **`32/5/108/26`** (`-2` ×4 via exact bit-rotation), `28/5/128/35`, `35/3/140/26`.
  - **`Whirlpool S-Box`:** **`25/9/105/30`** (`-10` gates!), `26/8/111/37` (`-5`), `29/7/118/29` (`-8`), `82/4/422/15`, `94/3/434/18`.
  - **`GOST Kuznyechik Pi` & `SKINNY-8`:** `kuznyechik-pi` `82/4/437/16`, `95/3/448/15`, `123/4/561/12` (depth-12); `skinny8` `8/4/28/10`, `8/4/29/9`.
- **New Open-Source Engines ([`solvers/hyperflux_v3/`](solvers/hyperflux_v3/README.md)) & Controlled Equal-CPU A/B Suite:**
  - Pure-Rust AVX2 **`HyperFlux v23b`** (`5.7×–16.7×` faster than `XORFlux v9` C++17, `6W–0L` at equal CPU-s) with `G35` Global Associative Pivot-Hoisting and `G43` Exact `R(u₁) ∩ R(u₂)` Collision Engine; **`G34v2` Two-Sided `SL(n, F₂) × SL(n, F₂)` Beam** (`8W–0L` vs Xiang); **`G32-v3` `Aut(M)` Orbit-Quotient Solver**; **`G38-v2` Zero-AD-Constraint CP-SAT** (`4.5×` speedup); and **`G39/G45-v2` Exact 256-Bit ODC Wire-Fusion Engine**, plus V3's **3-arm equal-CPU strict/repair/Ping-Pong ablation** (with SVG plots).
- **One-command `v3.0.0` verifier (Python 3 stdlib only):** `python v3_hyperflux_breakthrough/verify_v3.py` (verifies `917/917` SHA-256 digests + `141/141` linear circuits + `205/205` S-box circuits + `141/141` Lean 4 certs).

---

## Update `v2.0.0` (2026-12-13) — XORFlux Collaboration & Extended Pareto Frontiers

Added [`v2_xorflux_collab/`](v2_xorflux_collab/README.md) with explicit attribution to **Joe Bachir** ([`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research)) for the `XORFlux` v8 linear search engine, `circuits/check.py`, `BoolFlux` verifier, `hardware/research/features.py` delay model, and the `bfe51b5` 28-AND AES S-box cores (leaving all `v1.0.0` files untouched):

- **9 Low-Depth `64x64` Linear Records (`d = 4..5`, `XORFlux` v8 over our seeds):** `Khazad 468@5`, `FOX MU8 614@5`, `KLSW17-M Inv 408@5`, `JPST17 Inv 577@5`, `Whirlpool 421@5`, `Grostl 467@5`, `BKL16 515@4`, `LS16 448@4`, `SS17 443@4` (all 182 target-depth frontier improvements came from strict workers).
- **17 Mid/High-Depth Classical `g-XOR` Pareto Circuits (`d = 4..18`):** Kraft/Huffman Tree-Rebalancing + Value-Set + CaDiCaL195 SAT seeds plus a 5-minute `XORFlux` v8 strict pass (-120 additional gates across all 8 `d = 6..11` targets), including `Khazad 376@9, 353@10, 345@11, 340@14`, `FOX MU8 558@6, 518@7, 506@8, 501@9, 500@10`, `Grostl 377@8, 355@10, 349@14`, `Whirlpool 401@6, 391@8, 390@9`, `FOX MU4 134@4`, and `Whirlwind M1 170@18`.
- **35 Verified ISO/IEC S-Box Improvements Across Both Passes (32 Mutually Non-Dominated After Merging, `#NOT = 0`):** 2,040-automorphism transfer of Joe's `bfe51b5` 28-AND cores + flagship deep polish (`SM4 32/7/108/26`, `CLEFIA S1 28/5/129/20`, `Camellia S1-S4 28/5/128/25`, `ARIA S2 28/5/131/21`, `ARIA S2^-1 28/4/131/23 & 134/20`), plus **17 `BoolFlux`-verified SM4 Pareto seeds**.
- **Controlled AES MixColumns `90@4` Hardware Pair:** `0.221382 ns` vs `0.182049 ns` Nangate45 (`+21.6%`, `+25.9%` SKY130HD) in `.circ.txt`, `.slp`, and Verilog-2001 (`.v`).
- **Full Solver Source Code ([`solvers/`](solvers/README.md)):** zero-dependency Rust crates (`rust_solver`, `mc90_hunter`, `kraft_huffman_sat_engine/rust_engine`) plus Python tower-field transfer and CaDiCaL SAT-LNS scripts (`sbox_transfer_and_sat`, `kraft_huffman_sat_engine/scripts`).
- **One-command `v2.0.0` verifier:** `python v2_xorflux_collab/verify_v2.py` (checks all SHA-256 digests + 28/28 linear circuits + 85/85 S-box circuits).

---

This repository packages **91 independently triple-verified headline circuits** plus a complete **163-circuit strict Pareto archive** for five internationally standardized ISO/IEC S-boxes:

1. **14 Head-to-Head Official `usnistgov/Circuits` & `Joe-b-20` Low-Depth Linear Records (−3,328 XOR Gates Total):** up to **−564 XOR gates (−53.5%)** on `Khazad`, **−438** on `FOX MU8`, **−427** on `klsw17-m-8x8-gf256-inv`, **−422** on `jpst17-8x8-gf256-inv`, **−321** on `skop15-8x8-gf256-inv`, **−309** on `Whirlpool`, plus **8 brand-new `D_min` records** matching exact theoretical minimum depth (`ls16-8x8`, `ss17-8x8`, `klsw17-8x8`, `Whirlwind M0/M1`, etc.) and **GOST R 34.12-2015 `Kuznyechik l-step`** (`196@7`, exact `D_min = 7`).
2. **Five ISO/IEC 18033-3 & ISO/IEC 29192-2 S-Box World-Record Families (163 strict Pareto circuits, `#NOT = 0`, 256/256 verified):** **`CLEFIA S1`** (`32/5/105/24`!), **`ARIA S2⁻¹`** (`32/5/107/25`!), **`ARIA S2`** (`32/7/108/24`!), **`SM4`** (`32/7/108/27`!), **`Camellia S1–S4`** (`32/5/110/23` + 0-gate wire rotations), including **first-ever `28-AND`** and **first-ever `AD=3`** realizations for all five international standards.
3. **33 Retained Round-1 Records:** Zero-`NOT` `AES InvS-Box` (`110@19`, `111@17`, `112@16`), unified `AES [MC; InvMC]` (`132@14..149@6`), and 24 `d-XOR` Pareto records across 8 standardized ciphers.

## Manuscript & Full Audit

- **Preprint (Compiled PDF):** [`paper/main.pdf`](paper/main.pdf)
- **Preprint (LaTeX source):** [`paper/main.tex`](paper/main.tex) + [`paper/references.bib`](paper/references.bib)
- **Full Technical Report:** [`REPORT.md`](REPORT.md)
- **Live Dec-11-2026 Novelty Audit:** [`post_discovery_audit.json`](post_discovery_audit.json)

## 1-Command Independent Verification (Python 3 Standard Library Only)

```bash
python verify_all.py
python verify_all.py --tamper   # also verifies 100% rejection of tampered circuits
```

## Complete 91-Circuit Headline Table (Audited Live 2026-12-11)

| Primitive | Model | New Circuit | Live Dec-2026 SOTA | Exact Delta |
| :--- | :--- | :--- | :--- | :--- |
| Khazad (NESSIE, 64x64) | `d-XOR(5)` | `491 XOR @ d=5 (64x64)` | 1055@5 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -564 XOR gates (-53.5%) at depth 5 |
| FOX MU8 (64x64) | `d-XOR(5)` | `640 XOR @ d=5 (64x64)` | 1078@5 (Joe-b-20 Nov 2026, 51 min search) / 540@14 (NIST) | -438 XOR gates (-40.6%) at depth 5 |
| KLSW17-M 8x8 GF(256) Inv (64x64) | `d-XOR(5)` | `441 XOR @ d=5 (64x64)` | 868@5 & 490@6 (Joe-b-20 Nov 2026) / 368@12 (NIST) | -427 XOR gates (-49.2%) at d=5; dominates 490@6 (-49g, -1d) |
| JPST17 8x8 GF(256) Inv (64x64) | `d-XOR(5)` | `605 XOR @ d=5 (64x64)` | 1027@5 & 641@6 (Joe-b-20 Nov 2026) / 528@11 (NIST) | -422 XOR gates (-41.1%) at d=5; dominates 641@6 (-36g, -1d) |
| SKOP15 8x8 GF(256) Inv (64x64) | `d-XOR(5)` | `405 XOR @ d=5 (64x64)` | 726@5 & 408@6 (Joe-b-20 Nov 2026) / 348@13 (NIST) | -321 XOR gates (-44.2%) at d=5; dominates 408@6 (-3g, -1d) |
| Whirlpool (ISO/IEC 10118-3, 64x64) | `d-XOR(5)` | `450 XOR @ d=5 (64x64)` | 759@5 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -309 XOR gates (-40.7%) at depth 5 |
| SKOP15 8x8 GF(256) (64x64) | `d-XOR(5)` | `466 XOR @ d=5 (64x64)` | 712@5 (Joe-b-20 Nov 2026) / 445@8 (NIST) | -246 XOR gates (-34.6%) at depth 5 |
| BKL16 8x8 GF(256) (64x64) | `d-XOR(4)` | `518 XOR @ d=4 (64x64)` | 725@4 (Joe-b-20 Nov 2026) / 465@10 (NIST) | -207 XOR gates (-28.6%) at depth 4 |
| SKOP15 8x8 GF(16) (32x32) | `d-XOR(4)` | `224 XOR @ d=4 (32x32)` | 361@4 (Joe-b-20 Nov 2026) / 170@19 (NIST) | -137 XOR gates (-38.0%) at depth 4 |
| SS17 8x8 GF(16) (32x32) | `d-XOR(4)` | `217 XOR @ d=4 (32x32)` | 335@4 (Joe-b-20 Nov 2026) / 178@10 (NIST) | -118 XOR gates (-35.2%) at depth 4 |
| KLSW17-M 8x8 GF(256) Inv (64x64) | `d-XOR(6)` | `423 XOR @ d=6 (64x64)` | 490@6 (Joe-b-20 Nov 2026) / 368@12 (NIST) | -67 XOR gates (-13.7%) at depth 6 |
| JPST17 8x8 GF(256) Inv (64x64) | `d-XOR(6)` | `593 XOR @ d=6 (64x64)` | 641@6 (Joe-b-20 Nov 2026) / 528@11 (NIST) | -48 XOR gates (-7.5%) at depth 6 |
| Khazad (NESSIE, 64x64) | `d-XOR(6)` | `463 XOR @ d=6 (64x64)` | 478@6 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -15 XOR gates (-3.1%) at depth 6 |
| Grostl (SHA-3 Finalist, 64x64) | `d-XOR(5)` | `493 XOR @ d=5 (64x64)` | 502@5 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -9 XOR gates at depth 5 |
| LS16 8x8 GF(256) (64x64) | `d-XOR(4) [NEW D_min=4]` | `460 XOR @ d=4 (64x64)` | No d=4 circuit (published D_min=5: 411@5 Joe / 427@9 NIST) | NEW D_min=4 (theoretical minimum ceil(log2 14)=4) at 460 XOR |
| SS17 8x8 GF(256) (64x64) | `d-XOR(4) [NEW D_min=4]` | `456 XOR @ d=4 (64x64)` | No d=4 circuit (published D_min=5: 418@5 Joe / 418@9 NIST) | NEW D_min=4 (theoretical minimum ceil(log2 16)=4) at 456 XOR |
| KLSW17-M 8x8 GF(256) (64x64) | `d-XOR(5) [NEW D_min=5]` | `394 XOR @ d=5 (64x64)` | No d=5 circuit (published D_min=6: 347@6 Joe / 364@11 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 17)=5) at 394 XOR |
| KLSW17-M 8x8 GF(16) (32x32) | `d-XOR(5) [NEW D_min=5]` | `194 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 178@6 Joe / 175@12 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 17)=5) at 194 XOR |
| KLSW17-M 8x8 GF(16) Inv (32x32) | `d-XOR(5) [NEW D_min=5]` | `219 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 191@6 Joe / 176@12 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 21)=5) at 219 XOR |
| SKOP15 8x8 GF(16) Inv (32x32) | `d-XOR(5) [NEW D_min=5]` | `235 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 192@6 Joe / 180@12 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 19)=5) at 235 XOR |
| Whirlwind M0 (32x32) | `d-XOR(5) [NEW D_min=5]` | `206 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 187@6 Joe / 183@14 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 19)=5) at 206 XOR |
| Whirlwind M1 (32x32) | `d-XOR(5) [NEW D_min=5]` | `232 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 200@6 Joe / 187@16 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 19)=5) at 232 XOR |
| Kuznyechik l-step (GOST R 34.12-2015, 8x128) | `d-XOR(7) [Exact D_min=7]` | `196 XOR @ d=7 (8x128)` | 415 direct XORs (GOST R 34.12-2015 single-step l-function) | -219 XOR gates (-52.8%) at exact theoretical minimum depth D_min=7 |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=105, GD=24 (XOR=58, XNOR=15, NOT=0)` | No published <=113-gate 32-AND #NOT=0 circuit (absent from NIST/Joe-b-20) | 105 total gates at 32 AND, AD=5, GD=24, #NOT=0 (within 2 gates of AES record!) |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=107, GD=23 (XOR=60, XNOR=14, NOT=0)` | No published AD=4 circuit <=115 gates | 107 total gates at AD=4 (33 AND, GD=23, #NOT=0) |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=108, GD=19 (XOR=59, XNOR=16, NOT=0)` | No published AD=4 low-depth circuit | 108 total gates at AD=4, GD=19 (#NOT=0) |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0)` | `A=34, AD=4, G=120, GD=14 (XOR=67, XNOR=19, NOT=0)` | No published GD=14 circuit | Ultra-low depth GD=14 at 120 gates (A=34, AD=4, #NOT=0) |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=128, GD=26 (XOR=72, XNOR=28, NOT=0)` | None published (first-ever 28-AND CLEFIA S1 realization) | FIRST-EVER 28-AND realization: 128 gates, AD=5, GD=26, #NOT=0 |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=131, GD=23 (XOR=70, XNOR=33, NOT=0)` | None published (first-ever 28-AND AD=4 CLEFIA S1) | FIRST-EVER 28-AND AD=4: 131 gates, GD=23, #NOT=0 |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=142, GD=27 (XOR=67, XNOR=40, NOT=0)` | None published (first-ever AD=3 CLEFIA S1) | FIRST-EVER AD=3 (min mult depth 3): 142 gates, A=35, GD=27, #NOT=0 |
| CLEFIA S1 (ISO/IEC 29192-2, RFC 6114) | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3 GD=16]` | `A=35, AD=3, G=154, GD=16 (XOR=78, XNOR=41, NOT=0)` | None published (first-ever AD=3 low-GD CLEFIA S1) | FIRST-EVER AD=3 at GD=16: 154 gates, A=35, #NOT=0 |
| ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=107, GD=25 (XOR=65, XNOR=10, NOT=0)` | No published <=113-gate 32-AND #NOT=0 circuit (absent from NIST/Joe-b-20) | 107 total gates at 32 AND, AD=5, GD=25, #NOT=0 |
| ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=109, GD=21 (XOR=68, XNOR=8, NOT=0)` | No published AD=4 circuit | 109 total gates at AD=4, GD=21 (A=33, #NOT=0) |
| ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=113, GD=16 (XOR=70, XNOR=10, NOT=0)` | No published GD=16 AD=4 circuit | 113 total gates at AD=4, GD=16 (A=33, #NOT=0) |
| ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=131, GD=25 (XOR=79, XNOR=24, NOT=0)` | None published (first-ever 28-AND ARIA SB4) | FIRST-EVER 28-AND realization: 131 gates, AD=5, GD=25, #NOT=0 |
| ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=132, GD=23 (XOR=79, XNOR=25, NOT=0)` | None published (first-ever 28-AND AD=4 ARIA SB4) | FIRST-EVER 28-AND AD=4: 132 gates, GD=23, #NOT=0 |
| ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=142, GD=25 (XOR=82, XNOR=25, NOT=0)` | None published (first-ever AD=3 ARIA SB4) | FIRST-EVER AD=3: 142 gates, A=35, GD=25, #NOT=0 |
| ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=7, G=108, GD=24 (XOR=61, XNOR=15, NOT=0)` | No published <=113-gate 32-AND #NOT=0 circuit (absent from NIST/Joe-b-20) | 108 total gates at 32 AND, GD=24, #NOT=0 |
| ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=109, GD=25 (XOR=65, XNOR=12, NOT=0)` | No published <=113-gate AD=5 circuit | 109 total gates at 32 AND, AD=5, GD=25, #NOT=0 |
| ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=4, G=116, GD=19 (XOR=68, XNOR=16, NOT=0)` | No published 32-AND AD=4 circuit | 116 total gates at 32 AND, AD=4, GD=19, #NOT=0 |
| ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=129, GD=27 (XOR=72, XNOR=29, NOT=0)` | None published (first-ever 28-AND ARIA SB2) | FIRST-EVER 28-AND realization: 129 gates, AD=5, GD=27, #NOT=0 |
| ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=134, GD=24 (XOR=71, XNOR=35, NOT=0)` | None published (first-ever 28-AND AD=4 ARIA SB2) | FIRST-EVER 28-AND AD=4: 134 gates, GD=24, #NOT=0 |
| ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794) | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=140, GD=31 (XOR=70, XNOR=35, NOT=0)` | None published (first-ever AD=3 ARIA SB2) | FIRST-EVER AD=3: 140 gates, A=35, GD=31, #NOT=0 |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=7, G=108, GD=27 (XOR=53, XNOR=23, NOT=0)` | 115 gates at 32 AND / 108 gates at >=34 AND (Wei et al. ePrint 2019/738) | -7 gates vs 32-AND SM4 SOTA (108 gates at ONLY 32 AND & #NOT=0!) |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=112, GD=22 (XOR=64, XNOR=16, NOT=0)` | 115 gates at 32 AND (published SM4 tower-field) | -3 gates at 32 AND, AD=5, GD=22, #NOT=0 |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=4, G=116, GD=21 (XOR=61, XNOR=23, NOT=0)` | No published 32-AND AD=4 SM4 circuit | 116 gates at 32 AND, AD=4, GD=21, #NOT=0 |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=115, GD=17 (XOR=68, XNOR=14, NOT=0)` | No published GD=17 AD=4 SM4 circuit | 115 gates at AD=4, GD=17 (A=33, #NOT=0) |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=130, GD=26 (XOR=74, XNOR=28, NOT=0)` | None published (first-ever 28-AND SM4 S-Box) | FIRST-EVER 28-AND SM4: 130 gates, AD=5, GD=26, #NOT=0 |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=134, GD=20 (XOR=73, XNOR=33, NOT=0)` | None published (first-ever 28-AND AD=4 SM4 S-Box) | FIRST-EVER 28-AND AD=4 SM4: 134 gates, GD=20, #NOT=0 |
| SM4 S-Box (ISO/IEC 18033-3, RFC 8998) | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=143, GD=27 (XOR=69, XNOR=39, NOT=0)` | None published (first-ever AD=3 SM4 S-Box) | FIRST-EVER AD=3 SM4: 143 gates, A=35, GD=27, #NOT=0 |
| Camellia S1 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates (Wei et al. 2019/738 & tower-field literature) | 110 total gates at 32 AND, AD=5, GD=23, #NOT=0 (yields S2-S4 at 0 extra gates) |
| Camellia S1 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=110, GD=22 (XOR=61, XNOR=16, NOT=0)` | No published AD=4 <=110-gate Camellia circuit | 110 total gates at AD=4, GD=22 (A=33, #NOT=0) |
| Camellia S1 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=129, GD=27 (XOR=73, XNOR=28, NOT=0)` | None published (first-ever 28-AND Camellia S1-S4) | FIRST-EVER 28-AND Camellia S1-S4: 129 gates, AD=5, GD=27, #NOT=0 |
| Camellia S1 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=143, GD=25 (XOR=68, XNOR=40, NOT=0)` | None published (first-ever AD=3 Camellia S1-S4) | FIRST-EVER AD=3 Camellia S1-S4: 143 gates, A=35, GD=25, #NOT=0 |
| Camellia S2 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates | 110 gates at 32 AND, AD=5, GD=23, #NOT=0 (0-overhead wire rotation of S1) |
| Camellia S3 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates | 110 gates at 32 AND, AD=5, GD=23, #NOT=0 (0-overhead wire rotation of S1) |
| Camellia S4 (ISO/IEC 18033-3, RFC 3713) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates | 110 gates at 32 AND, AD=5, GD=23, #NOT=0 (0-overhead wire rotation of S1) |
| AES InvS-Box (FIPS-197) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=19 (XOR=49, XNOR=29, NOT=0)` | 114@19 (mizopl/we-star PR usnistgov/Circuits#2, Nov 2026; 0-NOT) | -4 gates vs zero-NOT SOTA (114@19 -> 110@19) |
| AES InvS-Box (FIPS-197) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=111, GD=17 (XOR=44, XNOR=35, NOT=0)` | 114@19 (mizopl, 0-NOT) / 120@17 (NIST/Joe 0-NOT A=32 AD=4) | -3 gates & -2 depth vs zero-NOT SOTA 114@19 (-9g vs 120@17) |
| AES InvS-Box (FIPS-197) | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=112, GD=16 (XOR=41, XNOR=39, NOT=0)` | 116@16 (mizopl, 0-NOT) / 122@16 (NIST) / 112@16 (Joe-b-20, 1 NOT) | -4 gates vs zero-NOT SOTA 116@16 (-10g vs NIST; -1 NOT vs Joe-b-20) |
| AES [MixColumns; InvMixColumns] Combined (64x32) | `g-XOR / d-XOR(14)` | `132 XOR @ d=14 (64x32)` | 176 (trivial sum 88+88 of optimal separate MC & InvMC) | -44 XOR gates (-25.0%) via unified shared DAG |
| AES [MixColumns; InvMixColumns] Combined (64x32) | `d-XOR(11)` | `133 XOR @ d=11 (64x32)` | 179@11 (separate 88@5 + 91@11) | -46 XOR gates (-25.7%) at depth 11 |
| AES [MixColumns; InvMixColumns] Combined (64x32) | `d-XOR(10)` | `134 XOR @ d=10 (64x32)` | 180@10 (separate 88@5 + 92@10) | -46 XOR gates (-25.6%) at depth 10 |
| AES [MixColumns; InvMixColumns] Combined (64x32) | `d-XOR(9)` | `139 XOR @ d=9 (64x32)` | 182@9 (separate 88@5 + 94@9) | -43 XOR gates (-23.6%) at depth 9 |
| AES [MixColumns; InvMixColumns] Combined (64x32) | `d-XOR(8)` | `143 XOR @ d=8 (64x32)` | 184@8 (separate 88@5 + 96@8) | -41 XOR gates (-22.3%) at depth 8 |
| AES [MixColumns; InvMixColumns] Combined (64x32) | `d-XOR(6)` | `149 XOR @ d=6 (64x32)` | 191@6 (separate 88@5 + 103@6) | -42 XOR gates (-22.0%) at depth 6 |
| Whirlpool (ISO/IEC 10118-3, 64x64) | `d-XOR(7)` | `392 XOR @ d=7 (64x64)` | 416@6 (d<=7) / 395@8 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -24 XOR gates at d<=7; dominates 395@8 (-3g, -1d) |
| Whirlpool (ISO/IEC 10118-3, 64x64) | `d-XOR(8)` | `391 XOR @ d=8 (64x64)` | 395@8 / 391@9 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -4 XOR gates at depth 8; -1 depth vs 391@9 |
| Whirlpool (ISO/IEC 10118-3, 64x64) | `g-XOR / d-XOR(9)` | `390 XOR @ d=9 (64x64)` | 391@9 / 390@10 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -1 XOR gate at depth 9; -1 depth at global min 390 XOR |
| Grostl (SHA-3 Finalist, 64x64) | `d-XOR(12)` | `354 XOR @ d=12 (64x64)` | 364@11 (d<=12) / 362@13 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -10 XOR gates at d<=12 (-56g vs NIST 410@12); dominates 362@13 |
| Grostl (SHA-3 Finalist, 64x64) | `d-XOR(13)` | `353 XOR @ d=13 (64x64)` | 362@13 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -9 XOR gates at depth 13 |
| Grostl (SHA-3 Finalist, 64x64) | `g-XOR / d-XOR(14)` | `349 XOR @ d=14 (64x64)` | 360@14 / 349@15 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -11 XOR gates at depth 14; -1 depth at global min 349 XOR |
| Khazad (NESSIE, 64x64) | `d-XOR(12)` | `342 XOR @ d=12 (64x64)` | 432@11 (d<=13) / 344@14 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -90 XOR gates at d<=12; dominates 344@14 (-2g, -2d) |
| Khazad (NESSIE, 64x64) | `d-XOR(13)` | `341 XOR @ d=13 (64x64)` | 432@11 (d<=13) / 344@14 (Joe-b-20 Nov 2026) | -91 XOR gates at d<=13; dominates 344@14 (-3g, -1d) |
| Khazad (NESSIE, 64x64) | `g-XOR / d-XOR(14)` | `340 XOR @ d=14 (64x64)` | 344@14 / 340@15 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -4 XOR gates at depth 14; -1 depth at global min 340 XOR |
| FOX MU8 (64x64) | `d-XOR(8)` | `506 XOR @ d=8 (64x64)` | 539@8 / 512@9 (Joe-b-20 Nov 2026) / 540@14 (NIST) | -33 XOR gates at depth 8; strictly dominates 512@9 (-6g, -1d) |
| FOX MU8 (64x64) | `d-XOR(9)` | `501 XOR @ d=9 (64x64)` | 512@9 / 502@10 (Joe-b-20 Nov 2026) | -11 XOR gates at depth 9; dominates 502@10 (-1g, -1d) |
| FOX MU8 (64x64) | `g-XOR / d-XOR(10)` | `500 XOR @ d=10 (64x64)` | 502@10 / 500@11 (Joe-b-20 Nov 2026) / 540@14 (NIST) | -2 XOR gates at depth 10; -1 depth at global min 500 XOR |
| Twofish (AES Finalist, 32x32) | `d-XOR(9)` | `107 XOR @ d=9 (32x32)` | 108@8 / 107@10 (Joe-b-20 Nov 2026) / 111@8 (NIST) | -1 XOR gate at depth 9; -1 depth vs 107@10 |
| CLEFIA M1 (ISO/IEC 29192-2, 32x32) | `d-XOR(8)` | `100 XOR @ d=8 (32x32)` | 101@8 / 100@9 (Joe-b-20 Nov 2026) / 103@10 (NIST) | -1 XOR gate at depth 8; -1 depth vs 100@9 |
| Whirlwind M0 (32x32) | `d-XOR(11)` | `169 XOR @ d=11 (32x32)` | 187@6 (d<=13) / 170@14 (Joe-b-20 Nov 2026) / 183@14 (NIST) | -18 XOR gates at d<=11; dominates 170@14 (-1g, -3d) |
| Whirlwind M0 (32x32) | `d-XOR(12)` | `168 XOR @ d=12 (32x32)` | 187@6 (d<=13) / 170@14 (Joe-b-20 Nov 2026) | -19 XOR gates at d<=12; dominates 170@14 (-2g, -2d) |
| Whirlwind M0 (32x32) | `d-XOR(13)` | `165 XOR @ d=13 (32x32)` | 187@6 (d<=13) / 170@14 / 165@15 (Joe-b-20 Nov 2026) | -22 XOR gates at d<=13; -2 depth vs 165@15 |
| Whirlwind M0 (32x32) | `d-XOR(14)` | `164 XOR @ d=14 (32x32)` | 170@14 / 164@16 (Joe-b-20 Nov 2026) / 183@14 (NIST) | -6 XOR gates at depth 14 (-19g vs NIST); -2 depth vs 164@16 |
| Whirlwind M0 (32x32) | `g-XOR / d-XOR(18)` | `163 XOR @ d=18 (32x32)` | 163@19 (Joe-b-20 Nov 2026) | -1 depth at global min 163 XOR |
| Whirlwind M1 (32x32) | `d-XOR(11)` | `180 XOR @ d=11 (32x32)` | 200@6 (d<=12) / 185@13 (Joe-b-20 Nov 2026) | -20 XOR gates at d<=11; dominates 185@13 (-5g, -2d) |
| Whirlwind M1 (32x32) | `d-XOR(12)` | `176 XOR @ d=12 (32x32)` | 200@6 (d<=12) / 185@13 (Joe-b-20 Nov 2026) | -24 XOR gates at d<=12; dominates 185@13 (-9g, -1d) |
| Whirlwind M1 (32x32) | `d-XOR(13)` | `174 XOR @ d=13 (32x32)` | 185@13 / 175@14 (Joe-b-20 Nov 2026) | -11 XOR gates at depth 13; dominates 175@14 (-1g, -1d) |
| Whirlwind M1 (32x32) | `d-XOR(14)` | `173 XOR @ d=14 (32x32)` | 175@14 (Joe-b-20 Nov 2026) | -2 XOR gates at depth 14 |
| Whirlwind M1 (32x32) | `d-XOR(16)` | `171 XOR @ d=16 (32x32)` | 172@15 / 171@18 (Joe-b-20 Nov 2026) / 187@16 (NIST) | -16 XOR gates vs NIST 187@16; -2 depth vs 171@18 |
| Whirlwind M1 (32x32) | `g-XOR / d-XOR(18)` | `170 XOR @ d=18 (32x32)` | 170@19 (Joe-b-20 Nov 2026) | -1 depth at global min 170 XOR |
