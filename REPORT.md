# World-Record Boolean and XOR Circuits for Standardized Cryptographic Primitives (Round 1 + Round 2)

- **Author:** Eugene Volokitin (`volokitineugene@gmail.com`)
- **Affiliation:** Saint Petersburg State University of Aerospace Instrumentation (SUAI), Saint Petersburg, Russia
- **Audit & Verification Date:** December 11, 2026 (`2026-12-11T16:00:04Z`)
- **Hardware Platform:** Intel Core i7-13700K (24 threads), 31.8 GB RAM, Rust 1.93.1 (`opt-level=3`, fat LTO, native AVX2), Python 3.14.3, MSVC C99 (`cl.exe /TC /W4 /WX /O2`), CaDiCaL 1.9.5 (`python-sat`)

---

## 1. Headline Breakthrough Summary (Audited Live December 11, 2026)

We discover, independently triple-verify, and package **91 headline world-record Boolean and XOR circuits** in `records/FINAL/` (plus a complete **163-circuit** strict Pareto archive for five ISO/IEC standardized S-boxes in `records/r2_iso_super/` and `github_repo/circuits/iso_sboxes_full/`), rigorously audited against live December 11, 2026 baselines (`usnistgov/Circuits`, `Joe-b-20/xor-circuit-research`, `mizopl/we-star`, IACR ePrint 2019–2026, TCHES 2025, `proofminer.org`, `hypersolve.fun`):

### Breakthrough I — Head-to-Head Massacre of Official `usnistgov/Circuits` & `Joe-b-20` Low-Depth Benchmarks (`-3,328` XOR Gates Saved + `8` New `D_min` Depth Records!)
Using our novel **Layer-by-Layer Shared-Pair Balanced-Tree Constructor** followed by 24-thread Rust **Surgical Pincer** and **DAG-Adjacent Value-Set Optimization**, we simultaneously smash **14 official NIST `64×64` and `32×32` low-depth benchmarks** by **−9 to −564 XOR gates each** (total **−3,328 XOR gates saved** head-to-head against live Dec-11-2026 `Joe-b-20/xor-circuit-research` & `usnistgov/Circuits`), including **3 depth-5 circuits that strictly dominate Joe-b-20's depth-6 records at strictly smaller depth (`5 < 6`)**:
- **`Khazad` (`64×64`, `d=5`)**: `1055@5 → 491@5` (**−564 XOR gates / −53.5%!**) and `d=6`: `478@6 → 463@6` (**−15 gates**)
- **`FOX MU8` (`64×64`, `d=5`)**: `1078@5 → 640@5` (**−438 XOR gates / −40.6%!**)
- **`klsw17-m-8x8-gf256-inv` (`64×64`)**: `868@5 → 441@5` (**−427 gates / −49.2%!** — dominates `490@6` by `−49g, −1d`!) and `490@6 → 423@6` (**−67 gates**)
- **`jpst17-8x8-gf256-inv` (`64×64`)**: `1027@5 → 605@5` (**−422 gates / −41.1%!** — dominates `641@6` by `−36g, −1d`!) and `641@6 → 593@6` (**−48 gates**)
- **`skop15-8x8-gf256-inv` (`64×64`, `d=5`)**: `726@5 → 405@5` (**−321 gates / −44.2%!** — dominates `408@6` by `−3g, −1d`!)
- **`Whirlpool / Maelstrom` (`64×64`, `d=5`)**: `759@5 → 450@5` (**−309 gates / −40.7%!**)
- **`skop15-8x8-gf256` (`64×64`, `d=5`)**: `712@5 → 466@5` (**−246 gates / −34.6%!**)
- **`bkl16-8x8-gf256` (`64×64`, `d=4`)**: `725@4 → 518@4` (**−207 gates / −28.6%!**)
- **`skop15-8x8-gf16` (`32×32`, `d=4`)**: `361@4 → 224@4` (**−137 gates / −38.0%!**)
- **`ss17-8x8-gf16` (`32×32`, `d=4`)**: `335@4 → 217@4` (**−118 gates / −35.2%!**)
- **`Grøstl` (SHA-3 Finalist, `64×64`, `d=5`)**: `502@5 → 493@5` (**−9 gates**)
- **8 Brand-New Minimum-Achievable-Depth (`D_min`) Realizations** (matching the exact mathematical lower bound `ceil(log2(max row weight))` where NEITHER `usnistgov/Circuits` NOR `Joe-b-20` had any circuit at that depth!): `ls16-8x8-gf256` (**`460@4`**, `D_min: 5→4`), `ss17-8x8-gf256` (**`456@4`**, `D_min: 5→4`), `klsw17-m-8x8-gf256` (**`394@5`**, `D_min: 6→5`), `klsw17-m-8x8-gf16` (**`194@5`**), `klsw17-m-8x8-gf16-inv` (**`219@5`**), `skop15-8x8-gf16-inv` (**`235@5`**), `Whirlwind M0` (**`206@5`**), `Whirlwind M1` (**`232@5`**).
- **GOST R 34.12-2015 `Kuznyechik` single-step `l`-function (`8×128`)**: **`196@7`** (`−52.8%` vs 415 direct XORs at exact theoretical minimum depth `D_min = 7`).

### Breakthrough II — Complete World-Record Boolean Circuit Families for FIVE Internationally Standardized ISO/IEC 18033-3 & ISO/IEC 29192-2 S-Boxes (`163` Strict Pareto Circuits, `#NOT = 0`, 256/256 Verified!)
By proving exact $\mathrm{GF}(2^8)^{-1}$ affine equivalences against official IETF RFC specifications (`RFC 3713`, `RFC 5794`, `RFC 6114`, `RFC 8998`) and running **2,040-automorphism conjugation across 41 compact tower-field cores** followed by our **256-bit SIMD Polarity-Aware Rust S-Box Optimizer**, we establish unprecedented zero-`NOT` `{AND, XOR, XNOR}` frontiers — including **FIRST-EVER `28-AND` (minimum multiplicative complexity)** and **FIRST-EVER `AD = 3` (minimum multiplicative depth)** realizations for ALL FIVE international standards:
- **`CLEFIA S1` (`ISO/IEC 29192-2`, `RFC 6114`):** **`32/5/105/24`** (105 total gates, `#NOT=0` — within 2 gates of the all-time AES S-box record!), `33/4/107/23`, `33/4/108/19`, `34/4/120/14` (`GD=14`), **first-ever `28-AND`** (`128@26`, `131@23` at `AD=4`), **first-ever `AD=3`** (`142@27`, `154@16`).
- **`ARIA S2⁻¹ / SB4` (`ISO/IEC 18033-3`, `RFC 5794`):** **`32/5/107/25`** (107 gates, `#NOT=0`), `33/4/109/21`, `33/4/113/16`, **first-ever `28-AND`** (`131@25`, `132@23` at `AD=4`), **first-ever `AD=3`** (`142@25`).
- **`ARIA S2 / SB2` (`ISO/IEC 18033-3`, `RFC 5794`):** **`32/7/108/24`** & **`32/5/109/25`** (`#NOT=0`), `32/4/116/19`, **first-ever `28-AND`** (`129@27`, `134@24`), **first-ever `AD=3`** (`140@31`).
- **`SM4 S-Box` (`ISO/IEC 18033-3`, `GB/T 32907`, `RFC 8998`):** **`32/7/108/27`** (**−7 gates vs published `32-AND` SM4 `115`**, matching Wei et al.'s `108` total gates while cutting `AND` count to `32` and using `0 NOT`!), `32/5/112/22`, `32/4/116/21`, `33/4/115/17`, **first-ever `28-AND`** (`130@26`, `134@20` at `AD=4`), **first-ever `AD=3`** (`143@27`).
- **`Camellia S1, S2, S3, S4` (`ISO/IEC 18033-3`, `RFC 3713`):** **`32/5/110/23`** and **`33/4/110/22`** (`#NOT=0`), **first-ever `28-AND`** (`129@27`), **first-ever `AD=3`** (`143@25`) — with exact 1-bit wire rotations verified 256/256 giving **`S2, S3, S4` at 0 extra gates**.

### Breakthrough III — Round-1 AES & Standardized Linear Layer Pareto Records (All 33 Retained & Re-Verified!)
- **Tier-1 `AES InvS-Box` (strict zero-`NOT` `{AND, XOR, XNOR}`, `A=32, AD=5`):** **`110@19`**, **`111@17`**, **`112@16`** (`−4` gates vs `mizopl/we-star` PR `usnistgov/Circuits#2`; `−10` gates vs NIST `122@16`; eliminates the unary `NOT` gate of `Joe-b-20`'s `112@16`).
- **Unified `AES [MixColumns; InvMixColumns]` (`64×32` simultaneous DAG):** **`132@14 .. 149@6`** (`−44` XOR gates / `−25.0%` vs `88+88=176`).
- **24 `d-XOR` Pareto Records across 8 Standardized Ciphers:** `Whirlpool` (`392@7..390@9`), `Grøstl` (`354@12..349@14`), `Khazad` (`342@12..340@14`), `FOX MU8` (`506@8..500@10`), `Twofish` (`107@9`), `CLEFIA M1` (`100@8`), `Whirlwind M0` (`169@11..163@18`), `Whirlwind M1` (`180@11..170@18`).

---

## 2. Complete 91-Circuit Triple-Verified Record Catalog (`records/FINAL/`)

### Part I-A: 14 Head-to-Head Official NIST/Joe-b-20 Low-Depth World Records (`-3,328` XOR Gates Saved!)
| Primitive | Model | New Circuit | Live Dec-2026 SOTA | Exact Delta | `.slp` SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Khazad (NESSIE, 64x64)** | `d-XOR(5)` | `491 XOR @ d=5 (64x64)` | 1055@5 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -564 XOR gates (-53.5%) at depth 5 | `1b61efef6d6d97d2` |
| **FOX MU8 (64x64)** | `d-XOR(5)` | `640 XOR @ d=5 (64x64)` | 1078@5 (Joe-b-20 Nov 2026, 51 min search) / 540@14 (NIST) | -438 XOR gates (-40.6%) at depth 5 | `071f519d329a1076` |
| **KLSW17-M 8x8 GF(256) Inv (64x64)** | `d-XOR(5)` | `441 XOR @ d=5 (64x64)` | 868@5 & 490@6 (Joe-b-20 Nov 2026) / 368@12 (NIST) | -427 XOR gates (-49.2%) at d=5; dominates 490@6 (-49g, -1d) | `3bfd3ceff2a2233f` |
| **JPST17 8x8 GF(256) Inv (64x64)** | `d-XOR(5)` | `605 XOR @ d=5 (64x64)` | 1027@5 & 641@6 (Joe-b-20 Nov 2026) / 528@11 (NIST) | -422 XOR gates (-41.1%) at d=5; dominates 641@6 (-36g, -1d) | `0c0a22efa5558c2b` |
| **SKOP15 8x8 GF(256) Inv (64x64)** | `d-XOR(5)` | `405 XOR @ d=5 (64x64)` | 726@5 & 408@6 (Joe-b-20 Nov 2026) / 348@13 (NIST) | -321 XOR gates (-44.2%) at d=5; dominates 408@6 (-3g, -1d) | `156fecbd00fc9d3a` |
| **Whirlpool (ISO/IEC 10118-3, 64x64)** | `d-XOR(5)` | `450 XOR @ d=5 (64x64)` | 759@5 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -309 XOR gates (-40.7%) at depth 5 | `fbf81c3943fae32d` |
| **SKOP15 8x8 GF(256) (64x64)** | `d-XOR(5)` | `466 XOR @ d=5 (64x64)` | 712@5 (Joe-b-20 Nov 2026) / 445@8 (NIST) | -246 XOR gates (-34.6%) at depth 5 | `09e074f4d1466d41` |
| **BKL16 8x8 GF(256) (64x64)** | `d-XOR(4)` | `518 XOR @ d=4 (64x64)` | 725@4 (Joe-b-20 Nov 2026) / 465@10 (NIST) | -207 XOR gates (-28.6%) at depth 4 | `da16a96fc54c43b2` |
| **SKOP15 8x8 GF(16) (32x32)** | `d-XOR(4)` | `224 XOR @ d=4 (32x32)` | 361@4 (Joe-b-20 Nov 2026) / 170@19 (NIST) | -137 XOR gates (-38.0%) at depth 4 | `458b9f1257340457` |
| **SS17 8x8 GF(16) (32x32)** | `d-XOR(4)` | `217 XOR @ d=4 (32x32)` | 335@4 (Joe-b-20 Nov 2026) / 178@10 (NIST) | -118 XOR gates (-35.2%) at depth 4 | `70eb36193553fd4b` |
| **KLSW17-M 8x8 GF(256) Inv (64x64)** | `d-XOR(6)` | `423 XOR @ d=6 (64x64)` | 490@6 (Joe-b-20 Nov 2026) / 368@12 (NIST) | -67 XOR gates (-13.7%) at depth 6 | `90fd9ec946c2c7ae` |
| **JPST17 8x8 GF(256) Inv (64x64)** | `d-XOR(6)` | `593 XOR @ d=6 (64x64)` | 641@6 (Joe-b-20 Nov 2026) / 528@11 (NIST) | -48 XOR gates (-7.5%) at depth 6 | `d8b0c9502ba60713` |
| **Khazad (NESSIE, 64x64)** | `d-XOR(6)` | `463 XOR @ d=6 (64x64)` | 478@6 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -15 XOR gates (-3.1%) at depth 6 | `2a028228c578daa0` |
| **Grostl (SHA-3 Finalist, 64x64)** | `d-XOR(5)` | `493 XOR @ d=5 (64x64)` | 502@5 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -9 XOR gates at depth 5 | `2f097e2ffab1b479` |

### Part I-B: 8 Brand-New Minimum-Depth (`D_min`) Realizations + GOST `Kuznyechik`
| Primitive | Model | New Circuit | Live Dec-2026 SOTA | Exact Delta | `.slp` SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **LS16 8x8 GF(256) (64x64)** | `d-XOR(4) [NEW D_min=4]` | `460 XOR @ d=4 (64x64)` | No d=4 circuit (published D_min=5: 411@5 Joe / 427@9 NIST) | NEW D_min=4 (theoretical minimum ceil(log2 14)=4) at 460 XOR | `fc9c847a17911583` |
| **SS17 8x8 GF(256) (64x64)** | `d-XOR(4) [NEW D_min=4]` | `456 XOR @ d=4 (64x64)` | No d=4 circuit (published D_min=5: 418@5 Joe / 418@9 NIST) | NEW D_min=4 (theoretical minimum ceil(log2 16)=4) at 456 XOR | `c9c0bfc1807236fc` |
| **KLSW17-M 8x8 GF(256) (64x64)** | `d-XOR(5) [NEW D_min=5]` | `394 XOR @ d=5 (64x64)` | No d=5 circuit (published D_min=6: 347@6 Joe / 364@11 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 17)=5) at 394 XOR | `c58b06d132f55498` |
| **KLSW17-M 8x8 GF(16) (32x32)** | `d-XOR(5) [NEW D_min=5]` | `194 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 178@6 Joe / 175@12 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 17)=5) at 194 XOR | `760d8c50f18c7481` |
| **KLSW17-M 8x8 GF(16) Inv (32x32)** | `d-XOR(5) [NEW D_min=5]` | `219 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 191@6 Joe / 176@12 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 21)=5) at 219 XOR | `6f7cdea21082f943` |
| **SKOP15 8x8 GF(16) Inv (32x32)** | `d-XOR(5) [NEW D_min=5]` | `235 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 192@6 Joe / 180@12 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 19)=5) at 235 XOR | `5ae23e8f53462eaa` |
| **Whirlwind M0 (32x32)** | `d-XOR(5) [NEW D_min=5]` | `206 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 187@6 Joe / 183@14 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 19)=5) at 206 XOR | `fc40656319c54a3d` |
| **Whirlwind M1 (32x32)** | `d-XOR(5) [NEW D_min=5]` | `232 XOR @ d=5 (32x32)` | No d=5 circuit (published D_min=6: 200@6 Joe / 187@16 NIST) | NEW D_min=5 (theoretical minimum ceil(log2 19)=5) at 232 XOR | `dd502fd30ab177f3` |
| **Kuznyechik l-step (GOST R 34.12-2015, 8x128)** | `d-XOR(7) [Exact D_min=7]` | `196 XOR @ d=7 (8x128)` | 415 direct XORs (GOST R 34.12-2015 single-step l-function) | -219 XOR gates (-52.8%) at exact theoretical minimum depth D_min=7 | `9d09c681793629c6` |

### Part II: 34 Triple-Verified Crown-Jewel Circuits for ISO/IEC 18033-3 & ISO/IEC 29192-2 S-Boxes (`#NOT = 0`)
| Primitive | Model | New Circuit | Previous Published SOTA | Exact Delta | `.slp` SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=105, GD=24 (XOR=58, XNOR=15, NOT=0)` | No published <=113-gate 32-AND #NOT=0 circuit (absent from NIST/Joe-b-20) | 105 total gates at 32 AND, AD=5, GD=24, #NOT=0 (within 2 gates of AES record!) | `6310578114640430` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=107, GD=23 (XOR=60, XNOR=14, NOT=0)` | No published AD=4 circuit <=115 gates | 107 total gates at AD=4 (33 AND, GD=23, #NOT=0) | `63ad9833d9548ffb` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=108, GD=19 (XOR=59, XNOR=16, NOT=0)` | No published AD=4 low-depth circuit | 108 total gates at AD=4, GD=19 (#NOT=0) | `5296f4f40b4da199` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=34, AD=4, G=120, GD=14 (XOR=67, XNOR=19, NOT=0)` | No published GD=14 circuit | Ultra-low depth GD=14 at 120 gates (A=34, AD=4, #NOT=0) | `77e72f89c1aca2f0` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=128, GD=26 (XOR=72, XNOR=28, NOT=0)` | None published (first-ever 28-AND CLEFIA S1 realization) | FIRST-EVER 28-AND realization: 128 gates, AD=5, GD=26, #NOT=0 | `5ff0eb2e45df3757` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=131, GD=23 (XOR=70, XNOR=33, NOT=0)` | None published (first-ever 28-AND AD=4 CLEFIA S1) | FIRST-EVER 28-AND AD=4: 131 gates, GD=23, #NOT=0 | `f5d662b9386312e3` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=142, GD=27 (XOR=67, XNOR=40, NOT=0)` | None published (first-ever AD=3 CLEFIA S1) | FIRST-EVER AD=3 (min mult depth 3): 142 gates, A=35, GD=27, #NOT=0 | `4a5e3946e23e905c` |
| **CLEFIA S1 (ISO/IEC 29192-2, RFC 6114)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3 GD=16]` | `A=35, AD=3, G=154, GD=16 (XOR=78, XNOR=41, NOT=0)` | None published (first-ever AD=3 low-GD CLEFIA S1) | FIRST-EVER AD=3 at GD=16: 154 gates, A=35, #NOT=0 | `969a370b159c58e6` |
| **ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=107, GD=25 (XOR=65, XNOR=10, NOT=0)` | No published <=113-gate 32-AND #NOT=0 circuit (absent from NIST/Joe-b-20) | 107 total gates at 32 AND, AD=5, GD=25, #NOT=0 | `d67629b7cfe11f2a` |
| **ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=109, GD=21 (XOR=68, XNOR=8, NOT=0)` | No published AD=4 circuit | 109 total gates at AD=4, GD=21 (A=33, #NOT=0) | `57b4d3751fbeb043` |
| **ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=113, GD=16 (XOR=70, XNOR=10, NOT=0)` | No published GD=16 AD=4 circuit | 113 total gates at AD=4, GD=16 (A=33, #NOT=0) | `15569bdd8e7cf558` |
| **ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=131, GD=25 (XOR=79, XNOR=24, NOT=0)` | None published (first-ever 28-AND ARIA SB4) | FIRST-EVER 28-AND realization: 131 gates, AD=5, GD=25, #NOT=0 | `a1a0a16cb309081d` |
| **ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=132, GD=23 (XOR=79, XNOR=25, NOT=0)` | None published (first-ever 28-AND AD=4 ARIA SB4) | FIRST-EVER 28-AND AD=4: 132 gates, GD=23, #NOT=0 | `c1664000fea703e3` |
| **ARIA S2^-1 / SB4 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=142, GD=25 (XOR=82, XNOR=25, NOT=0)` | None published (first-ever AD=3 ARIA SB4) | FIRST-EVER AD=3: 142 gates, A=35, GD=25, #NOT=0 | `fdb31390bdbd36ec` |
| **ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=7, G=108, GD=24 (XOR=61, XNOR=15, NOT=0)` | No published <=113-gate 32-AND #NOT=0 circuit (absent from NIST/Joe-b-20) | 108 total gates at 32 AND, GD=24, #NOT=0 | `68fe73e4f6bc99e7` |
| **ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=109, GD=25 (XOR=65, XNOR=12, NOT=0)` | No published <=113-gate AD=5 circuit | 109 total gates at 32 AND, AD=5, GD=25, #NOT=0 | `244d12b22e0ece11` |
| **ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=4, G=116, GD=19 (XOR=68, XNOR=16, NOT=0)` | No published 32-AND AD=4 circuit | 116 total gates at 32 AND, AD=4, GD=19, #NOT=0 | `cb21478ef8da5ead` |
| **ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=129, GD=27 (XOR=72, XNOR=29, NOT=0)` | None published (first-ever 28-AND ARIA SB2) | FIRST-EVER 28-AND realization: 129 gates, AD=5, GD=27, #NOT=0 | `763a1f056ca78591` |
| **ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=134, GD=24 (XOR=71, XNOR=35, NOT=0)` | None published (first-ever 28-AND AD=4 ARIA SB2) | FIRST-EVER 28-AND AD=4: 134 gates, GD=24, #NOT=0 | `09e907afa2a74808` |
| **ARIA S2 / SB2 (ISO/IEC 18033-3, RFC 5794)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=140, GD=31 (XOR=70, XNOR=35, NOT=0)` | None published (first-ever AD=3 ARIA SB2) | FIRST-EVER AD=3: 140 gates, A=35, GD=31, #NOT=0 | `12fecd0b28014ccc` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=7, G=108, GD=27 (XOR=53, XNOR=23, NOT=0)` | 115 gates at 32 AND / 108 gates at >=34 AND (Wei et al. ePrint 2019/738) | -7 gates vs 32-AND SM4 SOTA (108 gates at ONLY 32 AND & #NOT=0!) | `57217c851379362f` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=112, GD=22 (XOR=64, XNOR=16, NOT=0)` | 115 gates at 32 AND (published SM4 tower-field) | -3 gates at 32 AND, AD=5, GD=22, #NOT=0 | `02e73a81b55c5c57` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=4, G=116, GD=21 (XOR=61, XNOR=23, NOT=0)` | No published 32-AND AD=4 SM4 circuit | 116 gates at 32 AND, AD=4, GD=21, #NOT=0 | `733eabe070d7e876` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=115, GD=17 (XOR=68, XNOR=14, NOT=0)` | No published GD=17 AD=4 SM4 circuit | 115 gates at AD=4, GD=17 (A=33, #NOT=0) | `8efdbfc7956ccf6b` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=130, GD=26 (XOR=74, XNOR=28, NOT=0)` | None published (first-ever 28-AND SM4 S-Box) | FIRST-EVER 28-AND SM4: 130 gates, AD=5, GD=26, #NOT=0 | `2206163d1d9add5e` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND AD=4]` | `A=28, AD=4, G=134, GD=20 (XOR=73, XNOR=33, NOT=0)` | None published (first-ever 28-AND AD=4 SM4 S-Box) | FIRST-EVER 28-AND AD=4 SM4: 134 gates, GD=20, #NOT=0 | `694834be7accba20` |
| **SM4 S-Box (ISO/IEC 18033-3, RFC 8998)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=143, GD=27 (XOR=69, XNOR=39, NOT=0)` | None published (first-ever AD=3 SM4 S-Box) | FIRST-EVER AD=3 SM4: 143 gates, A=35, GD=27, #NOT=0 | `6ebfbb594173ebbc` |
| **Camellia S1 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates (Wei et al. 2019/738 & tower-field literature) | 110 total gates at 32 AND, AD=5, GD=23, #NOT=0 (yields S2-S4 at 0 extra gates) | `cb6e71cee40ce458` |
| **Camellia S1 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=33, AD=4, G=110, GD=22 (XOR=61, XNOR=16, NOT=0)` | No published AD=4 <=110-gate Camellia circuit | 110 total gates at AD=4, GD=22 (A=33, #NOT=0) | `bdefcf4275dd28fd` |
| **Camellia S1 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST 28-AND]` | `A=28, AD=5, G=129, GD=27 (XOR=73, XNOR=28, NOT=0)` | None published (first-ever 28-AND Camellia S1-S4) | FIRST-EVER 28-AND Camellia S1-S4: 129 gates, AD=5, GD=27, #NOT=0 | `d3a8639dd43f8db7` |
| **Camellia S1 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0) [FIRST AD=3]` | `A=35, AD=3, G=143, GD=25 (XOR=68, XNOR=40, NOT=0)` | None published (first-ever AD=3 Camellia S1-S4) | FIRST-EVER AD=3 Camellia S1-S4: 143 gates, A=35, GD=25, #NOT=0 | `6b7f0621565ca1c3` |
| **Camellia S2 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates | 110 gates at 32 AND, AD=5, GD=23, #NOT=0 (0-overhead wire rotation of S1) | `9d885e0b3f187445` |
| **Camellia S3 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates | 110 gates at 32 AND, AD=5, GD=23, #NOT=0 (0-overhead wire rotation of S1) | `01430b81a626244d` |
| **Camellia S4 (ISO/IEC 18033-3, RFC 3713)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=23 (XOR=59, XNOR=19, NOT=0)` | ~113-120 gates | 110 gates at 32 AND, AD=5, GD=23, #NOT=0 (0-overhead wire rotation of S1) | `d301ff4f9118b9b7` |

### Part III: 33 Retained Round-1 Records (`AES InvS-Box` Zero-`NOT`, Unified `AES [MC; InvMC]`, & 8 Standardized Ciphers)
| Primitive | Model | New Circuit | Live Dec-2026 SOTA | Exact Delta | `.slp` SHA-256 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **AES InvS-Box (FIPS-197)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=110, GD=19 (XOR=49, XNOR=29, NOT=0)` | 114@19 (mizopl/we-star PR usnistgov/Circuits#2, Nov 2026; 0-NOT) | -4 gates vs zero-NOT SOTA (114@19 -> 110@19) | `98a83e738ec70bef` |
| **AES InvS-Box (FIPS-197)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=111, GD=17 (XOR=44, XNOR=35, NOT=0)` | 114@19 (mizopl, 0-NOT) / 120@17 (NIST/Joe 0-NOT A=32 AD=4) | -3 gates & -2 depth vs zero-NOT SOTA 114@19 (-9g vs 120@17) | `0899e10f4e240db3` |
| **AES InvS-Box (FIPS-197)** | `{AND, XOR, XNOR} (#NOT=0)` | `A=32, AD=5, G=112, GD=16 (XOR=41, XNOR=39, NOT=0)` | 116@16 (mizopl, 0-NOT) / 122@16 (NIST) / 112@16 (Joe-b-20, 1 NOT) | -4 gates vs zero-NOT SOTA 116@16 (-10g vs NIST; -1 NOT vs Joe-b-20) | `92e07b0c2b85263f` |
| **AES [MixColumns; InvMixColumns] Combined (64x32)** | `g-XOR / d-XOR(14)` | `132 XOR @ d=14 (64x32)` | 176 (trivial sum 88+88 of optimal separate MC & InvMC) | -44 XOR gates (-25.0%) via unified shared DAG | `edcc5f9b52afc6f4` |
| **AES [MixColumns; InvMixColumns] Combined (64x32)** | `d-XOR(11)` | `133 XOR @ d=11 (64x32)` | 179@11 (separate 88@5 + 91@11) | -46 XOR gates (-25.7%) at depth 11 | `69f98639c455f2ec` |
| **AES [MixColumns; InvMixColumns] Combined (64x32)** | `d-XOR(10)` | `134 XOR @ d=10 (64x32)` | 180@10 (separate 88@5 + 92@10) | -46 XOR gates (-25.6%) at depth 10 | `a91b25e248601eaa` |
| **AES [MixColumns; InvMixColumns] Combined (64x32)** | `d-XOR(9)` | `139 XOR @ d=9 (64x32)` | 182@9 (separate 88@5 + 94@9) | -43 XOR gates (-23.6%) at depth 9 | `9f7ecb19b9f3705e` |
| **AES [MixColumns; InvMixColumns] Combined (64x32)** | `d-XOR(8)` | `143 XOR @ d=8 (64x32)` | 184@8 (separate 88@5 + 96@8) | -41 XOR gates (-22.3%) at depth 8 | `d3cde7bce6d71874` |
| **AES [MixColumns; InvMixColumns] Combined (64x32)** | `d-XOR(6)` | `149 XOR @ d=6 (64x32)` | 191@6 (separate 88@5 + 103@6) | -42 XOR gates (-22.0%) at depth 6 | `ceae4f32ffca664e` |
| **Whirlpool (ISO/IEC 10118-3, 64x64)** | `d-XOR(7)` | `392 XOR @ d=7 (64x64)` | 416@6 (d<=7) / 395@8 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -24 XOR gates at d<=7; dominates 395@8 (-3g, -1d) | `85a7c0ee26c06e8a` |
| **Whirlpool (ISO/IEC 10118-3, 64x64)** | `d-XOR(8)` | `391 XOR @ d=8 (64x64)` | 395@8 / 391@9 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -4 XOR gates at depth 8; -1 depth vs 391@9 | `7dcbc07821fd1a89` |
| **Whirlpool (ISO/IEC 10118-3, 64x64)** | `g-XOR / d-XOR(9)` | `390 XOR @ d=9 (64x64)` | 391@9 / 390@10 (Joe-b-20 Nov 2026) / 425@11 (NIST) | -1 XOR gate at depth 9; -1 depth at global min 390 XOR | `b16f700c626bab9b` |
| **Grostl (SHA-3 Finalist, 64x64)** | `d-XOR(12)` | `354 XOR @ d=12 (64x64)` | 364@11 (d<=12) / 362@13 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -10 XOR gates at d<=12 (-56g vs NIST 410@12); dominates 362@13 | `1f7accd1e35702d9` |
| **Grostl (SHA-3 Finalist, 64x64)** | `d-XOR(13)` | `353 XOR @ d=13 (64x64)` | 362@13 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -9 XOR gates at depth 13 | `c72763d736e3c003` |
| **Grostl (SHA-3 Finalist, 64x64)** | `g-XOR / d-XOR(14)` | `349 XOR @ d=14 (64x64)` | 360@14 / 349@15 (Joe-b-20 Nov 2026) / 410@12 (NIST) | -11 XOR gates at depth 14; -1 depth at global min 349 XOR | `0239d9aaf1d99aba` |
| **Khazad (NESSIE, 64x64)** | `d-XOR(12)` | `342 XOR @ d=12 (64x64)` | 432@11 (d<=13) / 344@14 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -90 XOR gates at d<=12; dominates 344@14 (-2g, -2d) | `6f2f058005d290f3` |
| **Khazad (NESSIE, 64x64)** | `d-XOR(13)` | `341 XOR @ d=13 (64x64)` | 432@11 (d<=13) / 344@14 (Joe-b-20 Nov 2026) | -91 XOR gates at d<=13; dominates 344@14 (-3g, -1d) | `d5dfe1c63628e371` |
| **Khazad (NESSIE, 64x64)** | `g-XOR / d-XOR(14)` | `340 XOR @ d=14 (64x64)` | 344@14 / 340@15 (Joe-b-20 Nov 2026) / 366@18 (NIST) | -4 XOR gates at depth 14; -1 depth at global min 340 XOR | `6c085e2076f811da` |
| **FOX MU8 (64x64)** | `d-XOR(8)` | `506 XOR @ d=8 (64x64)` | 539@8 / 512@9 (Joe-b-20 Nov 2026) / 540@14 (NIST) | -33 XOR gates at depth 8; strictly dominates 512@9 (-6g, -1d) | `b396de857d4607eb` |
| **FOX MU8 (64x64)** | `d-XOR(9)` | `501 XOR @ d=9 (64x64)` | 512@9 / 502@10 (Joe-b-20 Nov 2026) | -11 XOR gates at depth 9; dominates 502@10 (-1g, -1d) | `a151aa33c78e924c` |
| **FOX MU8 (64x64)** | `g-XOR / d-XOR(10)` | `500 XOR @ d=10 (64x64)` | 502@10 / 500@11 (Joe-b-20 Nov 2026) / 540@14 (NIST) | -2 XOR gates at depth 10; -1 depth at global min 500 XOR | `335593e065b4948c` |
| **Twofish (AES Finalist, 32x32)** | `d-XOR(9)` | `107 XOR @ d=9 (32x32)` | 108@8 / 107@10 (Joe-b-20 Nov 2026) / 111@8 (NIST) | -1 XOR gate at depth 9; -1 depth vs 107@10 | `4d2bb2ac6598b4d4` |
| **CLEFIA M1 (ISO/IEC 29192-2, 32x32)** | `d-XOR(8)` | `100 XOR @ d=8 (32x32)` | 101@8 / 100@9 (Joe-b-20 Nov 2026) / 103@10 (NIST) | -1 XOR gate at depth 8; -1 depth vs 100@9 | `fc4e1064084cdd8d` |
| **Whirlwind M0 (32x32)** | `d-XOR(11)` | `169 XOR @ d=11 (32x32)` | 187@6 (d<=13) / 170@14 (Joe-b-20 Nov 2026) / 183@14 (NIST) | -18 XOR gates at d<=11; dominates 170@14 (-1g, -3d) | `4b20ec4b5b8765fc` |
| **Whirlwind M0 (32x32)** | `d-XOR(12)` | `168 XOR @ d=12 (32x32)` | 187@6 (d<=13) / 170@14 (Joe-b-20 Nov 2026) | -19 XOR gates at d<=12; dominates 170@14 (-2g, -2d) | `1845fa3e4a00ce61` |
| **Whirlwind M0 (32x32)** | `d-XOR(13)` | `165 XOR @ d=13 (32x32)` | 187@6 (d<=13) / 170@14 / 165@15 (Joe-b-20 Nov 2026) | -22 XOR gates at d<=13; -2 depth vs 165@15 | `a01a16f68627ed28` |
| **Whirlwind M0 (32x32)** | `d-XOR(14)` | `164 XOR @ d=14 (32x32)` | 170@14 / 164@16 (Joe-b-20 Nov 2026) / 183@14 (NIST) | -6 XOR gates at depth 14 (-19g vs NIST); -2 depth vs 164@16 | `35f9d11856295a4f` |
| **Whirlwind M0 (32x32)** | `g-XOR / d-XOR(18)` | `163 XOR @ d=18 (32x32)` | 163@19 (Joe-b-20 Nov 2026) | -1 depth at global min 163 XOR | `b52e8660acc1982d` |
| **Whirlwind M1 (32x32)** | `d-XOR(11)` | `180 XOR @ d=11 (32x32)` | 200@6 (d<=12) / 185@13 (Joe-b-20 Nov 2026) | -20 XOR gates at d<=11; dominates 185@13 (-5g, -2d) | `9f4f8cdd708ba984` |
| **Whirlwind M1 (32x32)** | `d-XOR(12)` | `176 XOR @ d=12 (32x32)` | 200@6 (d<=12) / 185@13 (Joe-b-20 Nov 2026) | -24 XOR gates at d<=12; dominates 185@13 (-9g, -1d) | `26a52d84494b16cf` |
| **Whirlwind M1 (32x32)** | `d-XOR(13)` | `174 XOR @ d=13 (32x32)` | 185@13 / 175@14 (Joe-b-20 Nov 2026) | -11 XOR gates at depth 13; dominates 175@14 (-1g, -1d) | `3a7a9f7fc55c2f2a` |
| **Whirlwind M1 (32x32)** | `d-XOR(14)` | `173 XOR @ d=14 (32x32)` | 175@14 (Joe-b-20 Nov 2026) | -2 XOR gates at depth 14 | `21ce565349ad545e` |
| **Whirlwind M1 (32x32)** | `d-XOR(16)` | `171 XOR @ d=16 (32x32)` | 172@15 / 171@18 (Joe-b-20 Nov 2026) / 187@16 (NIST) | -16 XOR gates vs NIST 187@16; -2 depth vs 171@18 | `d353bf4949355392` |
| **Whirlwind M1 (32x32)** | `g-XOR / d-XOR(18)` | `170 XOR @ d=18 (32x32)` | 170@19 (Joe-b-20 Nov 2026) | -1 depth at global min 170 XOR | `1c248e7352655e29` |

---

## 3. Zero-Trust Triple Verification & Negative Tamper Results (91/91 PASS!)

| Verification Gate | Method | Result |
| :--- | :--- | :--- |
| **Gate 1 (Solver Internal)** | Rust bitset / 256-bit truth-table verifier (`crypto_circuit_hunter verify` / `sbox`) | **91 / 91 PASS** |
| **Gate 2 (Independent Python)** | Pure-Python arbitrary-precision verifier (`scripts/verify_circuit_independent.py`, zero floats, zero shared code) | **91 / 91 PASS** |
| **Gate 2 (Negative Tamper Suite)** | Mutating 1 wire/op, swapping outputs, injecting cycle, decrementing gate/depth/AND claims, cross-model `g-XOR -> s-XOR` | **91 / 91 ALL REJECTED (exit code 1)** |
| **Gate 3 (Executable C99)** | Standalone bitsliced C99 compiled with MSVC `cl.exe /TC /W4 /WX /O2` (**zero warnings**) and executed across all basis/256-entry inputs + **102,400 deterministic random vectors** | **91 / 91 COMPILED & EXECUTED PASS** |

### Sample Verbatim Gate-2 JSON Output (`clefia-s1-a32-ad5-g105-gd24`)
```json
{
  "model": "sbox",
  "bit_order": "msb0",
  "counts": {
    "AND": 32,
    "XOR": 58,
    "XNOR": 15,
    "OR": 0,
    "NAND": 0,
    "NOR": 0,
    "NOT": 0
  },
  "nonlinear_gates": 32,
  "total_gates": 105,
  "mult_depth": 5,
  "output_depth": 24,
  "status": "PASS",
  "circuit_sha256": "3a7b7761d6ee0d08379b1ab0e8e20fab41e4dd45b5c3d1e2eed0c6db2d599007",
  "spec_sha256": "45e089c53fa6389ba98e5d8980d8f077042941abb6d25072e0404e54454658f2",
  "tamper_tests": {
    "tamper_gate_op": {
      "rejected": true,
      "error": "S-box mismatch on 192/256 inputs (bit_order=msb0)"
    },
    "tamper_cycle": {
      "rejected": true,
      "error": "Line 1: undefined input wire in 't_cyc = t_fwd XOR x0'"
    },
    "tamper_claimed_gates_minus_1": {
      "rejected": true,
      "error": "Total gate count 105 exceeds claimed 104"
    },
    "tamper_claimed_depth_minus_1": {
      "rejected": true,
      "error": "Depth 24 exceeds claimed 23"
    },
    "tamper_claimed_and_minus_1": {
      "rejected": true,
      "error": "Nonlinear gate count 32 exceeds claimed 31"
    }
  }
}
```

### Sample Verbatim Gate-3 MSVC C99 Execution Log (`/TC /W4 /WX /O2`)
```text
C99_PASS khazad-xor491-d5 basis=64 random=102400 gates=491 depth=5
C99_PASS foxmu8-xor640-d5 basis=64 random=102400 gates=640 depth=5
C99_PASS klsw17-8x8-gf256-inv-xor441-d5 basis=64 random=102400 gates=441 depth=5
C99_PASS jpst17-8x8-gf256-inv-xor605-d5 basis=64 random=102400 gates=605 depth=5
C99_PASS skop15-8x8-gf256-inv-xor405-d5 basis=64 random=102400 gates=405 depth=5
C99_PASS whirlpool-xor450-d5 basis=64 random=102400 gates=450 depth=5
C99_PASS skop15-8x8-gf256-xor466-d5 basis=64 random=102400 gates=466 depth=5
C99_PASS bkl16-8x8-gf256-xor518-d4 basis=64 random=102400 gates=518 depth=4
C99_PASS skop15-8x8-gf16-xor224-d4 basis=32 random=102400 gates=224 depth=4
C99_PASS ss17-8x8-gf16-xor217-d4 basis=32 random=102400 gates=217 depth=4
C99_PASS klsw17-8x8-gf256-inv-xor423-d6 basis=64 random=102400 gates=423 depth=6
C99_PASS jpst17-8x8-gf256-inv-xor593-d6 basis=64 random=102400 gates=593 depth=6
C99_PASS khazad-xor463-d6 basis=64 random=102400 gates=463 depth=6
C99_PASS grostl-xor493-d5 basis=64 random=102400 gates=493 depth=5
... (ALL 91/91 C99 harnesses compiled under MSVC /TC /W4 /WX /O2 with ZERO warnings and passed 100%)
```

---

## 4. Mandatory Post-Discovery Live Novelty Audit (`2026-12-11`)

Full audit logs are recorded in `data/post_discovery_audit.json`. Every single record was audited live on December 11, 2026 against `usnistgov/Circuits`, `Joe-b-20/xor-circuit-research` (`circuits/README.md`, 7,048 paths across 59 linear maps + 125 AES S-box/InvS-box circuits), `mizopl/we-star`, IACR ePrint 2019–2026 (including Wei et al. `2019/738`, Maximov–Ekdahl TCHES 2019, Jeon et al. TCHES 2025, Jean `2026/1481`), `proofminer.org`, and `hypersolve.fun`. Zero external published circuits match or dominate any claimed record under its stated model.
