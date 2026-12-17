# v5.0.0 Circuit Archive (Delta Over `v4.0.0`)

**230 strictly non-dominated new circuits** (**52 linear `GF(2)` circuits across 32 ciphers** — including **23 on `64x64` / `128x128` flagships** — and **178 zero-`NOT` 8-bit S-box circuits across 12 standards**), strictly improving on the full combined frontier `max(v4.0.0 [216], v3.0.0 [346], v2.0.0, v1.0.0, Joe-b-20/xor-circuit-research@b1583caa, usnistgov/Circuits@12030e3)` (including all linear and nonlinear seed banks).

**Formal Verification Breakthrough (304 Lean 4 `v4.33.1` Kernel Proofs):**
- **52/52** V5 linear circuits formally certified in Lean 4 (`lean_xorcerts/`, using `XorCert` with `decide +kernel`, zero `sorry`, zero `native_decide`).
- **178/178** V5 zero-`NOT` S-box circuits formally certified in Lean 4 (`lean_boolcerts/`, using our new self-contained **`BoolCert`** library in [`lean_boolcert_lib/`](lean_boolcert_lib/) with `decide +kernel`, zero `sorry`, zero `native_decide`, axioms strictly in `{propext, Classical.choice, Quot.sound}`).
- **74/74** bonus Lean 4 `BoolCert` proofs retroactively certifying crown-jewel `v3.0.0` / `v4.0.0` S-box records (`bonus_v3v4_boolcerts/`).

## Verification

Standalone check (Python 3 standard library only — checks all SHA-256 digests, all 52 linear `.circ.txt` + `.slp`, all 178 S-box `.circ.txt` + `.slp`, all 304 Lean 4 certificates, and `lean_boolcert_lib/`):

```bash
python v5/verify_v5.py
```

Direct compatibility with `Joe-b-20/xor-circuit-research` checkers:

```bash
python3 circuits/check.py v5/linear
python3 circuits/crosscheck.py v5/linear
python3 circuits/check.py v5/sbox
```

Re-checking any Lean 4 `BoolCert` proof with Lean 4 `v4.33.1`:

```bash
cd v5/lean_boolcert_lib
lake build
lake env lean ../lean_boolcerts/whirlpool-sbox/whirlpool-sbox-a25-ad10-g98-gd31-xx73-26.lean
```

## All 52 New Linear Records (`linear/`, 32 ciphers, 52/52 Lean 4 `XorCert`)

| Cipher | Size | `v5.0.0` (`G@D`) | Previous best (`max(v4, v3, Joe, NIST)`) | Improvement |
|---|---:|---:|---:|---|
| `aria` | `128x128` | **`368@5`** | `382@6`, `378@8`, `373@9`, `369@10`, `368@11` | **`-6` depth** at 368G (`G64-B` `M_16 (x) I_8`, dominates 5 prior points) |
| `grostl` | `64x64` | **`378@6`**, **`365@7`**, **`354@8`** | `403@6`, `368@7`, `356@8` | **`-25G`** at d=6; `-3G` at d=7; `-2G` at d=8 |
| `khazad` | `64x64` | **`452@5`**, **`420@6`**, **`409@7`**, **`343@10`** | `460@5`, `433@6`, `412@7`, `346@9 / 339@11` | **`-8G`** at d=5; **`-13G`** at d=6; `-3G` at d=7; new Pareto at d=10 |
| `bkl16-8x8-gf256` | `64x64` | **`484@4`**, **`447@5`**, **`440@6`** | `485@4`, `458@5`, `448@6` | `-1G` at d=4; **`-11G`** at d=5 (beats v4's `448@6` at d=5); **`-8G`** at d=6 |
| `klsw17-m-8x8-gf256` | `64x64` | **`342@5`**, **`328@6`**, **`316@7`**, **`314@8`** | `356@5`, `338@6`, `333@7`, `325@8` | **`-14G`** at d=5; **`-10G`** at d=6; **`-17G`** at d=7; **`-11G`** at d=8 (`G64-B`) |
| `klsw17-m-8x8-gf256-inv` | `64x64` | **`390@5`**, **`348@6`**, **`342@7`**, **`320@9`** | `394@5`, `364@6`, `354@7`, `327@10` | **`-4G`** (`G64` OPTIMAL) at d=5; **`-16G`** at d=6; **`-12G`** at d=7; **`-7G/-1D`** at d=9 |
| `fox-mu8` | `64x64` | **`526@6`** | `528@6` | `-2G` at d=6 |
| `jpst17-8x8-gf256-inv` | `64x64` | **`513@6`** | `515@6` | `-2G` at d=6 |
| `ss17-8x8-gf256` | `64x64` | **`390@6`** | `392@6` | `-2G` at d=6 |
| `skop15-8x8-gf256-inv` | `64x64` | `318@10` | `320@9 / 314@11` | New Pareto point at d=10 |
| `klsw17-m-8x8-gf16-0x13-inv` | `32x32` | `161@12`, **`154@13`** | `162@12`, `161@15` | **New global `g-XOR` record (`-7G/-2D` below `161@15`)**; `-1G` at d=12 |
| `skop15-4x4-gf256` | `32x32` | `94@3`, `88@4`, **`86@5`** | `89@4`, `88@6`, `87@7` | **New global `g-XOR` record (`-1G/-2D` below `87@7`)**; `-1G` at d=4; new `D_min=3` |
| `skop15-4x4-gf256-inv` | `32x32` | `92@3`, `88@4`, `86@6` | `90@4`, `88@5`, `86@7` | New `D_min=3`; `-2G` at d=4; `-1D` at 86G |
| `ss16-4x4-gf256-inv` | `32x32` | `94@4`, `90@6`, `89@9` | `91@5`, `90@7`, `88@10` | New `D_min=4`; `-1D` at 90G; new Pareto at d=9 |
| `aes-invmixcolumns` | `32x32` | **`89@14`** | `89@15` | `-1` depth at 89G |
| `whirlwind-m1` | `32x32` | **`178@9`** | `181@9` | **`-3G`** at d=9 |
| `anubis-clefia-m0` | `32x32` | `100@4` | `92@5` | New `D_min=4` |
| `bkl16-4x4-gf256` | `32x32` | `101@4` | `102@4` | `-1G` at d=4 |
| `clefia-m1` | `32x32` | `100@8` | `101@7 / 99@9` | New Pareto point at d=8 |
| `fox-mu4` | `32x32` | `120@7` | `121@7 / 120@8` | `-1G` at d=7 (`-1D` at 120G) |
| `klsw17-m-4x4-gf256-inv` | `32x32` | `80@3` | `76@4` | New `D_min=3` |
| `lw16-4x4-gf256-inv-had` | `32x32` | `87@3` | `85@4` | New `D_min=3` |
| `skop15-8x8-gf16` | `32x32` | `154@9` | `155@9` | `-1G` at d=9 |
| `skop15-8x8-gf16-inv` | `32x32` | `172@9` | `174@8 / 163@10` | New Pareto point at d=9 |
| `bkl16-4x4-gf16` | `16x16` | `42@3` | `40@4` | New `D_min=3` |
| `jpst17-4x4-gf16` | `16x16` | `43@3` | `41@4` | New `D_min=3` |
| `jpst17-4x4-gf16-inv` | `16x16` | `46@3` | `42@4` | New `D_min=3` |
| `lw16-4x4-gf16-inv` | `16x16` | `47@3` | `44@4` | New `D_min=3` |
| `skop15-4x4-gf16` | `16x16` | `47@3` | `45@4` | New `D_min=3` |
| `skop15-4x4-gf16-inv` | `16x16` | `46@3` | `44@4` | New `D_min=3` |
| `ss16-4x4-gf16` | `16x16` | `42@3` | `40@4` | New `D_min=3` |
| `ss16-4x4-gf16-inv` | `16x16` | `40@3` | `38@4` | New `D_min=3` |

## Nonlinear 8-Bit S-Box Summary (`sbox/`, 178 circuits, 12 standards, `#NOT = 0`, 178/178 Lean 4 `BoolCert`)

| S-Box | New circuits | Headline `v5.0.0` breakthroughs (`A/AD/G/GD`) | Delta vs `max(v4, v3, Joe, NIST)` |
|---|---:|---|---|
| `whirlpool-sbox` | **43** | **`25/10/98/31`** (sub-100G!), `25/10/99/29`, `25/10/100/28`, `25/10/102/25`, **`25/9/102/30`**, `29/7/108/26`, **`75/4/432/32`**, **`93/3/435/20`**, `93/3/438/16`, `82/4/420/17`, `86/4/494/13` | **`-4G` all-time minG (`102->98`, first sub-100G zero-NOT Whirlpool!)**; `-5GD` at 102G; **`-4 AND / -30G` at AD=4 (`79/4/462->75/4/432`)**; **`-1 AND` at AD=3 (`94->93`)** |
| `kuznyechik-pi` | **22** | **`74/4/440/26`**, `74/4/441/25`, `74/5/438/27`, **`75/5/428/26`**, **`75/4/430/25`**, `75/4/432/24`, `79/4/460/22`, `81/4/457/17`, `122/4/525/14`, `122/4/529/13` | **`-6 AND` global min (`80->74`)** via `G59-v2`; **`-9G` all-time minG (`437->428` at 75 AND)**; `-1 AND` at GD=13..14 |
| `camellia-s1..s4` (x4) | **52** (`13x4`) | **`33/4/108/24`** (x4), `32/5/109/21` (x4), `32/4/118/22` (x4), `32/4/120/19` (x4), `28/5/127/24` (x4), `29/4/130/25` (x4), `35/3/143/20` (x4) | Exact 0-gate rotation mirror across all 4 Camellia S-boxes; tight `AD=3/4/5` and `28-AND` low-GD frontier |
| `aria-s2inv` | **17** | **`32/5/106/25`**, `32/5/107/23`, `32/4/114/24`, `32/4/124/18`, `33/4/108/21`, `33/4/110/18`, **`35/3/142/21`**, `35/3/154/18` | **New all-time minG (`107->106` at AD=5)**; `-2GD` at `32/5/107`; `-2G/-3GD` at AD=3 (`144/24->142/21`) |
| `clefia-s1` | **15** | **`33/4/105/20`**, `33/4/106/19`, **`33/4/108/17`**, `32/4/113/19`, `31/5/113/21`, `28/4/132/22`, `29/4/128/22`, `35/3/138/21` | `-1G` at `AD=4` (`106->105`, GD=20); ultra-low `GD=17` at `33/4/108`; dense `AD=3/4` compression |
| `sm4-sbox` | **12** | **`32/7/106/27`**, `32/5/111/20`, `31/5/114/28`, `33/4/109/19`, `33/4/110/18`, `32/4/120/20`, `35/3/142/23`, `35/3/164/17` | `-1GD` at all-time `106G`; `-1G` at `31/5` (`115->114`); tight low-GD `AD=3/4` frontier |
| `aria-s2` | **12** | **`33/4/107/24`**, `33/4/108/23`, `33/4/110/18`, `32/5/108/23`, `28/5/128/24`, `29/4/129/22`, `35/3/142/23`, `35/3/153/18` | `-1GD` at `28/5/128` (`25->24`); dense `AD=3/4/5` Pareto expansion |
| `aes-invsbox` | **4** | **`32/4/122/15`**, **`28/4/148/16`**, `35/3/141/19`, `35/3/142/18` | Ultra-low `GD=15` at `32/4` and `GD=16` at `28/4`; tight `AD=3` GD points |
| `skinny8` | **1** | **`8/4/28/9`** | **`-1GD` (`10->9`)** at optimal 8-AND / 28-gate SKINNY-8 S-box |

## Contents

- `linear/`, `linear_slp/` — 52 canonical NCFF `.circ.txt` files, 32 `.mat.txt` specifications, and 52 matching `.slp` files
- `sbox/`, `sbox_slp/` — 178 zero-`NOT` NCFF `.circ.txt` files, 12 `.fn.json` specifications, and 178 matching `.slp` files
- `lean_xorcerts/` — 52 Lean 4 `XorCert` formal kernel proofs (100% of V5 linear records)
- `lean_boolcerts/` — 178 Lean 4 `BoolCert` formal kernel proofs (100% of V5 S-box records)
- `lean_boolcert_lib/` — self-contained Lean 4 `v4.33.1` `BoolCert` verifier library (`lakefile.toml`, `lean-toolchain`, `BoolCert.lean`, `BoolCert/{Spec,Check,Sound,Parse}.lean`)
- `bonus_v3v4_boolcerts/` — 74 bonus Lean 4 `BoolCert` proofs covering `v3.0.0`/`v4.0.0` crown-jewel S-box records + `BONUS_V3V4_BOOLCERT_MANIFEST.json`
- `benchmarks/` — controlled equal-CPU A/B comparison JSONs (`ab_g59v2_vs_g55.json`, `ab_g60_fresh_vs_g48.json`, `ab_g60_vs_g48.json`, `ab_g63_vs_v25.json`, `ab_g64b_vs_v25.json`, `ab_g67_vs_g59v2.json`) and `g65_holygrail_report.json`
- `METHODS.md` — summary of `G59-v2`–`G68` algorithms, equal-CPU A/B benchmarks, and proven vs open conjectures
- `paper_v5_delta.tex` — LaTeX delta section and summary table for IACR ePrint v2
- `manifest.json` — machine-readable index with metrics and LF SHA-256 digests
- `verify_v5.py`, `SHA256SUMS.txt` — standalone zero-dependency verifier and cross-platform LF SHA-256 checksums
