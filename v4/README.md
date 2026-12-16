# v4.0.0 Circuit Archive (Delta Over `v3.0.0`)

**216 strictly non-dominated new circuits** (**25 linear `GF(2)` circuits across 20 ciphers** and **191 zero-`NOT` 8-bit S-box circuits across 12 standards**), strictly improving on the combined frontier `max(v3.0.0 [346], Joe-b-20/xor-circuit-research@b1583caa, usnistgov/Circuits@12030e3)` (including all linear and nonlinear seed banks).

All **25/25** linear circuits include formal Lean 4 kernel proofs (`lean_certs/`, using `XorCert` with `decide +kernel`, zero `sorry`, zero `native_decide`, axioms strictly in `{propext, Classical.choice, Quot.sound}`).

## Verification

Standalone check (Python 3 standard library only):

```bash
python v4/verify_v4.py
```

Direct compatibility with `Joe-b-20/xor-circuit-research` checkers:

```bash
python3 circuits/check.py v4/linear
python3 circuits/crosscheck.py v4/linear
python3 circuits/check.py v4/sbox
```

## All 25 New Linear Records (`linear/`, 20 ciphers, 25/25 Lean 4)

| Cipher | `v4.0.0` (`G@D`) | Previous best (`max(v3, Joe, NIST)`) | Improvement |
|---|---:|---:|---|
| `bkl16-8x8-gf256` (`64x64`) | `448@6`, `434@7` | `457@6`, `435@7` | **-9G** at d=6; -1G at d=7 |
| `grostl` (`64x64`) | `350@9` | `354@9` | **-4G** at d=9 |
| `jpst17-8x8-gf256-inv` (`64x64`) | `524@5`, `515@6`, `485@9` | `525@5`, `518@6`, `488@8` | -1G at d=5; **-3G** at d=6; new Pareto at d=9 |
| `whirlpool-maelstrom` (`64x64`) | `401@5` | `403@5` | **-2G** at d=5 (`G18` CP-SAT `OPTIMAL` over 1,925-mask bank) |
| `fox-mu8` (`64x64`) | `570@5` | `572@5` | **-2G** at d=5 |
| `ls16-8x8-gf256` (`64x64`) | `402@6` | `403@6` | -1G at d=6 |
| `ss17-8x8-gf256` (`64x64`) | `398@5` | `399@5` | -1G at d=5 |
| `skop15-8x8-gf256-inv` (`64x64`) | `314@11` | `314@12` | -1 depth at global min |
| `bkl16-4x4-gf256` (`32x32`) | `104@3`, `100@5` | `112@3`, `101@5` / `100@7` | **-8G** at d=3; -1G at d=5 (-2 depth at 100G) |
| `jpst17-4x4-gf256` (`32x32`) | `86@3` | `94@3` | **-8G** at d=3 |
| `ls16-4x4-gf256` (`32x32`) | `106@3` | `114@3` | **-8G** at d=3 |
| `anubis-clefia-m0` (`32x32`) | `91@6` | `92@5` / `91@8` | -2 depth at global min |
| `klsw17-m-8x8-gf16-0x13-inv` (`32x32`) | `162@12`, `161@15` | `162@13`, `161@16` | -1 depth at 162G and global min |
| `skop15-4x4-gf256-inv` (`32x32`) | `84@9` | `85@9` / `84@10` | -1G at d=9 (-1 depth at global min) |
| `skop15-8x8-gf16` (`32x32`) | `167@5` | `184@4` / `166@6` | New Pareto at d=5 (-17G vs d=4) |
| `skop15-8x8-gf16-inv` (`32x32`) | `198@5` | `199@5` | -1G at d=5 |
| `qarma128` (`32x32`) | `48@2` | `48@6` (NIST) | **-4 depth** at 48G |
| `qarma64` (`16x16`) | `24@2` | `24@8` (NIST) | **-6 depth** at 24G |
| `jpst17-4x4-gf16-inv` (`16x16`) | `42@4` | `43@4` | -1G at d=4 |
| `small-scale-aes` (`16x16`) | `45@3` | `46@3` | -1G at d=3 |

## Nonlinear 8-Bit S-Box Summary (`sbox/`, 191 circuits, 12 standards, `#NOT = 0`)

| S-Box | New circuits | Headline `v4.0.0` breakthroughs (`A/AD/G/GD`) | Delta vs `max(v3, Joe, NIST)` |
|---|---:|---|---|
| `whirlpool-sbox` | 27 | **`25/10/102/30`**, **`25/9/103/29`**, **`26/8/106/30`**, **`29/7/110/26`**, **`79/4/462/23`**, `86/4/461/15` | **-3G** at 25-AND (`105->102`), **-5G/-7GD** at 26-AND, **-8G** at 29-AND, **sub-80 AND at AD=4 (`82->79`)**, **-41G** at `86/4` |
| `kuznyechik-pi` | 9 | **`80/4/463/20`**, `80/4/467/18`, **`81/4/454/21`**, `81/4/458/17`, `123/4/528/14` | **New global min `#AND = 80`** (`82 -> 80` via G55-v2 `32x7x7` tensor-rank + `--sparse`), -28G at GD=14 |
| `camellia-s1..s4` (x4) | 71 (`18+17+18+18`) | **`28/5/126/26`** (x4), `28/5/128/24` (x4), **`32/5/108/22`** (x4), `35/3/140/25` (x4) | **28-AND @ 126G across all 4 Camellia S-boxes** (-2G on S1, first 28-AND on S2-S4); -4GD at `32/5/108` (x4) |
| `clefia-s1` | 19 | **`32/7/103/25`**, **`35/3/137/22`**, **`33/4/106/20`**, `32/4/112/21`, `29/4/128/24` | -2GD at `32/7/103`; **-1G/-7GD** at AD=3 (`138/29->137/22`); strong AD=4 compression |
| `sm4-sbox` | 20 | `32/5/108/23`, `32/7/107/26`, `28/5/128/23`, `31/5/115/24`, `33/4/115/16` | -3GD at `32/5/108`; -5GD at 28-AND |
| `aria-s2` | 18 | **`28/5/128/25`**, `32/5/106/26`, `32/5/107/24`, `31/5/114/27`, `33/4/111/17` | **-1G** at 28-AND (`129->128`); -1GD at `32/5/106` |
| `aria-s2inv` | 15 | **`35/3/144/24`**, **`31/5/113/27`**, `32/7/107/24`, `33/4/110/19`, `32/4/116/23` | **-7G** at AD=3 (`151->144`); **-3G** at 31-AND (`116->113`) |
| `aes-invsbox` | 8 | `28/4/129/23`, `35/3/140/25`, `35/3/141/24`, `31/5/114/30`, `32/4/121/16` | Strictly non-dominated Pareto improvements over v3 + NIST seeds |
| `aes-sbox` | 4 | **`31/5/110/27`**, `31/5/114/21`, `29/4/130/18`, `35/3/142/18` | **-4GD** at `31/5/110` (`31->27`) and tighter GD Pareto points |

## Contents

- `linear/`, `linear_slp/` — 25 canonical NCFF `.circ.txt` files, 20 `.mat.txt` specifications, and matching `.slp` files
- `lean_certs/` — 25 Lean 4 `XorCert` formal proofs
- `sbox/`, `sbox_slp/` — 191 zero-`NOT` NCFF `.circ.txt` files, 12 `.fn.json` specifications, and matching `.slp` files
- `benchmarks/` — controlled equal-CPU A/B comparison JSONs (`ab_g48_vs_g45.json`, `ab_v24_vs_v23b.json`, `ab_v25_vs_v24.json`, `conjecture_tensors_v4.json`)
- `METHODS.md` — concise summary of `G48`–`G58` algorithms, equal-CPU benchmarks, and open conjectures
- `manifest.json` — machine-readable index with metrics and SHA-256 digests
- `verify_v4.py`, `SHA256SUMS.txt` — standalone verification script and checksums
