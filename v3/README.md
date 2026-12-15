# v3.0.0 Circuit Archive

346 mutually non-dominated circuits (141 linear `GF(2)` circuits across 40 ciphers and 205 zero-`NOT` 8-bit S-box circuits across 13 standards), compared against [`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research) (`b1583caa`) and [`usnistgov/Circuits`](https://github.com/usnistgov/Circuits) (`12030e3`).

All 141 linear circuits include formal Lean 4 kernel certificates (`lean_certs/`, using `XorCert` with `decide +kernel`, zero `sorry`, zero `native_decide`, axioms in `{propext, Classical.choice, Quot.sound}`).

## Verification

Standalone check (Python 3 standard library only):

```bash
python v3/verify_v3.py
```

Direct compatibility with `Joe-b-20/xor-circuit-research` checkers:

```bash
python3 circuits/check.py v3/linear
python3 circuits/crosscheck.py v3/linear
python3 circuits/check.py v3/sbox
```

## Selected Linear Results (`linear/`, 141 circuits, 40 ciphers)

41 circuits improve the unconstrained `g-XOR` minimum across 22 ciphers.

| Cipher (`m x n`) | Selected `v3.0.0` points (`G@D`) | Previous best (`b1583caa` / NIST) | Notes |
|---|---|---|---|
| `khazad` (`64x64`) | `460@5`, `412@7`, `362@8`, `332@15` | `467@5`, `338@15` / `366@18` | -7 at d=5; -6 global (-34 vs NIST) |
| `fox-mu8` (`64x64`) | `572@5`, `528@6`, `494@7`, `489@8` | `612@5`, `496@8` / `540@14` | -40 at d=5; -7 global (-51 vs NIST) |
| `grostl` (`64x64`) | `439@5`, `403@6`, `368@7`, `339@13` | `460@5`, `347@10` / `410@12` | -21 at d=5; -92 at d=7; -8 global (-71 vs NIST) |
| `whirlpool-maelstrom` (`64x64`) | `403@5`, `388@6`, `380@7`, `376@8` | `418@5`, `383@9` / `425@11` | -15 at d=5; -7 global at -1 depth |
| `bkl16-8x8-gf256` (`64x64`) | `485@4`, `458@5`, `435@7`, `433@8` | `508@4`, `439@9` / `465@10` | -23 at d=4; -6 global (-32 vs NIST) |
| `jpst17-8x8-gf256-inv` (`64x64`) | `525@5`, `518@6`, `499@7`, `484@10` | `573@5`, `492@12` / `528@11` | -48 at d=5; -8 global (-44 vs NIST) |
| `klsw17-m-8x8-gf256-inv` (`64x64`) | `394@5`, `332@8`, `310@12`, `308@13` | `402@5`, `324@21` / `368@12` | -8 at d=5; -16 global at -8 depth |
| `klsw17-m-8x8-gf256` (`64x64`) | `356@5`, `338@6`, `325@8`, `311@13` | `347@6`, `321@10` / `364@11` | -10 global (-53 vs NIST) |
| `ls16-8x8-gf256` (`64x64`) | `429@4`, `407@5`, `403@6`, `396@7` | `444@4`, `403@8` / `427@9` | -15 at d=4; -7 global at -1 depth |
| `ss17-8x8-gf256` (`64x64`) | `415@4`, `399@5`, `392@6`, `382@7` | `437@4`, `389@10` / `418@9` | -22 at d=4; -7 global at -3 depth |
| `skop15-8x8-gf256-inv` (`64x64`) | `366@5`, `348@7`, `320@9`, `314@12` | `378@5`, `318@14` / `348@13` | -12 at d=5; -4 global at -2 depth |
| `aria` (`128x128`) | `382@6`, `378@8`, `373@9`, `368@11` | `384@4`, `382@10` / `387@7` | -14 global (-19 vs NIST) |
| `kuznyechik-l-step` (`8x128`) | `168@7`, `167@8`, `166@9`, `165@20` | `178@7` / 415 direct | -10 at `D_min=7`; -13 global |
| `aes-mc-invmc-combined` (`64x32`) | `149@5`, `136@7`, `129@14` | `139@7`, `129@15` | First `D_min=5`; -3 at d=7; -1 depth at 129 |
| `clefia-m1` (`32x32`) | `112@4`, `98@13` | `99@14` / `103@10` | -1 global via two-sided `SL x SL` beam |

*Note on `aes-invmixcolumns`:* The four circuits `99@7`, `92@10`, `91@11`, and `88@16` improve on `Joe-b-20/xor-circuit-research@b1583caa` (`101@7`, `93@10`, `92@11`, `88@17`), while matching `usnistgov/Circuits@12030e3` at `d=10,11,16` (NIST holds `98@7`). The remaining 137 linear circuits across 39 ciphers strictly improve on both repositories.

## Nonlinear 8-Bit S-Box Summary (`sbox/`, 205 circuits, `#NOT = 0`)

| S-Box | Circuits | Min gates (`A/AD/G/GD`) | Min AND (`A/AD/G/GD`) | Best `AD=3` (`A/AD/G/GD`) |
|---|---:|---|---|---|
| `aes-invsbox` | 10 | `31/5/113/34` | `28/5/126/27` | `35/3/140/28` |
| `aes-sbox` | 4 | `33/4/105/25` | `28/5/124/27` | — |
| `aria-s2` | 25 | `32/5/106/27` | `28/5/129/23` | `35/3/142/24` |
| `aria-s2inv` | 10 | `32/5/109/21` | `31/5/116/25` | `35/3/151/19` |
| `camellia-s1` | 19 | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `camellia-s2` | 19 | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `camellia-s3` | 19 | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `camellia-s4` | 19 | `32/5/108/26` | `29/4/130/29` | `35/3/140/26` |
| `clefia-s1` | 24 | `32/7/103/27` | `29/4/128/29` | `35/3/138/29` |
| `kuznyechik-pi` | 5 | `82/4/437/16` | `82/4/437/16` | `95/3/448/15` |
| `skinny8` | 2 | `8/4/28/10` | `8/4/28/10` | — |
| `sm4-sbox` | 27 | `32/7/106/28` | `28/5/127/28` | `35/3/140/31` |
| `whirlpool-sbox` | 22 | `25/9/105/30` | `25/9/105/30` | `94/3/434/18` |

## Contents

- `linear/`, `linear_slp/` — 141 canonical NCFF `.circ.txt` files, 41 `.mat.txt` specifications, and matching `.slp` files
- `lean_certs/` — 141 Lean 4 `XorCert` formal proofs
- `sbox/`, `sbox_slp/` — 205 zero-`NOT` NCFF `.circ.txt` files, 13 `.fn.json` specifications, and matching `.slp` files
- `benchmarks/ablation/` — three-arm strict/repair/ping-pong ablation telemetry and SVG plots
- `benchmarks/equal_cpu/` — controlled equal-CPU A/B comparison JSONs
- `METHODS.md` — concise summary of algorithms and benchmarks
- `manifest.json` — machine-readable index with metrics and SHA-256 digests
- `verify_v3.py`, `SHA256SUMS.txt` — standalone verification script and checksums
