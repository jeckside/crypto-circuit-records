# Cryptographic Boolean and XOR Circuit Records

**Author:** Eugene Volokitin ([ORCID 0009-0003-7756-818X](https://orcid.org/0009-0003-7756-818X), `volokitineugene@gmail.com`), Saint Petersburg State University of Aerospace Instrumentation (SUAI)

**Preprint (15 pages, PDF + LaTeX source):** [`paper/main.pdf`](paper/main.pdf) — *HyperFlux, BoolHyperFlux, and Hierarchical Tensor-Rank Factorization: Machine-Checked Linear Layers and Zero-NOT S-Box Circuits* (December 16, 2026)

This repository collects independently verified combinational circuits for standardized symmetric-key linear layers (`g-XOR` and depth-bounded `d-XOR`) and 8-bit S-boxes (`{AND, XOR, XNOR}`, `#NOT = 0`), together with formal Lean 4 proofs and open-source synthesis tools in Rust and Python.

All circuits use NIST NCFF (`.circ.txt`) and straight-line program (`.slp`) formats and are checked against [`usnistgov/Circuits`](https://github.com/usnistgov/Circuits) (`12030e3`) and [`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research) (`b1583caa`).

## Quick Verification

All verifiers use the Python 3 standard library only:

```bash
python v5/verify_v5.py                # v5.0.0: 230 new strict circuits (NCFF+SLP) + 304 Lean 4 certs + SHA-256
python v4/verify_v4.py                # v4.0.0: 216 new strict circuits + 25 Lean 4 cert audits + SHA-256
python v3/verify_v3.py                # v3.0.0: 346 circuits + 141 Lean 4 cert audits + SHA-256
python v2_xorflux_collab/verify_v2.py # v2.0.0: 28 linear + 85 S-box circuits + SHA-256
python verify_all.py --tamper         # v1.0.0: 91 circuits + negative tamper tests
```

## Summary of Latest Results (`v5.0.0` Delta Over `v4.0.0`)

The new [`v5/`](v5/README.md) archive adds **230 strictly non-dominated circuits** over the entire combined baseline `max(v4.0.0 [216], v3.0.0 [346], v2.0.0, v1.0.0, Joe-b-20@b1583caa, NIST@12030e3)` (including all linear and nonlinear seed banks), together with **304 formal Lean 4 `v4.33.1` kernel proofs** (`decide +kernel`, zero `sorry`, zero `native_decide`, standard axioms only):

- **52 new linear `GF(2)` circuits across 32 ciphers** (`0` dead gates; **23 on `64x64`/`128x128` flagships**), all **52/52 formally certified in Lean 4** (`XorCert`):
  - **`aria` (`128x128`)**: **`368@5`** (`-6` depth below `368@11`, dominating 5 prior Pareto points via `G64-B` exact Kronecker decomposition `M_16 (x) I_8`).
  - **`grostl` (`64x64`)**: **`378@6`** (`-25G` vs `403@6`), **`365@7`** (`-3G`), **`354@8`** (`-2G`).
  - **`khazad` (`64x64`)**: **`452@5`** (`-8G`), **`420@6`** (`-13G`), **`409@7`** (`-3G`), **`343@10`**.
  - **`bkl16-8x8-gf256` (`64x64`)**: **`484@4`** (`-1G`), **`447@5`** (`-11G`, beats v4's `448@6` at depth 5), **`440@6`** (`-8G`).
  - **`klsw17-m-8x8-gf256` & `-inv` (`64x64`)**: `342@5` (`-14G`), `328@6` (`-10G`), `316@7` (`-17G`), `314@8` (`-11G`); inverse `390@5` (`G64` OPTIMAL), `348@6` (`-16G`), `342@7` (`-12G`), `320@9` (`-7G/-1D`).
  - **New global `g-XOR` world records**: **`klsw17-m-8x8-gf16-0x13-inv` `154@13`** (`-7G/-2D` below `161@15`) and **`skop15-4x4-gf256` `86@5`** (`-1G/-2D` below `87@7`), plus `aes-invmixcolumns` `89@14` (`-1D`), `fox-mu8` `526@6`, `jpst17-8x8-gf256-inv` `513@6`, `ss17-8x8-gf256` `390@6`, and `whirlwind-m1` `178@9`.
- **178 new zero-`NOT` 8-bit S-box circuits across 12 standards** (`256/256`, `0` dead gates), all **178/178 formally certified in Lean 4** via our new self-contained **`BoolCert`** kernel verifier ([`v5/lean_boolcert_lib/`](v5/lean_boolcert_lib/)), plus **74/74 bonus `BoolCert` proofs** retroactively certifying crown-jewel `v3`/`v4` S-boxes:
  - **`whirlpool-sbox` (43 circuits)**: **first sub-100-gate zero-`NOT` Whirlpool S-box `25/10/98/31`** (`-4G` vs `102G`), `25/10/99/29`, `25/10/100/28`, `25/10/102/25` (`-5GD`), `25/9/102/30`, `29/7/108/26`, **`75/4/432/32`** (`-4 AND / -30G` at `AD=4`), and **`93/3/435/20`** (`94 -> 93` at `AD=3`).
  - **`kuznyechik-pi` (22 circuits)**: **new global min `#AND = 74`** (`80 -> 74`: **`74/4/440/26`**, `74/4/441/25`, `74/5/438/27`) and **new all-time min total gates `428`** (**`75/5/428/26`**, **`75/4/430/25`**, `-9G` vs `437G`) via `G59-v2` `GL(8, F_2)` Multi-Block Birthday-Collision Bilinear Rank-Drop (`gl8_tensor_v4`).
  - **`aria-s2inv` (17 circuits)**: **new all-time min gates `32/5/106/25`** (`107 -> 106G`), `32/4/114/24`, `35/3/142/21`.
  - **`clefia-s1` (15) / `camellia-s1..s4` (52 = 13x4) / `sm4-sbox` (12) / `aria-s2` (12) / `aes-invsbox` (4) / `skinny8` (1)**: `clefia-s1` `33/4/105/20` & `33/4/108/17`, `sm4` `32/7/106/27` & `31/5/114/28`, `camellia-s1..s4` `33/4/108/24` & `32/5/109/21` (x4), `aes-invsbox` `32/4/122/15`, and **`skinny8` `8/4/28/9`** (`-1GD`).

See [`v5/README.md`](v5/README.md) and [`v5/METHODS.md`](v5/METHODS.md) for complete `v5.0.0` tables, four proven equal-CPU A/B wins (`G59-v2` `4W-0L`, `G60` `5W-3L-2T`, `G63` `1W-0L-7T`, `G64-B` `4W-0L`, plus honest reject of `G67` assembly `1W-3L`), Lean 4 `BoolCert` verification instructions, and `v5/paper_v5_delta.tex`.

## Summary of `v4.0.0` Archive (Delta Over `v3.0.0`)

The new [`v4/`](v4/README.md) archive adds **216 strictly non-dominated circuits** over the entire combined baseline `max(v3.0.0 [346], Joe-b-20@b1583caa, NIST@12030e3)` (including all linear and nonlinear seed banks):

- **25 new linear `GF(2)` circuits across 20 ciphers** (`0` dead gates), all **25/25 formally certified in Lean 4** (`XorCert`, `decide +kernel`, zero `sorry`, zero `native_decide`): including `bkl16-8x8-gf256` `448@6` (-9G), `grostl` `350@9` (-4G), `jpst17-8x8-gf256-inv` `524@5` / `515@6` (-3G) / `485@9`, `whirlpool-maelstrom` `401@5` (-2G), `fox-mu8` `570@5` (-2G), `skop15-8x8-gf256-inv` `314@11`, `qarma128` `48@2` (-4 depth vs NIST), `qarma64` `24@2` (-6 depth vs NIST), and -8G improvements at `d=3` on `bkl16/jpst17/ls16-4x4-gf256`.
- **191 new zero-`NOT` 8-bit S-box circuits across 12 standards** (`256/256`, `0` dead gates):
  - **`kuznyechik-pi`**: **new global min `#AND = 80`** (`82 -> 80`: `80/4/463/20`, `81/4/454/21`) via hierarchical `(3+3+2)` `32x7x7` tensor-rank + `--sparse` annealing (`tensor_flip_v3`).
  - **`whirlpool-sbox`**: **`25/10/102/30`** (-3G), **`25/9/103/29`** (-2G/-1GD at `AD=9`), **`26/8/106/30`** (-5G/-7GD), **`29/7/110/26`** (-8G), **sub-80 AND at `AD=4`: `79/4/462/23`** (`82 -> 79`), and `86/4/461/15` (-41G).
  - **`camellia-s1..s4` (x4)**: **`28/5/126/26`** (x4), `28/5/128/24` (x4), `32/5/108/22` (-4GD, x4).
  - **`clefia-s1`**: `32/7/103/25` (-2GD), `35/3/137/22` (-1G/-7GD), `33/4/106/20`, `32/4/112/21`.
  - **`aria-s2` / `aria-s2inv`**: `28/5/128/25` (-1G), `35/3/144/24` (-7G at `AD=3`), `31/5/113/27` (-3G).
  - **`aes-sbox` / `aes-invsbox` / `sm4-sbox`**: `aes-sbox` `31/5/110/27` (-4GD), `sm4` `32/5/108/23` / `28/5/128/23`, plus 30+ new Pareto points.

See [`v4/README.md`](v4/README.md) and [`v4/METHODS.md`](v4/METHODS.md) for complete `v4.0.0` tables, equal-CPU A/B proofs (`boolhyperflux` `49.4x` speedup, `3W-0L-3T`), and open conjectures.

## Summary of `v3.0.0` Baseline Archive

The latest archive in [`v3/`](v3/README.md) contains **346 mutually non-dominated circuits**:

- **141 linear `GF(2)` circuits across 40 ciphers** (`0` dead gates), all **141/141 formally certified in Lean 4** (`XorCert`, `decide +kernel`, zero `sorry`, zero `native_decide`), including 41 global `g-XOR` improvements across 22 ciphers.
- **205 zero-`NOT` 8-bit S-box circuits across 13 standards** (`256/256` verified, `0` dead gates).

### Selected Linear Layers (`v3/linear/`)

| Cipher | Size | Low-depth (`v3.0.0`) | Min gates (`v3.0.0`) | Previous min (`b1583caa` / NIST) |
|---|---|---|---|---|
| Khazad | `64x64` | `460@5`, `362@8` | `332@15` | `338@15` / `366@18` |
| FOX MU8 | `64x64` | `572@5`, `528@6` | `489@8` | `496@8` / `540@14` |
| Grostl | `64x64` | `439@5`, `368@7` | `339@13` | `347@10` / `410@12` |
| Whirlpool | `64x64` | `403@5`, `388@6` | `376@8` | `383@9` / `425@11` |
| BKL16 | `64x64` | `485@4`, `458@5` | `433@8` | `439@9` / `465@10` |
| JPST17-Inv | `64x64` | `525@5`, `499@7` | `484@10` | `492@12` / `528@11` |
| KLSW17-M-Inv | `64x64` | `394@5`, `332@8` | `308@13` | `324@21` / `368@12` |
| KLSW17-M | `64x64` | `356@5`, `338@6` | `311@13` | `321@10` / `364@11` |
| LS16 / SS17 | `64x64` | `429@4` / `415@4` | `396@7` / `382@7` | `403@8` / `389@10` |
| ARIA | `128x128` | `382@6`, `378@8` | `368@11` | `382@10` / `387@7` |
| Kuznyechik `l`-step | `8x128` | `168@7` (`D_min=7`) | `165@20` | `178@7` / 415 direct |
| AES `[MC; InvMC]` | `64x32` | `149@5` (`D_min=5`) | `129@14` | `139@7`, `129@15` |
| CLEFIA M1 | `32x32` | `112@4` | `98@13` | `99@14` / `103@10` |

### Selected 8-Bit S-Boxes (`v3/sbox/`, `#NOT = 0`)

| S-Box | Min gates (`A/AD/G/GD`) | Min AND (`A/AD/G/GD`) | Best `AD=3` (`A/AD/G/GD`) |
|---|---|---|---|
| `clefia-s1` | `32/7/103/27` | `29/4/128/29` | `35/3/138/29` |
| `aes-sbox` | `33/4/105/25` | `28/5/124/27` | — |
| `aes-invsbox` | `31/5/113/34` | `28/5/126/27` | `35/3/140/28` |
| `sm4-sbox` | `32/7/106/28` | `28/5/127/28` | `35/3/140/31` |
| `camellia-s1..s4` | `32/5/108/26` (x4) | `29/4/130/29` (x4) | `35/3/140/26` (x4) |
| `aria-s2` | `32/5/106/27` | `28/5/129/23` | `35/3/142/24` |
| `aria-s2inv` | `32/5/109/21` | `31/5/116/25` | `35/3/151/19` |
| `whirlpool-sbox` | `25/9/105/30` | `25/9/105/30` | `94/3/434/18` |
| `kuznyechik-pi` | `82/4/437/16` | `82/4/437/16` | `95/3/448/15` |
| `skinny8` | `8/4/28/10` | `8/4/28/10` | — |

See [`v3/README.md`](v3/README.md) and [`v3/METHODS.md`](v3/METHODS.md) for complete tables, algorithms, controlled equal-CPU benchmarks, and open questions.

## Repository Layout

```text
.
├── v5/                        # v5.0.0 delta archive (+52 linear + 178 S-boxes + 304 Lean 4 XorCert/BoolCert + BoolCert lib)
├── v4/                        # v4.0.0 delta archive (+25 linear + 25 Lean 4 certs + 191 S-boxes)
├── v3/                        # v3.0.0 unified archive (141 linear + 141 Lean 4 certs + 205 S-boxes)
├── v2_xorflux_collab/         # v2.0.0 archive (XORFlux v8 runs, ISO transfers, MixColumns 90@4 pair)
├── circuits/                  # v1.0.0 archive (91 linear and ISO/IEC S-box circuits)
├── specs/                     # Reference GF(2) matrices and S-box lookup tables
├── solvers/
│   ├── gl8_tensor_v4/         # v5.0.0 pure-Rust GL(8, F_2) + (4+2+2) Birthday-Collision tensor engine (G59-v2)
│   ├── boolhyperflux_v2/      # v5.0.0 pure-Rust AVX2 256-bit zero-NOT S-box engine with OP 13–15 (G60)
│   ├── hyperflux_v26/         # v5.0.0 linear GF(2) Rust AVX2 engine with MidLayer Sandwich + 1400-BnB (G63)
│   ├── boolhyperflux/         # v4.0.0 pure-Rust AVX2 256-bit zero-NOT S-box engine (G48-v3)
│   ├── hyperflux_v25/         # v4.0.0 linear GF(2) Rust AVX2 engine (G49/G57)
│   ├── tensor_flip_v3/        # v4.0.0 u64/u128 triangle-lookahead + --sparse tensor flip-graph (G55-v2)
│   ├── g50_slbeam/            # v4.0.0 depth-bounded rectangular SL(m)xSL(n) beam (G50)
│   ├── quad_and_flip/         # v4.0.0 exterior-algebra quadratic flip-graph (G54-B)
│   ├── hyperflux/             # v3.0.0 Rust crate (8 binaries) + portable Python ODC/CP-SAT modules
│   ├── rust_solver/           # v1/v2 linear & S-box Rust optimizer
│   ├── mc90_hunter/           # v2 AES MixColumns 90@4 hardware-pair search
│   ├── kraft_huffman_sat_engine/  # v2 depth-rebalancing + CaDiCaL SAT engine
│   └── sbox_transfer_and_sat/ # v2 2,040-automorphism transfer & SAT-LNS scripts
├── paper/                     # IACR ePrint manuscript (15p PDF, LaTeX, vector figures, eprint bundle)
├── CITATION.cff               # GitHub / Zenodo citation metadata
├── REPORT.md                  # v1.0.0 technical report
├── verify_all.py              # v1.0.0 verifier
└── verify_circuit_independent.py
```

## Building the Rust Solvers

All Rust crates have zero external C/C++ dependencies:

```bash
cd solvers/hyperflux
cargo build --release
./target/release/hyperflux selftest
```

See [`solvers/README.md`](solvers/README.md) and [`solvers/hyperflux/README.md`](solvers/hyperflux/README.md) for details on each binary and Python module.

## Acknowledgments

Linear-circuit benchmarks, NCFF checkers (`circuits/check.py`, `circuits/crosscheck.py`), the `XORFlux` / `BoolFlux` baselines, the `bfe51b5` 28-AND AES cores, and the Lean 4 `XorCert` framework build on the open-source repository of **Joe Bachir** ([`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research)). Reference benchmark circuits and matrices are from [`usnistgov/Circuits`](https://github.com/usnistgov/Circuits).

## Citation

```bibtex
@misc{volokitin2026circuits,
  author       = {Eugene Volokitin},
  title        = {{HyperFlux}, {BoolHyperFlux}, and Hierarchical Tensor-Rank Factorization: Machine-Checked Linear Layers and Zero-{NOT} {S}-Box Circuits},
  year         = {2026},
  howpublished = {\url{https://github.com/jeckside/crypto-circuit-records}},
  note         = {Releases \texttt{v3.0.0}, \texttt{v4.0.0}, and \texttt{v5.0.0}, MIT License}
}
```
