# Cryptographic Boolean and XOR Circuit Records

**Author:** Eugene Volokitin (`volokitineugene@gmail.com`), Saint Petersburg State University of Aerospace Instrumentation (SUAI)

This repository collects independently verified combinational circuits for standardized symmetric-key linear layers (`g-XOR` and depth-bounded `d-XOR`) and 8-bit S-boxes (`{AND, XOR, XNOR}`, `#NOT = 0`), together with formal Lean 4 proofs and open-source synthesis tools in Rust and Python.

All circuits use NIST NCFF (`.circ.txt`) and straight-line program (`.slp`) formats and are checked against [`usnistgov/Circuits`](https://github.com/usnistgov/Circuits) (`12030e3`) and [`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research) (`b1583caa`).

## Quick Verification

All verifiers use the Python 3 standard library only:

```bash
python v3/verify_v3.py                # v3.0.0: 346 circuits + 141 Lean 4 cert audits + SHA-256
python v2_xorflux_collab/verify_v2.py # v2.0.0: 28 linear + 85 S-box circuits + SHA-256
python verify_all.py --tamper         # v1.0.0: 91 circuits + negative tamper tests
```

## Summary of Current Results (`v3.0.0`)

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
├── v3/                        # v3.0.0 unified archive (141 linear + 141 Lean 4 certs + 205 S-boxes)
├── v2_xorflux_collab/         # v2.0.0 archive (XORFlux v8 runs, ISO transfers, MixColumns 90@4 pair)
├── circuits/                  # v1.0.0 archive (91 linear and ISO/IEC S-box circuits)
├── specs/                     # Reference GF(2) matrices and S-box lookup tables
├── solvers/
│   ├── hyperflux/             # v3.0.0 Rust crate (8 binaries) + portable Python ODC/CP-SAT modules
│   ├── rust_solver/           # v1/v2 linear & S-box Rust optimizer
│   ├── mc90_hunter/           # v2 AES MixColumns 90@4 hardware-pair search
│   ├── kraft_huffman_sat_engine/  # v2 depth-rebalancing + CaDiCaL SAT engine
│   └── sbox_transfer_and_sat/ # v2 2,040-automorphism transfer & SAT-LNS scripts
├── paper/                     # v1.0.0 LaTeX preprint and compiled PDF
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
  title        = {Cryptographic Boolean and XOR Circuit Records (v3.0.0)},
  year         = {2026},
  howpublished = {\url{https://github.com/jeckside/crypto-circuit-records}},
  note         = {MIT License}
}
```
