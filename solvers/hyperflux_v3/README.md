# `solvers/hyperflux_v3/` — Pure-Rust AVX2 `HyperFlux v23b` & Exact ODC / CP-SAT Engines

Complete open-source implementation (MIT License) of the `v3.0.0` algorithmic engines that produced the `346` unified world records in [`../../v3_hyperflux_breakthrough/`](../../v3_hyperflux_breakthrough/README.md).

## 1. Pure-Rust AVX2 Linear & Algebraic Engines (`hyperflux_rs/`)

Zero external C/C++ dependencies; compiles cleanly with **0 warnings**:

```bash
cd solvers/hyperflux_v3/hyperflux_rs
cargo build --release
```

Produces 8 native binaries in `target/release/`:
- **`hyperflux`** (`v23b`): Cache-local flat-arena AVX2 incremental `d-XOR`/`g-XOR` optimizer with `G35` Global $O(G)$ Associative Pivot-Hoisting (`move_global_hoist`), `G43` Global Exact `R(u₁) ∩ R(u₂)` FO1/FO2 Collision Engine + Tier-0 Free Kill, Slack-Aware Reparenting, `v20b` Context-Aware Submatrix BnB, and `G1` Internal Slice Dualization.
- **`sl_reduce_beam`** (`G34v2`): Two-sided `SL(n, F₂) × SL(n, F₂)` row+column middle-meet beam reducer (`8W–0L` vs one-sided Xiang; discovered `CLEFIA M1 98@13`).
- **`gxor_beam`** (`G37`): Fast two-sided `g-XOR` middle-meet beam basin generator (`5×–10×` faster than RNBP on `64×64`/`128×128`).
- **`quotient_rnbp`** (`G32-v3`) & **`quotient_hf`**: Exact `Aut(M)` orbit-quotient equivariant solvers (`|G| = 8 → 4 → 2 → 1`).
- **`xiang_bp`**, **`half_dag_rnbp`**, **`tensor_flip_v2`**: Baseline comparison, half-DAG middle-cut, and bilinear tensor-flip engines.

Quick self-test (verifies invariants and reproduces `AES MixColumns <= 89@6` in <2s):
```bash
./target/release/hyperflux selftest
```

## 2. Exact SAT/CP-SAT & 256-Bit ODC Nonlinear S-Box Engines (`python_engines/`)

Requires Python 3.10+ (`ortools` / `python-sat` for CP-SAT/SAT modules; pure Python for `G39`/`G45` ODC engines):

- `g1_tellegen.py` & `g1_kuznyechik_exact.py` — Exact Rectangular Tellegen Transposition ($G(M^T) = G(M) + m - n$) and 255-universe exact `Kuznyechik l-step` CP-SAT solver (`168@7..165@20`).
- `g2_automorphism.py` & `g2_quotient_solver.py` — General exact `Aut(M)` group finder and quotient solver.
- `g3_superbank_colgen.py` & `g18_gxor_superbank_cpsat.py` — Column-Generation / Dual-Priced Super-Bank CP-SAT exact extraction.
- `g11_v2_kraft_slice_cpsat.py` — Kraft-constrained internal slice exact resynthesis.
- `g23_exact_255_sbox_zone_cpsat.py` — Complete 255-universe exact Top+Bottom S-box linear zone CP-SAT.
- `g36_sbox_bilinear_twist.py` — `#AND`-preserving `GL(2, F₂)` shared-factor `AND`-star twists.
- `g38_multizone_v2.py` — Zero-AD-Constraint Theorem multi-zone joint affine CP-SAT (`4.5×` speedup).
- `g39_sbox_global_odc_hoist.py` & `g45_sbox_joint_odc_fusion.py` — Exact 256-bit Observability Don't-Care (`care[z]`) AND-killer, 0-gate ODC wire fusion, global associative hoist, and nonlinear `R(u₁) ∩ R(u₂)` FO1 collision engine (`CLEFIA S1 → 103`, `AES 28-AND → 124`, `SM4 → 106 & 127`, `Whirlpool S-Box → 105`).
- `g41_g39_winner_conjugator.py` & `g47_clefia103_nuclear_conjugator.py` — Exact `2,040/2,040` `GF(2^8)^{-1}` automorphism conjugator with exact affine-constant transport `e' = B_m(0x63) ⊕ e_b`.
- `bench_ab_v9.py`, `ab_v21_vs_v20b.py`, `ab_v23_vs_v21b.py`, `ab_g34_slbeam_vs_rnbp.py`, `ab_g37_gxorbeam_vs_rnbp.py`, `ab_g45_vs_g39c.py` — Controlled equal-CPU Win32 `GetProcessTimes` A/B benchmark harnesses.
