# Solver Source Code

Open-source release of our synthesis and optimization engines behind `v1.0.0` and `v2.0.0`. All three Rust crates have **zero external dependencies** and build cleanly with standard `cargo build --release`.

## Components

1. **`rust_solver/` (`crypto_circuit_hunter`, pure Rust):**
   - Multi-threaded linear `g-XOR` / `d-XOR` / `s-XOR` optimizer (`vset`, `rr_vset`, `lns`, `dual_lns`, `hyper_opt`, `pincer_opt`, `constructive`) and zero-`NOT` S-box optimizer (`sbox_opt`, `sbox --squeeze`).
   - Build:
     ```bash
     cd solvers/rust_solver
     cargo build --release
     ```

2. **`mc90_hunter/` (pure Rust + `eval_joe_features.py`):**
   - Dedicated 24-thread optimizer that generated the controlled AES MixColumns `90@4` hardware pair (`mixcolumns_90d4_high_cp_fanout` vs `mixcolumns_90d4_low_cp_fanout`) under strict invariants (`G = 90`, `D = 4`, `0` dead gates, `90` distinct non-input masks), calibrated against Joe Bachir's `hardware/research/features.py` (`0.000e+00` diff on `89@4`).
   - Build:
     ```bash
     cd solvers/mc90_hunter
     cargo build --release
     ```

3. **`kraft_huffman_sat_engine/` (`crypto_slp_engine`, pure Rust + Python SAT scripts):**
   - Exact Kraft/Huffman Tree-Rebalancing + Value-Set + CaDiCaL195 SAT engine (`rust_engine/` + `scripts/engine3_sat_optimizer.py`, `engine4_algebraic_seeds.py`, `verify_slp_independent.py`) that produced the `d = 4..18` classical `g-XOR` Pareto seeds (which `XORFlux` v8 then tightened by another 120 gates in 5-minute strict passes).
   - Build:
     ```bash
     cd solvers/kraft_huffman_sat_engine/rust_engine
     cargo build --release
     ```

4. **`sbox_transfer_and_sat/` (Python + `python-sat` / CaDiCaL):**
   - 2,040-automorphism tower-field transfer (`sbox_transport_conjugate.py`, `transfer_bfe51b5_to_iso.py`), `bfe51b5` audit (`audit_bfe51b5.py`), zero-`NOT` zone/SAT-LNS polish (`sat_lns_sbox.py`, `sat_lns_linear.py`, `sbox_zone_optimizer.py`, `polish_flagships.py`).
   - Optional dependency for SAT-LNS scripts: `pip install python-sat`.

*Note:* The Python orchestration scripts preserve their original local Windows workspace path constants for transparency and are shared directly for inspection and algorithmic exchange.
