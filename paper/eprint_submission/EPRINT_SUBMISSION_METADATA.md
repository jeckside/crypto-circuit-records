# IACR Cryptology ePrint Archive — Ready-to-Paste Submission Metadata

Target portal: https://eprint.iacr.org/submit

## 1. Title
HyperFlux, BoolHyperFlux, and Hierarchical Tensor-Rank Factorization: Machine-Checked Linear Layers and Zero-NOT S-Box Circuits

## 2. Author(s)
- **Name:** Eugene Volokitin
- **ORCID:** 0009-0003-7756-818X (https://orcid.org/0009-0003-7756-818X)
- **Affiliation:** Saint Petersburg State University of Aerospace Instrumentation (SUAI), Saint Petersburg, Russia
- **Email:** volokitineugene@gmail.com

## 3. Category
- **Primary Category:** Implementation (or Symmetric-Key Cryptography / Implementation)

## 4. Keywords (comma-separated, 118/120 chars)
circuit minimization, linear SLP, d-XOR, g-XOR, S-box, ODC, multiplicative complexity, tensor rank, flip graph, Lean 4

## 5. Abstract (MathJax-clean for ePrint web form)
We present a general-purpose suite of bit-parallel Rust/AVX2 synthesis engines and algebraic decomposition methods for combinational linear layers over $\mathbb{F}_2$ and 8-bit nonlinear S-boxes in the strict zero-NOT basis {AND, XOR, XNOR}, without any cipher-specific heuristics.

For 2-input g-XOR and depth-bounded d-XOR($D$) linear circuits, we first diagnose a controlled three-arm ablation (3.33 CPU-h per arm) on XORFlux v9, showing that internal +1-depth depth.repair moves consume 5.3% of fleet CPU across $2.46 \times 10^6$ proposals with 0.00% acceptance and 0/29 target-depth wins, whereas fixed-depth external basin jumps achieve 2.6x larger total savings. We then introduce HyperFlux, a cache-local Rust AVX2 incremental ValueSet engine featuring $O(G)$ global associative pivot hoisting, required-depth-filtered fanout-1/2/3 intersection collapse, interior layer-cut resynthesis ($M = R \cdot L$), online full-state primal/transpose flips ($M \leftrightarrow M^\top$), depth-bounded two-sided $\mathrm{SL}(m,\mathbb{F}_2) \times \mathrm{SL}(n,\mathbb{F}_2)$ beam search, and rectangular Tellegen transposition coupled with complete 255-variable CP-SAT. Against the combined public frontier of usnistgov/Circuits (12030e3) and Joe-b-20/xor-circuit-research (b1583caa), our combined v3.0.0 $\cup$ v4.0.0 archive yields 148 mutually non-dominated linear circuits across 43 ciphers (144 strictly improving on both repositories across 42 ciphers, plus 4 improvements over b1583caa on AES InvMixColumns), lowering the unconstrained g-XOR minimum on 22 ciphers (and lowering depth at the global minimum on 5 more), including Khazad 332@15 and 460@5, FOX MU8 489@8 and 570@5, Grøstl 339@13 and 439@5, Whirlpool 376@8 and 401@5, BKL16 433@8 and 485@4, KLSW17-M-Inv 308@13, ARIA 128x128 368@11, Kuznyechik $\ell$-step 165@20 (168@7 at $D_{\min}=7$), and QARMA-64/128 at depth 2. All 166 archived linear circuits across v3/ and v4/ carry kernel-checked Lean 4 XorCert proofs (decide +kernel, zero sorry, zero native_decide).

For 8-bit S-boxes (#NOT = 0, 256/256 exact), we introduce: (i) BoolHyperFlux, a pure-Rust 256-bit ([u64; 4]) observability don't-care (ODC) optimizer computing exact care[w] masks in 26-29 us on 103-gate circuits and delivering a 49.4x geometric-mean iter/CPU-s speedup (3W-0L-3T) over Python ODC search in equal-CPU A/B tests; (ii) exhaustive 2,040-automorphism $\mathbb{F}_{2^8}^{-1}$ conjugation with zero-AD multi-zone CP-SAT; and (iii) a hierarchical (3+3+2) binary tensor-rank factorization reducing any black-box 8-bit S-box at multiplicative depth $\mathrm{AD} \le 4$ to #AND $= 33 + R(T)$ for a $32 \times 7 \times 7$ binary tensor $T$. Using a Kauers-Moosbauer flip-graph with $O(1)$ u128 2-step triangle lookahead and Phase-2 sparsity annealing (tensor_flip_v3), we break the generic 82-AND ($R \le 49$) depth-4 barrier on both GOST Kuznyechik $\pi$ (82 -> 80 ANDs) and ISO Whirlpool (82 -> 79 ANDs). Across 13 standardized S-boxes we obtain 251 mutually non-dominated zero-NOT circuits (247 strictly undominated by all zero-NOT baselines in both repositories), including CLEFIA S1 32/7/103/25, SM4 32/7/106/28, ARIA S2 32/5/106/26, Camellia S1-S4 28/5/126/26 and 32/5/108/22 (x4), and Whirlpool 25/10/102/30. All circuits, Lean 4 proofs, A/B JSON telemetry, and pure-Rust solvers are released under the MIT license, and we explicitly separate formally verified results from unresolved open conjectures.

## 6. Comments / Artifacts URL
15 pages, 2 figures, 6 tables. All circuits (NCFF + SLP), 166 Lean 4 XorCert proofs, controlled equal-CPU A/B benchmark JSONs, and zero-dependency pure-Rust solvers (MIT License): https://github.com/jeckside/crypto-circuit-records (tags v3.0.0 and v4.0.0).

## 7. Files Ready for Upload
- **PDF upload:** `volokitin2026_hyperflux_eprint.pdf` (15 pages, `285,245` bytes, compiled with zero LaTeX/BibTeX warnings)
  - SHA-256: `cdfc3ebfd6aa108c118fcbc503724fa4fb9a45fcf523e3f0be77766681bb241f`
- **LaTeX source archive:** `volokitin2026_hyperflux_source.tar.gz` (`93,385` bytes, self-contained: `main.tex`, `references.bib`, `main.bbl`, `figures/fig_ab_benchmarks.pdf`, `figures/fig_pareto_64x64.pdf`, `README_BUILD.txt`; verified by clean unpack + recompile)
  - SHA-256: `67d8d9453e8cfdffcfad14abfd2cf784835ac393c55c57fe39bf7600c5ca6935`
