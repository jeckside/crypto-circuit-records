# v2.0.0 — XORFlux Collaboration & Extended Pareto Frontiers (2026-12-13)

**Author:** Eugene Volokitin (`volokitineugene@gmail.com`)  
**Attribution:** All `XORFlux` v8 linear search runs, `circuits/check.py` checks, `BoolFlux` verifications, `hardware/research/features.py` delay calibrations, and the four 28-AND AES S-box cores from commit `bfe51b5f` are built directly on the open-source tools and circuits of **Joe Bachir** ([`Joe-b-20/xor-circuit-research`](https://github.com/Joe-b-20/xor-circuit-research)).

This directory preserves all `v1.0.0` artifacts untouched (`../circuits/`, `../paper/`, `../verify_all.py`) and adds independently verified `v2.0.0` results across four tracks:

## One-Command Verification (Python 3 Standard Library Only)

```bash
python v2_xorflux_collab/verify_v2.py
```

Checks all SHA-256 digests in `SHA256SUMS.txt`, all **28 linear circuits** (`2` MixColumns + `9` `d=4..5` + `17` `d=4..18`, exact matrix match, gate count, depth, `0` dead gates), and all **85 S-box `.slp` circuits** (256/256 truth table, `#NOT = 0`).

---

## 1. `xorflux_lowdepth/` — 9 Low-Depth 64x64 Linear Maps (`d = 4..5`)

Obtained with `XORFlux` v8 (20 workers, 80% strict / 20% +1-depth repair, default `large`-profile restart timers untouched) over our `v1.0.0` low-depth seeds. All **182 frontier improvements at the target depth** came from strict workers (repair workers improved the frontier at target depth + 1, and only `klsw17inv-repair` beat its seed at the target depth with `440@5`).

| Map (`64x64`) | Depth | Our `v1.0.0` Seed | `Joe-b-20` Repo | New `v2.0.0` | Total Budget |
|---|---:|---:|---:|---:|---|
| `khazad` | 5 | `491@5` | `1055@5` (`485@5` email) | **`468@5`** | `270m` (`4.5h`, resumed from `60m`) |
| `fox-mu8` | 5 | `640@5` | `1078@5` (`638@5` email) | **`614@5`** | `270m` (`4.5h`, resumed from `60m`) |
| `klsw17-m-8x8-gf256-inv` | 5 | `441@5` (`423@6`) | `868@5` | **`408@5`** | `120m` (`2.0h`, resumed from `30m`) |
| `jpst17-8x8-gf256-inv` | 5 | `605@5` (`593@6`) | `1027@5` | **`577@5`** | `120m` (`2.0h`, resumed from `30m`) |
| `whirlpool-maelstrom` | 5 | `450@5` | `759@5` | **`421@5`** | `70m` (resumed from `25m`) |
| `grostl` | 5 | `493@5` | `502@5` | **`467@5`** | `45m` (single run) |
| `bkl16-8x8-gf256` | 4 | `518@4` | `725@4` | **`515@4`** | `45m` (single run) |
| `ls16-8x8-gf256` | 4 | `460@4` | — | **`448@4`** | `45m` (single run) |
| `ss17-8x8-gf256` | 4 | `456@4` | — | **`443@4`** | `45m` (single run) |

**Reproducibility note:** `configs/campaign_20w_khazad_foxmu8.toml` (`60m`), `campaign_20w_klsw17inv_jpst17inv.toml` (`30m`), and `campaign_20w_whirlpool.toml` (`25m`) record the initial launch durations extended via `xorflux resume` to `270m`, `120m`, and `70m` total. All of our own starting seed JSONs are included under `configs/{seeds,extra_seeds}/`. Joe Bachir's private email seeds `khazad-485.json` and `foxmu8-638.json` (also referenced in `campaign_20w_khazad_foxmu8.toml`) are intentionally omitted from this public repository until he publishes them in `Joe-b-20/xor-circuit-research`.

---

## 2. `pareto_middepth_d4_d18/` — 17 Mid/High-Depth Classical `g-XOR` Pareto Circuits (`d = 4..18`)

Seeded by our independent Exact Kraft/Huffman Tree-Rebalancing + Value-Set + CaDiCaL195 SAT engine and followed by a 5-minute `XORFlux` v8 strict pass (5 workers per point) on the 8 main `d = 6..11` targets (shaving another **-120 gates** across all 8). All 17 are strictly non-dominated against `Joe-b-20/xor-circuit-research`, `v1.0.0`, and our `d = 4..5` runs above, and all 8 starting seed JSONs are included under `configs/middepth_seeds/`.

- **`khazad` (`64x64`):** `376@9` (vs `460`), `353@10` (vs `433`), `345@11` (vs `432`), `340@14` (vs `344`; min-size at `d=14` vs `d=15`)
- **`fox-mu8` (`64x64`):** `558@6` (vs `605`), `518@7` (vs `599`), `506@8` (vs `539`), `501@9` (vs `512`), `500@10` (vs `502`; min-size at `d=10` vs `d=11`)
- **`grostl` (`64x64`):** `377@8` (vs `455`), `355@10` (vs `404`, also beats `364@11..360@14`), `349@14` (vs `360`; min-size at `d=14` vs `d=15`)
- **`whirlpool-maelstrom` (`64x64`):** `401@6` (vs `416`), `391@8` (vs `395`), `390@9` (vs `391`; min-size at `d=9` vs `d=10`)
- **`fox-mu4` (`32x32`):** `134@4` (vs `141`)
- **`whirlwind-m1` (`32x32`):** `170@18` (vs `171`; min-size at `d=18` vs `d=19`)

---

## 3. `iso_sboxes_28and_bfe51b5/`, `sbox_deep_polish/`, and `sm4_for_boolflux/`

- **Audit of `Joe-b-20` commit `bfe51b5f` (4 28-AND AES cores):** `129@25` (`AD=4`) and `131@21` (`AD=4`) were in our 41-core `v1.0.0` screening; `127@21` (`AD=5`) and `135@17` (`AD=5`) were new.
- **35 verified zero-NOT improvements across both passes (32 mutually non-dominated after merging):** 30 new 28-AND points from the 2,040-automorphism transfer pass + 5 flagship deep-polish improvements (`SM4 32/7/108/26`, `32/7/109/23`, `32/7/111/22`; `CLEFIA S1 28/5/129/20` superseding `130/20`; `ARIA S2^-1 28/4/134/20` superseding `134/21` and `136/20`).
- **`sm4_for_boolflux/`:** 17 zero-NOT SM4 Pareto circuits (`.circ.txt` and `.slp`) led by `32/7/108/26` (`sm4-sbox-a32-ad7-g108-gd26-xx76-21.circ.txt`), all verified by `boolflux/cli.py verify --target sm4 --model nist` (`core=True indep=True lib=True`), alongside all 11 new `Camellia S1` circuits.

---

## 4. `mixcolumns_90d4/` — Controlled AES MixColumns `90@4` Hardware Pair

Calibrated directly against `Joe-b-20/xor-circuit-research/hardware/research/features.py` with the pinned OpenROAD-flow-scripts Liberty files (`90b19ec4`, `0.000e+00` diff vs `table.csv` on `89@4`), with `0` dead gates and `90` distinct non-input linear masks:

- `mixcolumns_90d4_high_cp_fanout`: `sta_nangate45 = 0.221382 ns` (`SKY130HD 0.834820 ns`), `max CP fanout = 5`, `off-CP max = 3`, `depth-4 path sum = 12`
- `mixcolumns_90d4_low_cp_fanout`: `sta_nangate45 = 0.182049 ns` (`SKY130HD 0.662848 ns`), `max CP fanout = 3`, `off-CP max = 4`, `depth-4 path sum = 8`

Both circuits are provided in `.circ.txt`, `.slp`, and `hwbench`-format Verilog-2001 (`.v`).
