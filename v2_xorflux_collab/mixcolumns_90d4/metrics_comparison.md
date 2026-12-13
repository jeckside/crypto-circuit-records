# AES MixColumns 90@4 Hardware Pair Comparison

Reference: Joe's 40 benchmarked `90@4` circuits in `hardware/research/results/table.csv` have `sta_nangate45` in `[0.187756 ns, 0.207269 ns]`.

| Metric | `mixcolumns_90d4_high_cp_fanout` | `mixcolumns_90d4_low_cp_fanout` | Delta (High vs Low) | Ref: Joe `89@4` |
|---|---:|---:|---:|---:|
| Gates (`G`) / Depth (`D`) | `90@4` | `90@4` | equal (`90@4`) | `89@4` |
| Dead gates / Distinct non-input masks | `0` / `90` | `0` / `90` | both strictly irredundant | `0` / `89` |
| **Joe `sta_nangate45` (ns)** | **0.221382** | **0.182049** | **+0.039333 ns (+21.61%)** | 0.190456 |
| **Joe `sta_sky130hd` (ns)** | **0.834820** | **0.662848** | **+0.171972 ns (+25.94%)** | 0.704314 |
| Max fanout ON critical paths (zero-slack) | **5** | **3** | +2 | 4 |
| Max fanout OFF critical paths (`slack >= 1`) | 3 | **4** | -1 | 2 |
| Max gate-fanout sum on a depth-4 path | **12** | **8** | +4 | 9 |
| Mean gate-fanout sum across depth-4 paths | 7.59 | 6.76 | +0.83 | 6.94 |
| Total sum of fanouts of zero-slack gates | 87 | 79 | +8 | 65 |
| Zero-slack gates (`slack == 0`) / Off-CP gates | 52 / 38 | 50 / 40 | — | 40 / 49 |
| Outputs at depth 4 (`out_at_max`) | 14 | 15 | -1 | 12 |
| Number of distinct depth-4 critical paths | 82 | 74 | +8 | 64 |
| Global gate `fo_max` | 5 | 4 | +1 | 4 |
| Global gate `fo_mean` / `fo_sd` | 1.622 / 0.692 | 1.600 / 0.611 | — | 1.596 / 0.575 |
| Global `fo_ge3` / `fo_ge5` / `fo_sumsq` | 6 / 1 / 422 | 8 / 0 / 412 | — | 6 / 0 / 404 |
| Primary input `in_fo_max` / `in_fo_sum` | 4 / 66 | 3 / 68 | — | 3 / 68 |
| Critical-path gate fanout histogram | `{1: 23, 2: 26, 3: 1, 4: 1, 5: 1}` | `{1: 24, 2: 23, 3: 3}` | — | `{1: 18, 2: 20, 3: 1, 4: 1}` |
| Off-critical-path gate fanout histogram | `{1: 18, 2: 19, 3: 1}` | `{1: 17, 2: 22, 4: 1}` | — | `{1: 21, 2: 28}` |
| All-gate fanout histogram | `{1: 41, 2: 45, 3: 2, 4: 1, 5: 1}` | `{1: 41, 2: 45, 3: 3, 4: 1}` | — | `{1: 39, 2: 48, 3: 1, 4: 1}` |

### Worst STA Path (Nangate45)
- **High CP fanout**: `[('x15', 0, 1, 2.3218), ('t10', 1, 5, 11.609), ('t31', 2, 4, 9.2872), ('y23', 3, 2, 6.2198), ('y31', 4, 1, 3.898)]`
- **Low CP fanout**: `[('x23', 0, 3, 6.9654), ('t24', 1, 3, 6.9654), ('t46', 2, 2, 4.6436), ('t57', 3, 2, 4.6436), ('y1', 4, 1, 3.898)]`
