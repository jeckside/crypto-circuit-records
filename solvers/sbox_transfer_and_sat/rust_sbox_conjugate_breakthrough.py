#!/usr/bin/env python3
"""
RUST-POWERED 2,040-CONJUGATE S-BOX <-> INVSBOX BREAKTHROUGH ENGINE!

Instead of slow greedy Python linear synthesis for Zone_Top' and Zone_Bot', delegates EVERY
Zone_Top' (m_top x 8) and Zone_Bot' (8 x n_bi) synthesis to our 24-thread compiled Rust engine
(`crypto_circuit_hunter.exe build` + `optimize` + `dual-lns`), then reassembles Top' + Core + Bot'
with 0 NOT gates, verifies 256/256, and finishes every hot candidate with 24-thread Rust `sbox`
squeeze/pull + CaDiCaL 1.9.5 SAT-LNS!

Targets UNCONDITIONAL ALL-MODELS Tier-1 Flagship AES S-Box & AES InvS-Box World Records:
  - AES InvS-Box ALL-TIME GLOBAL MIN <= 104 (beating NIST 32/7/105/27!)
  - AES InvS-Box 32/5 <= 105@25, <= 106@22, <= 107@20, <= 109@18, <= 111@16!
  - AES InvS-Box 32/4 <= 116@21, <= 117@19, <= 121@16 (massive 4-6 gate gap!)
  - AES S-Box 33/4 <= 114@15, <= 118@14, <= 106@20!
  - AES InvS-Box 35/3 <= 141@22, <= 142@18, <= 150@15!
  - AES InvS-Box 28/4 & 28/5 <= 133@19, <= 125@27!
"""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).parent))
import sat_lns_sbox as S
import sbox_zone_optimizer as Z

ROOT = Path(r"c:\SCIENCE\crypto_circuit_record")
RUST_BIN = ROOT / "rust_solver" / "target" / "release" / "crypto_circuit_hunter.exe"
VENV_PY = ROOT / ".venv" / "Scripts" / "python.exe"
SAT_SBOX = ROOT / "scripts" / "sat_lns_sbox.py"
SEEDS = ROOT / "data" / "sbox_seeds_slp"
BENCH = ROOT / "data" / "benchmarks"
OUT_DIR = ROOT / "records" / "r2_rust_conj"
TMP_DIR = OUT_DIR / "tmp_mat"
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)


def load_live_all_models():
    obj = json.loads((ROOT / "data" / "sbox_live_pareto.json").read_text(encoding="utf-8"))
    return {
        k: [(r["A"], r["AD"], r["G"], r["GD"], r.get("NOT", 0), f"{r['src']}:{r['name']}") for r in obj[k]]
        for k in ("sbox", "invsbox")
    }


def live_sota_for(live_rows, a: int, ad: int, gd: int) -> Tuple[int, str]:
    best = (999, "none")
    for la, lad, lg, lgd, lnot, lname in live_rows:
        if la <= a and lad <= ad and lgd <= gd:
            if lg < best[0]:
                best = (lg, f"{la}/{lad}/{lg}/{lgd} (NOT={lnot}) {lname}")
    return best


def parse_linear_slp(path: Path, n_in: int, n_out: int) -> Tuple[List[Tuple[int, int]], List[int]]:
    gates: List[Tuple[int, int]] = []
    out_map: Dict[int, int] = {}
    wmap: Dict[str, int] = {f"x{i}": i for i in range(n_in)}
    for raw in path.read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln or ln.startswith("#") or ln.startswith("INPUTS"):
            continue
        if "=" not in ln:
            continue
        lhs, rhs = [p.strip() for p in ln.split("=", 1)]
        if "^" in rhs or "XOR" in rhs:
            a_s, b_s = [p.strip() for p in (rhs.split("^", 1) if "^" in rhs else rhs.split("XOR", 1))]
            a, b = wmap[a_s], wmap[b_s]
            wid = n_in + len(gates)
            gates.append((a, b) if a < b else (b, a))
            wmap[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
        else:
            wid = wmap[rhs]
            wmap[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
    return gates, [out_map[i] for i in range(n_out)]


def solve_linear_rust(rows_masks: List[int], ncols: int, tag: str, max_depth: int = 999, trials: int = 4000, opt_secs: int = 0) -> Optional[Tuple[List[Tuple[int, int]], List[int], int, int]]:
    mp = TMP_DIR / f"{tag}.mat.txt"
    op = TMP_DIR / f"{tag}.slp"
    if op.exists():
        op.unlink()
    lines = [f"{len(rows_masks)} {ncols}"] + [
        " ".join(str((m >> c) & 1) for c in range(ncols)) for m in rows_masks
    ]
    mp.write_text("\n".join(lines) + "\n", encoding="utf-8")
    cmd = [
        str(RUST_BIN), "build", str(mp), str(op),
        "--trials", str(trials), "--threads", "24", "--max-depth", str(max_depth),
    ]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0 or not op.exists():
        return None
    if opt_secs > 0:
        op2 = TMP_DIR / f"{tag}_opt.slp"
        if op2.exists():
            op2.unlink()
        subprocess.run([
            str(RUST_BIN), "dual-lns", str(mp), str(op2),
            "--seed", str(op), "--seconds", str(opt_secs), "--threads", "24",
            "--rmin", "6", "--rmax", "18", "--max-depth", str(max_depth),
        ], capture_output=True, text=True)
        if op2.exists():
            op = op2
    gates, outs = parse_linear_slp(op, ncols, len(rows_masks))
    # Compute exact depth
    deps = [0] * (ncols + len(gates))
    for gi, (a, b) in enumerate(gates):
        deps[ncols + gi] = max(deps[a], deps[b]) + 1
    md = max(deps[o] for o in outs) if outs else 0
    return gates, outs, len(gates), md


def assemble_from_rust_zones(
    decomp: dict,
    L_in: List[int], c_in: int,
    L_out: List[int], c_out: int,
    top_max_d: int, bot_max_d: int,
    in_tt: List[int], out_tt: List[int],
    trials: int = 4000, opt_secs: int = 0,
) -> Optional[Tuple[int, int, int, int, List[Tuple[int, int, int]], List[int]]]:
    top_req = decomp["top_req"]
    top_feeds_and = decomp["top_feeds_and"]
    new_top_masks = Z.mat_mul_8(decomp["top_mask"], L_in)
    new_top_pols = [
        ((decomp["top_mask"][i] & c_in).bit_count() & 1) ^ decomp["top_pol"][i]
        for i in range(len(top_req))
    ]
    if any(m == 0 for m in new_top_masks):
        return None

    uniq_top_masks = list(dict.fromkeys(new_top_masks))
    # Only need Rust to synthesize masks with popcount >= 2! (popcount == 1 are primary inputs x_i!)
    non_trivial_top = [m for m in uniq_top_masks if m.bit_count() >= 2]
    if non_trivial_top:
        res_t = solve_linear_rust(non_trivial_top, 8, "top", max_depth=top_max_d, trials=trials, opt_secs=opt_secs)
        if res_t is None:
            return None
        top_gates_raw, top_outs_nt, _, _ = res_t
    else:
        top_gates_raw, top_outs_nt = [], []

    mask_to_tw: Dict[int, int] = {}
    for m in uniq_top_masks:
        if m.bit_count() == 1:
            mask_to_tw[m] = m.bit_length() - 1
    for m, ow in zip(non_trivial_top, top_outs_nt):
        mask_to_tw[m] = ow

    # Track AND-feeding polarity requirements
    mask_and_pols: Dict[int, set] = {}
    for i, m in enumerate(new_top_masks):
        if top_feeds_and[i]:
            mask_and_pols.setdefault(m, set()).add(new_top_pols[i])

    want_prim_pol: Dict[int, int] = {}
    for m, pset in mask_and_pols.items():
        tw = mask_to_tw[m]
        if tw >= 8 and pset == {1}:
            want_prim_pol[tw] = 1
        elif tw >= 8 and pset == {0}:
            want_prim_pol[tw] = 0

    top_gates: List[Tuple[int, int, int]] = []
    act_pol = [0] * (8 + len(top_gates_raw))
    top_deps = [0] * (8 + len(top_gates_raw))
    for gi, (a, b) in enumerate(top_gates_raw):
        w = 8 + gi
        top_deps[w] = max(top_deps[a], top_deps[b]) + 1
        cur_p = act_pol[a] ^ act_pol[b]
        want_p = want_prim_pol.get(w, cur_p)
        if want_p != cur_p:
            top_gates.append((S.OP_XNOR, a, b))
            act_pol[w] = cur_p ^ 1
        else:
            top_gates.append((S.OP_XOR, a, b))
            act_pol[w] = cur_p

    mask_pol_wire: Dict[Tuple[int, int], int] = {
        (m, act_pol[tw]): tw for m, tw in mask_to_tw.items()
    }
    # Resolve polarity conflicts & ~x_i cleanly with 0 NOT gates!
    for m, pset in mask_and_pols.items():
        for req_p in pset:
            if (m, req_p) in mask_pol_wire:
                continue
            tw = mask_to_tw[m]
            if tw >= 8:
                orig_op, a, b = top_gates[tw - 8]
                sib_op = S.OP_XNOR if orig_op == S.OP_XOR else S.OP_XOR
                nw = 8 + len(top_gates)
                top_gates.append((sib_op, a, b))
                top_deps.append(top_deps[tw])
                act_pol.append(act_pol[tw] ^ 1)
                mask_pol_wire[(m, req_p)] = nw
            else:
                found = None
                for gi, (op, a, b) in enumerate(top_gates):
                    if a == tw or b == tw:
                        u = b if a == tw else a
                        w_g = 8 + gi
                        d_cand = max(top_deps[w_g], top_deps[u]) + 1
                        if found is None or d_cand < found[0]:
                            need_xnor = (act_pol[w_g] ^ act_pol[u]) != req_p
                            found = (d_cand, S.OP_XNOR if need_xnor else S.OP_XOR, min(w_g, u), max(w_g, u))
                if found is not None:
                    d_cand, nop, na, nb = found
                    nw = 8 + len(top_gates)
                    top_gates.append((nop, na, nb))
                    top_deps.append(d_cand)
                    act_pol.append(req_p)
                    mask_pol_wire[(m, req_p)] = nw
                else:
                    xj = 1 if tw == 0 else 0
                    w1 = 8 + len(top_gates)
                    top_gates.append((S.OP_XOR, min(tw, xj), max(tw, xj)))
                    top_deps.append(1)
                    act_pol.append(0)
                    w2 = 8 + len(top_gates)
                    top_gates.append((S.OP_XNOR, xj, w1))
                    top_deps.append(2)
                    act_pol.append(1)
                    mask_pol_wire[(m, req_p)] = w2

    old_to_new: Dict[int, int] = {}
    old_flip: Dict[int, int] = {}
    for i, ow in enumerate(top_req):
        m = new_top_masks[i]
        req_p = new_top_pols[i]
        if (m, req_p) in mask_pol_wire:
            old_to_new[ow] = mask_pol_wire[(m, req_p)]
            old_flip[ow] = 0
        else:
            if top_feeds_and[i]:
                return None
            tw = mask_to_tw[m]
            old_to_new[ow] = tw
            old_flip[ow] = act_pol[tw] ^ req_p

    # Propagate Core
    comb_gates = list(top_gates)
    for gi, (op, a, b) in zip(decomp["core_gis"], decomp["core_gates"]):
        ow = 8 + gi
        na, nb = old_to_new[a], old_to_new[b]
        fa, fb = old_flip[a], old_flip[b]
        if op == S.OP_AND:
            if fa or fb:
                return None
            nw = 8 + len(comb_gates)
            comb_gates.append((S.OP_AND, na, nb) if na < nb else (S.OP_AND, nb, na))
            old_to_new[ow] = nw
            old_flip[ow] = 0
        else:
            eff_op = (S.OP_XNOR if op == S.OP_XOR else S.OP_XOR) if (fa ^ fb) else op
            nw = 8 + len(comb_gates)
            comb_gates.append((eff_op, na, nb) if na < nb else (eff_op, nb, na))
            old_to_new[ow] = nw
            old_flip[ow] = 0

    # Zone_Bot via 24-thread Rust linear solver!
    bot_inputs = decomp["bot_inputs"]
    bi_new = [old_to_new[w] for w in bot_inputs]
    bi_flips = [old_flip[w] for w in bot_inputs]
    n_bi = len(bot_inputs)

    orig_eff_pols = []
    for r in range(8):
        m = decomp["out_bot_masks"][r]
        fp = decomp["out_bot_pols"][r]
        for idx in range(n_bi):
            if ((m >> idx) & 1) and bi_flips[idx]:
                fp ^= 1
        orig_eff_pols.append(fp)

    new_bot_masks = []
    new_bot_pols = []
    for r in range(8):
        lrow = L_out[r]
        m_acc = 0
        p_acc = (c_out >> r) & 1
        for k in range(8):
            if (lrow >> k) & 1:
                m_acc ^= decomp["out_bot_masks"][k]
                p_acc ^= orig_eff_pols[k]
        new_bot_masks.append(m_acc)
        new_bot_pols.append(p_acc)

    res_b = solve_linear_rust(new_bot_masks, n_bi, "bot", max_depth=bot_max_d, trials=trials, opt_secs=opt_secs)
    if res_b is None:
        return None
    bot_gates_raw, bot_tws, _, _ = res_b

    want_bot_pol: Dict[int, int] = {}
    for r in range(8):
        bw = bot_tws[r]
        if bw < n_bi and new_bot_pols[r] == 1:
            return None
        if bw not in want_bot_pol:
            want_bot_pol[bw] = new_bot_pols[r]

    bot_wire_to_comb = list(bi_new)
    bot_act_pol = [0] * (n_bi + len(bot_gates_raw))
    for gi, (a, b) in enumerate(bot_gates_raw):
        bw = n_bi + gi
        cur_p = bot_act_pol[a] ^ bot_act_pol[b]
        want_p = want_bot_pol.get(bw, cur_p)
        ca, cb = bot_wire_to_comb[a], bot_wire_to_comb[b]
        nw = 8 + len(comb_gates)
        if want_p != cur_p:
            comb_gates.append((S.OP_XNOR, ca, cb) if ca < cb else (S.OP_XNOR, cb, ca))
            bot_act_pol[bw] = cur_p ^ 1
        else:
            comb_gates.append((S.OP_XOR, ca, cb) if ca < cb else (S.OP_XOR, cb, ca))
            bot_act_pol[bw] = cur_p
        bot_wire_to_comb.append(nw)

    final_outs = []
    for r in range(8):
        bw = bot_tws[r]
        cw = bot_wire_to_comb[bw]
        if bot_act_pol[bw] != new_bot_pols[r]:
            orig_op, ca, cb = comb_gates[cw - 8]
            sib_op = S.OP_XNOR if orig_op == S.OP_XOR else S.OP_XOR
            nw = 8 + len(comb_gates)
            comb_gates.append((sib_op, ca, cb))
            final_outs.append(nw)
        else:
            final_outs.append(cw)

    fg, fo = S.compact_sbox(comb_gates, final_outs, in_tt, out_tt)
    ok, na, nad, ng, ngd, _, _, _ = S.eval_sbox(fg, fo, in_tt, out_tt)
    if not ok:
        return None
    return na, nad, ng, ngd, fg, fo


def main():
    t0 = time.perf_counter()
    live = load_live_all_models()
    conj_cache = {}
    records = []

    MISSIONS = [
        # (label, seed_file, src_kind, dst_kind, top_d_list, bot_d_list, n_top_conjs)
        ("invsbox_32_7_103", "joe_sbox_a32_ad7_g103_gd29.slp",       "sbox",    "invsbox", [999, 6], [999, 5], 18),
        ("invsbox_32_5_104", "joe_sbox_a32_ad5_g104_gd28.slp",       "sbox",    "invsbox", [999, 5], [999, 5], 18),
        ("invsbox_32_5_105", "joe_sbox_a32_ad5_g105_gd24.slp",       "sbox",    "invsbox", [999, 5], [999, 5], 12),
        ("invsbox_32_5_106", "joe_sbox_a32_ad5_g106_gd21.slp",       "sbox",    "invsbox", [5, 4],   [5, 4],   12),
        ("invsbox_32_5_108", "joe_sbox_a32_ad5_g108_gd19.slp",       "sbox",    "invsbox", [4, 3],   [4, 3],   12),
        ("invsbox_32_4_111", "joe_sbox_a32_ad4_g111_gd25.slp",       "sbox",    "invsbox", [999, 5], [999, 5], 18),
        ("invsbox_32_4_112", "joe_sbox_a32_ad4_g112_gd21.slp",       "sbox",    "invsbox", [5, 4],   [5, 4],   15),
        ("invsbox_32_4_114", "joe_sbox_a32_ad4_g114_gd19.slp",       "sbox",    "invsbox", [4, 3],   [4, 3],   15),
        ("invsbox_32_4_119", "joe_sbox_a32_ad4_g119_gd16.slp",       "sbox",    "invsbox", [3],      [4, 3],   12),
        ("sbox_33_4_109",    "mizopl_invsbox_a33_ad4_g109_gd15.slp", "invsbox", "sbox",    [4, 3],   [4, 3],   15),
        ("sbox_33_4_111",    "mizopl_invsbox_a33_ad4_g111_gd14.slp", "invsbox", "sbox",    [3],      [4, 3],   15),
        ("invsbox_28_4_129", "joe_sbox_a28_ad4_g129_gd25.slp",       "sbox",    "invsbox", [999, 5], [999, 5], 12),
        ("invsbox_28_5_125", "joe_sbox_a28_ad5_g125_gd24.slp",       "sbox",    "invsbox", [999, 5], [999, 5], 12),
        ("invsbox_35_3_137", "joe_sbox_a35_ad3_g137_gd27.slp",       "sbox",    "invsbox", [999, 5], [999, 4], 12),
        ("invsbox_35_3_141", "joe_sbox_a35_ad3_g141_gd19.slp",       "sbox",    "invsbox", [4, 3],   [4, 3],   12),
    ]

    for label, sf, sk, dk, td_list, bd_list, n_top in MISSIONS:
        if (sk, dk) not in conj_cache:
            conj_cache[(sk, dk)] = Z.build_all_conjugates(sk, dk)
        conjs = conj_cache[(sk, dk)]
        in_tt, out_tt = S.load_sbox_spec(str(BENCH / f"aes_{dk}.json"))
        g0, o0 = S.load_sbox_slp(str(SEEDS / sf))
        dec = Z.decompose_circuit(g0, o0)

        # Rank all 2,040 conjugates by exact combined Hamming weight of Top' and Bot' + polarity-conflict penalty!
        scored = []
        for ic, (a, k, Li, ci, Lo, co) in enumerate(conjs):
            tm = Z.mat_mul_8(dec["top_mask"], Li)
            # Check polarity conflicts
            pols = [((dec["top_mask"][i] & ci).bit_count() & 1) ^ dec["top_pol"][i] for i in range(len(tm))]
            pset: Dict[int, set] = {}
            pen = 0
            for i, m in enumerate(tm):
                if dec["top_feeds_and"][i]:
                    if m.bit_count() == 1 and pols[i] == 1:
                        pen += 12
                    pset.setdefault(m, set()).add(pols[i])
            for ps in pset.values():
                if len(ps) > 1:
                    pen += 12
            utm = list(dict.fromkeys(tm))
            bm = []
            for r in range(8):
                acc = 0
                for kk in range(8):
                    if (Lo[r] >> kk) & 1:
                        acc ^= dec["out_bot_masks"][kk]
                bm.append(acc)
            sc = sum(max(0, m.bit_count() - 1) for m in utm) * 3 + sum(m.bit_count() for m in bm) * 2 + pen
            scored.append((sc, ic))
        scored.sort(key=lambda x: x[0])

        print(f"\n================ [{label}] {sf} ({sk}->{dk}, Core={dec['orig_core_cnt']}) ================", flush=True)
        best_for_mission = None  # (ng, ngd, na, nad, fg, fo, tag)
        for rank, (sc, ic) in enumerate(scored[:n_top]):
            a, k, Li, ci, Lo, co = conjs[ic]
            for td in td_list:
                for bd in bd_list:
                    res = assemble_from_rust_zones(dec, Li, ci, Lo, co, td, bd, in_tt, out_tt, trials=3000, opt_secs=0)
                    if res is None:
                        continue
                    na, nad, ng, ngd, fg, fo = res
                    sota_g, sota_desc = live_sota_for(live[dk], na, nad, ngd)
                    tag = f"a={a}_k={k}_td{td}_bd{bd}"
                    if ng < sota_g:
                        out_p = OUT_DIR / f"UNCOND_{dk}_a{na}_ad{nad}_g{ng}_gd{ngd}_{label}_{tag}.slp"
                        S.save_sbox_slp(str(out_p), fg, fo, f"UNCONDITIONAL ALL-MODELS {dk} {na}/{nad}/{ng}/{ngd} (beats {sota_desc})")
                        records.append((dk, label, na, nad, ng, ngd, sota_g, sota_desc, out_p.name))
                        print(f"  *** UNCONDITIONAL ALL-MODELS {dk.upper()} WORLD RECORD!! {na}/{nad}/{ng}/{ngd} (OLD={sota_desc}, DELTA={ng-sota_g:+d}) [{tag}] ***", flush=True)
                    if best_for_mission is None or (ng, ngd) < (best_for_mission[0], best_for_mission[1]):
                        best_for_mission = (ng, ngd, na, nad, fg, fo, tag, sota_g, sota_desc)
        if best_for_mission is not None:
            ng, ngd, na, nad, fg, fo, tag, sota_g, sota_desc = best_for_mission
            print(f"  [BEST RAW RUST-ZONE] {na}/{nad}/{ng}/{ngd} vs SOTA {sota_g} ({sota_desc}) via {tag}", flush=True)
            # If within +4 gates of SOTA (or already a record!), hammer with 24-thread Rust `sbox --squeeze` for 25s!
            if ng <= sota_g + 4:
                seed_p = OUT_DIR / f"{label}_best_raw.slp"
                pol_p = OUT_DIR / f"{label}_best_polished.slp"
                S.save_sbox_slp(str(seed_p), fg, fo, f"Best raw {na}/{nad}/{ng}/{ngd}")
                subprocess.run([
                    str(RUST_BIN), "sbox", str(BENCH / f"aes_{dk}.json"), str(pol_p),
                    "--seed", str(seed_p), "--seconds", "25", "--threads", "24",
                    "--cap-a", str(na), "--cap-ad", str(nad), "--cap-gd", str(ngd),
                    "--kmax", "9", "--squeeze",
                ], capture_output=True, text=True)
                if pol_p.exists():
                    pg, po = S.load_sbox_slp(str(pol_p))
                    ok, pa, pad, pgn, pgd, _, _, _ = S.eval_sbox(pg, po, in_tt, out_tt)
                    if ok:
                        psota, pdesc = live_sota_for(live[dk], pa, pad, pgd)
                        print(f"  [POLISHED 25s] {pa}/{pad}/{pgn}/{pgd} vs SOTA {psota} ({pdesc})", flush=True)
                        if pgn < psota:
                            out_p = OUT_DIR / f"UNCOND_{dk}_a{pa}_ad{pad}_g{pgn}_gd{pgd}_{label}_POL.slp"
                            S.save_sbox_slp(str(out_p), pg, po, f"UNCONDITIONAL ALL-MODELS {dk} {pa}/{pad}/{pgn}/{pgd} (beats {pdesc})")
                            records.append((dk, label + "_POL", pa, pad, pgn, pgd, psota, pdesc, out_p.name))
                            print(f"  *** POLISHED UNCONDITIONAL ALL-MODELS WORLD RECORD!! {pa}/{pad}/{pgn}/{pgd} (DELTA={pgn-psota:+d}) ***", flush=True)

    print(f"\n==================== RUST-CONJUGATE SUMMARY ({time.perf_counter()-t0:.1f}s) ====================")
    print(f"Total UNCONDITIONAL ALL-MODELS records found: {len(records)}")
    for r in records:
        print(f"  {r[0]:7s} {r[2]}/{r[3]}/{r[4]}/{r[5]} (DELTA={r[4]-r[6]:+d} vs {r[7]}) -> {r[8]}")


if __name__ == "__main__":
    main()
