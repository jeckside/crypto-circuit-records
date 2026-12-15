"""Controlled Equal-Budget A/B Ablation: G45 (Joint 256-Bit ODC Wire Fusion + Nonlinear R(u1)∩R(u2)
FO1 k-for-1 Collision Engine + Direct 0-Gate ODC Merge) vs G39-C baseline (no G45 operators) on 5
mature world-record 8-bit S-boxes at EQUAL wall/CPU budget (25s per seed, same RNG seed).

Saves exact JSON ablation evidence to `bench/ab_g45/ab_g45_vs_g39c.json` and auto-saves any new
triple-verified world records discovered!
"""
from __future__ import annotations

import json
import random
import time
from pathlib import Path
from typing import List, Tuple

from circuit_core import LAB_ROOT
from g39_sbox_global_odc_hoist import pass_global_associative_hoist, pass_odc_pair_collapse
from g39c_alltier_odc_hoist import pass_odc_and_killer
from g45_sbox_joint_odc_fusion import (
    pass_joint_odc_fusion,
    pass_odc_0gate_merge,
    pass_odc_and_input_shrink,
    pass_sbox_global_fo1_collide,
)
from g5_hyper_conjugate import derive_camellia_rotations_verified, save_verified_sbox_record
from g5_iso_massacre import is_dominated
from g9_all2all_cross_conjugate import load_full_current_frontier
from sbox_core import compact_sbox, load_sbox_circuit, load_sbox_table, verify_sbox


def run_arm(tbl, cg, co, max_ad: int, secs: float, use_g45: bool, seed_rng: int) -> Tuple[dict, dict, list, list]:
    rng = random.Random(seed_rng)
    cur_g, cur_o = list(cg), list(co)
    _, cur_m = verify_sbox(tbl, cur_g, cur_o)
    best_g, best_o, best_m = cur_g, cur_o, cur_m
    st = {"iters": 0, "g45_m0": 0, "g45_andin": 0, "g45_jfuse": 0, "g45_col": 0, "g39_wins": 0, "tunnels": 0}
    t0 = time.perf_counter()
    c0 = time.process_time()
    while time.perf_counter() - t0 < secs:
        st["iters"] += 1
        r = None
        if use_g45:
            r = pass_odc_0gate_merge(tbl, cur_g, cur_o, max_ad)
            if r is not None:
                st["g45_m0"] += 1
            if r is None:
                r = pass_odc_and_input_shrink(tbl, cur_g, cur_o, max_ad)
                if r is not None:
                    st["g45_andin"] += 1
            if r is None:
                r = pass_joint_odc_fusion(tbl, cur_g, cur_o, max_ad, max_pairs_check=260, rng=rng)
                if r is not None:
                    st["g45_jfuse"] += 1
            if r is None:
                r = pass_sbox_global_fo1_collide(tbl, cur_g, cur_o, max_ad, rng=rng)
                if r is not None:
                    st["g45_col"] += 1
        if r is None:
            r = pass_odc_and_killer(tbl, cur_g, cur_o, max_ad)
            if r is None:
                r = pass_odc_pair_collapse(tbl, cur_g, cur_o, max_ad, allow_equal_tunnel=False, rng=rng)
            if r is None:
                r = pass_global_associative_hoist(tbl, cur_g, cur_o, max_ad, allow_equal_hoist=False, rng=rng)
            if r is not None:
                st["g39_wins"] += 1

        if r is not None:
            cur_g, cur_o, _ = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue

        rt = (
            pass_odc_pair_collapse(tbl, cur_g, cur_o, max_ad, allow_equal_tunnel=True, rng=rng)
            if rng.random() < 0.6
            else pass_global_associative_hoist(tbl, cur_g, cur_o, max_ad, allow_equal_hoist=True, rng=rng)
        )
        if rt is not None:
            cur_g, cur_o, _ = rt
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            st["tunnels"] += 1
        else:
            break
    st["wall_s"] = round(time.perf_counter() - t0, 2)
    st["cpu_s"] = round(time.process_time() - c0, 2)
    return best_m, st, best_g, best_o


def pick_seed(sn: str, pred) -> Path:
    rdir = LAB_ROOT / "records" / "sbox" / sn
    tbl = load_sbox_table(sn)
    cands = []
    for cp in sorted(rdir.glob("*.circ.txt")):
        cg, co = load_sbox_circuit(cp)
        ok, m = verify_sbox(tbl, cg, co)
        if ok and m["NOT"] == 0 and pred(m):
            cands.append((m["G"], m["GD"], cp))
    cands.sort()
    return cands[0][2]


def main() -> None:
    out_dir = LAB_ROOT / "bench" / "ab_g45"
    out_dir.mkdir(parents=True, exist_ok=True)
    live_frontiers = load_full_current_frontier()
    saved_all: List[dict] = []

    cases = [
        ("camellia_ad3", "camellia-s1", lambda m: m["AD"] == 3 and m["A"] == 35),
        ("camellia_28and", "camellia-s1", lambda m: m["A"] == 28),
        ("sm4_28and", "sm4-sbox", lambda m: m["A"] == 28),
        ("aria_s2_ad3", "aria-s2", lambda m: m["AD"] == 3 and m["A"] == 35),
        ("whirlpool_26and", "whirlpool-sbox", lambda m: m["A"] == 26),
    ]

    results = []
    w45 = w39 = ties = 0
    for cid, sn, pred in cases:
        tbl = load_sbox_table(sn)
        sp = pick_seed(sn, pred)
        cg, co = compact_sbox(tbl, *load_sbox_circuit(sp))
        _, m0 = verify_sbox(tbl, cg, co)
        m39, s39, g39, o39 = run_arm(tbl, cg, co, m0["AD"], 25.0, False, 4501)
        m45, s45, g45, o45 = run_arm(tbl, cg, co, m0["AD"], 25.0, True, 4501)

        k39 = (m39["A"], m39["G"], m39["GD"])
        k45 = (m45["A"], m45["G"], m45["GD"])
        if k45 < k39:
            w45 += 1; tag = "G45 WIN"
        elif k39 < k45:
            w39 += 1; tag = "G39 WIN"
        else:
            ties += 1; tag = "TIE"

        for arm_lbl, mg, gg, oo in [("G39", m39, g39, o39), ("G45", m45, g45, o45)]:
            pt = (mg["A"], mg["AD"], mg["G"], mg["GD"])
            if not is_dominated(pt, live_frontiers.get(sn, [])):
                rec = save_verified_sbox_record(sn, tbl, gg, oo, mg, f"AB-{arm_lbl}-{cid}")
                if rec:
                    live_frontiers.setdefault(sn, []).append(pt)
                    saved_all.append(rec)
                    if sn == "camellia-s1":
                        derive_camellia_rotations_verified(gg, oo, live_frontiers, saved_all)

        print(
            f"[{cid:16s}] start={m0['A']}/{m0['AD']}/{m0['G']}/{m0['GD']} | "
            f"G39={m39['A']}/{m39['G']}/{m39['GD']} ({s39['cpu_s']:.1f}cpu) | "
            f"G45={m45['A']}/{m45['G']}/{m45['GD']} ({s45['cpu_s']:.1f}cpu, col={s45['g45_col']}, m0={s45['g45_m0']}, jfuse={s45['g45_jfuse']}) -> {tag}",
            flush=True,
        )
        results.append({
            "case": cid, "sbox": sn, "seed": sp.name, "start": m0,
            "g39": {"m": m39, "stats": s39}, "g45": {"m": m45, "stats": s45}, "verdict": tag,
        })

    summary = {"wins_g45": w45, "wins_g39": w39, "ties": ties, "results": results}
    (out_dir / "ab_g45_vs_g39c.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== A/B SUMMARY (G45 Joint-ODC + FO1-Collide vs G39-C): {w45}W - {w39}L - {ties}T ===", flush=True)


if __name__ == "__main__":
    main()
