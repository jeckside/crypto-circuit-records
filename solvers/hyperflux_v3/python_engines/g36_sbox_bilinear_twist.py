"""G36: BoolHyperFlux Exact Bilinear Star-Twist & Polarity-Flip Nonlinear Re-Basing Engine
(`g36_sbox_bilinear_twist.py`).

100% general (zero cipher hardcoding!) algebraic re-basing over arbitrary 8-bit S-box DAGs
({AND, XOR, XNOR}, #NOT = 0, 256/256):
  Family 1 (Shared-Factor AND-Star GL(2, F_2) Twist):
      g1 = u & v1, g2 = u & v2   ==>   g1' = u & (v1 ^ v2),  g1 = g1' ^ g2
      Preserves EXACT #AND count while simultaneously transforming BOTH upstream (Zone A/B)
      and downstream (Zone B/C) linear matrices!
  Family 2 (Exact Bilinear Polarity-Absorption Twist):
      g = u & v   ==>   g' = (~u) & v = g ^ v  (flips XOR <-> XNOR for zero #NOT cost!),
      injecting linear cancel terms directly into downstream linear zones!

Screening & Exact Downstream Synthesis:
  1) Screens ALL topologically valid twists in milliseconds via exact 256-bit truth tables
     and dead-gate compaction (`compact_sbox`);
  2) Runs G23 Complete 255-Universe Exact Dual-Zone CP-SAT (`minG` + `tight`) on the top twists;
  3) Runs HyperFlux Zone-Splice + G5-B Multi-Zone Affine CP-SAT (2 rounds, extra_cols=160)
     + G9-H ODC-v2 Multi-Gate SAT polish (`gates` + `depth`);
  4) 100% Zero-Trust triple-verified + automatic Camellia rotation propagation!
"""
from __future__ import annotations

import os
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from circuit_core import LAB_ROOT, V9_REPO, recommended_threads
from g23_exact_255_sbox_zone_cpsat import optimize_sbox_exact_255_zones
from g5_hyper_conjugate import (
    derive_camellia_rotations_verified,
    save_verified_sbox_record,
    splice_hyperflux_top_bottom,
)
from g5_iso_massacre import is_dominated
from g38_multizone_v2 import optimize_multizone_v2_cpsat
from g9_all2all_cross_conjugate import load_full_current_frontier
from g9_multiand_odc_sat import run_odc_v2_polish
from sbox_core import (
    MASK256,
    OP_AND,
    OP_XNOR,
    OP_XOR,
    compact_sbox,
    load_sbox_circuit,
    load_sbox_table,
    verify_sbox,
    write_sbox_slp,
)


def eval_wire_tts(gates: Sequence[Tuple[int, int, int]]) -> List[int]:
    """Compute exact 256-bit truth tables for all 8 inputs (msb0: x0=bit7..x7=bit0) + G gates."""
    tts: List[int] = [0] * (8 + len(gates))
    for i in range(8):
        shift = 7 - i
        m = 0
        for x in range(256):
            if (x >> shift) & 1:
                m |= 1 << x
        tts[i] = m
    for idx, (op, a, b) in enumerate(gates):
        ta, tb = tts[a], tts[b]
        if op == OP_AND:
            tts[8 + idx] = ta & tb
        elif op == OP_XOR:
            tts[8 + idx] = ta ^ tb
        elif op == OP_XNOR:
            tts[8 + idx] = (ta ^ tb) ^ MASK256
        else:
            raise ValueError(f"Unsupported op {op}")
    return tts


def descendants_map(n_in: int, gates: Sequence[Tuple[int, int, int]]) -> List[Set[int]]:
    n_tot = n_in + len(gates)
    kids: List[List[int]] = [[] for _ in range(n_tot)]
    for gi, (_, a, b) in enumerate(gates):
        w = n_in + gi
        kids[a].append(w)
        kids[b].append(w)
    desc: List[Set[int]] = [set() for _ in range(n_tot)]
    for w in range(n_tot - 1, -1, -1):
        d = desc[w]
        for k in kids[w]:
            d.add(k)
            d.update(desc[k])
    return desc


def _topo_compact_verify(
    tbl: Sequence[int],
    n_in: int,
    defs: Dict[int, Tuple[int, int, int]],
    raw_outs: Sequence[int],
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    state: Dict[int, int] = {}
    order: List[int] = []

    def dfs(nid: int) -> bool:
        if nid < n_in:
            return True
        st = state.get(nid, 0)
        if st == 2:
            return True
        if st == 1:
            return False
        state[nid] = 1
        _, a, b = defs[nid]
        if not dfs(a) or not dfs(b):
            return False
        state[nid] = 2
        order.append(nid)
        return True

    for o in raw_outs:
        if not dfs(o):
            return None

    remap: Dict[int, int] = {i: i for i in range(n_in)}
    new_gates: List[Tuple[int, int, int]] = []
    for nid in order:
        op, a, b = defs[nid]
        ra, rb = remap[a], remap[b]
        remap[nid] = n_in + len(new_gates)
        new_gates.append((op, ra, rb))
    new_outs = [remap[o] for o in raw_outs]

    cg, co = compact_sbox(tbl, new_gates, new_outs)
    ok, m = verify_sbox(tbl, cg, co)
    if not ok or m["NOT"] != 0:
        return None
    return cg, co


def apply_star_twist(
    tbl: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    g1_w: int,
    g2_w: int,
    u_w: int,
    v1_w: int,
    v2_w: int,
    desc: Sequence[Set[int]],
    tts: Sequence[int],
    tt_to_wire: Dict[int, int],
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    """Exact #AND-preserving Shared-Factor AND-Star GL(2, F_2) Twist:
         g1 = u & v1, g2 = u & v2  ==>  g1' = u & (v1 ^ v2),  g1 = g1' ^ g2
       (or if ~(v1 ^ v2) already exists earlier: g1' = u & (~(v1 ^ v2)), g1 = g1' ^ g2 ^ u).
    """
    n_in = 8
    if g1_w == g2_w or g2_w in desc[g1_w] or v2_w in desc[g1_w] or u_w in desc[g1_w]:
        return None

    tv = tts[v1_w] ^ tts[v2_w]
    if tv == 0 or tv == MASK256:
        return None

    existing_v = tt_to_wire.get(tv)
    neg_v = False
    if existing_v is not None and (existing_v == g1_w or existing_v in desc[g1_w]):
        existing_v = None
    if existing_v is None:
        ev_n = tt_to_wire.get(tv ^ MASK256)
        if ev_n is not None and ev_n != g1_w and ev_n not in desc[g1_w]:
            existing_v = ev_n
            neg_v = True

    defs: Dict[int, Tuple[int, int, int]] = {n_in + gi: gates[gi] for gi in range(len(gates))}
    next_id = n_in + len(gates)

    if existing_v is not None:
        v_node = existing_v
    else:
        v_node = next_id
        next_id += 1
        defs[v_node] = (OP_XOR, v1_w, v2_w)

    defs[g1_w] = (OP_AND, u_w, v_node)

    skip_rewire: Set[int] = {g1_w}
    if not neg_v:
        g1_rec = next_id
        next_id += 1
        defs[g1_rec] = (OP_XOR, g1_w, g2_w)
        skip_rewire.add(g1_rec)
    else:
        tmp_id = next_id
        next_id += 1
        defs[tmp_id] = (OP_XOR, g1_w, g2_w)
        g1_rec = next_id
        next_id += 1
        defs[g1_rec] = (OP_XOR, tmp_id, u_w)
        skip_rewire.add(tmp_id)
        skip_rewire.add(g1_rec)

    for nid in list(defs.keys()):
        if nid in skip_rewire:
            continue
        op, a, b = defs[nid]
        na = g1_rec if a == g1_w else a
        nb = g1_rec if b == g1_w else b
        if na != a or nb != b:
            defs[nid] = (op, na, nb)
    new_outs_raw = [g1_rec if o == g1_w else o for o in outs]
    return _topo_compact_verify(tbl, n_in, defs, new_outs_raw)


def apply_polarity_twist(
    tbl: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    g_w: int,
    side: int,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    """Exact Bilinear Polarity-Absorption Flip (#NOT = 0):
       g = u & v  ==>  g' = (~u) & v = g ^ v  ==>  g = g' ^ v (flips XOR <-> XNOR on u).
    """
    n_in = 8
    op, a, b = gates[g_w - n_in]
    if op != OP_AND:
        return None
    u_w, v_w = (a, b) if side == 0 else (b, a)
    if u_w < n_in:
        return None
    u_op, ua, ub = gates[u_w - n_in]
    if u_op not in (OP_XOR, OP_XNOR):
        return None
    flip_op = OP_XNOR if u_op == OP_XOR else OP_XOR

    defs: Dict[int, Tuple[int, int, int]] = {n_in + gi: gates[gi] for gi in range(len(gates))}
    next_id = n_in + len(gates)

    u_neg = next_id
    next_id += 1
    defs[u_neg] = (flip_op, ua, ub)

    defs[g_w] = (OP_AND, u_neg, v_w) if side == 0 else (OP_AND, v_w, u_neg)

    g_rec = next_id
    next_id += 1
    defs[g_rec] = (OP_XOR, g_w, v_w)

    for nid in list(defs.keys()):
        if nid in (g_w, g_rec):
            continue
        gop, ga, gb = defs[nid]
        na = g_rec if ga == g_w else ga
        nb = g_rec if gb == g_w else gb
        if na != ga or nb != gb:
            defs[nid] = (gop, na, nb)
    new_outs_raw = [g_rec if o == g_w else o for o in outs]
    return _topo_compact_verify(tbl, n_in, defs, new_outs_raw)


def generate_bilinear_twists(
    tbl: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_twists: int = 20,
) -> List[Tuple[str, List[Tuple[int, int, int]], List[int], dict]]:
    """Enumerate all exact #AND-preserving Star-Twists and Polarity-Flips, rank by compacted (A, G, AD, GD)."""
    n_in = 8
    ok0, m0 = verify_sbox(tbl, gates, outs)
    if not ok0:
        return []
    base_A = m0["A"]
    base_G = m0["G"]
    tts = eval_wire_tts(gates)
    desc = descendants_map(n_in, gates)
    tt_to_wire: Dict[int, int] = {}
    for w, t in enumerate(tts):
        if t not in tt_to_wire:
            tt_to_wire[t] = w

    and_wires = [n_in + gi for gi, (op, _, _) in enumerate(gates) if op == OP_AND]
    by_factor: Dict[int, List[Tuple[int, int, int]]] = defaultdict(list)
    for gw in and_wires:
        _, a, b = gates[gw - n_in]
        by_factor[tts[a]].append((gw, a, b))
        if tts[b] != tts[a]:
            by_factor[tts[b]].append((gw, b, a))

    cands: List[Tuple[Tuple[int, int, int, int], str, List[Tuple[int, int, int]], List[int], dict]] = []
    seen_sig: Set[Tuple[int, ...]] = set()
    base_sig = tuple(sorted(tts[w] for w in and_wires))
    seen_sig.add(base_sig)

    # 1) Shared-Factor AND-Star GL(2, F_2) Twists
    for f_tt, lst in by_factor.items():
        if len(lst) < 2:
            continue
        for i in range(len(lst)):
            g1, u1, v1 = lst[i]
            for j in range(len(lst)):
                if i == j:
                    continue
                g2, u2, v2 = lst[j]
                res = apply_star_twist(tbl, gates, outs, g1, g2, u1, v1, v2, desc, tts, tt_to_wire)
                if res is None:
                    continue
                cg, co = res
                ok, m = verify_sbox(tbl, cg, co)
                if not ok or m["NOT"] != 0 or m["A"] > base_A or m["G"] > base_G + 6:
                    continue
                ntts = eval_wire_tts(cg)
                sig = tuple(sorted(ntts[n_in + gi] for gi, (op, _, _) in enumerate(cg) if op == OP_AND))
                if sig in seen_sig:
                    continue
                seen_sig.add(sig)
                cands.append(((m["A"], m["G"], m["AD"], m["GD"]), f"star_{g1}_{g2}", cg, co, m))

    # 2) Exact Bilinear Polarity-Absorption Flips
    for gw in and_wires:
        for side in (0, 1):
            res = apply_polarity_twist(tbl, gates, outs, gw, side)
            if res is None:
                continue
            cg, co = res
            ok, m = verify_sbox(tbl, cg, co)
            if not ok or m["NOT"] != 0 or m["A"] > base_A or m["G"] > base_G + 4:
                continue
            ntts = eval_wire_tts(cg)
            sig = tuple(sorted(ntts[n_in + gi] for gi, (op, _, _) in enumerate(cg) if op == OP_AND))
            if sig in seen_sig:
                continue
            seen_sig.add(sig)
            cands.append(((m["A"], m["G"], m["AD"], m["GD"]), f"pol_{gw}_s{side}", cg, co, m))

    stars = sorted([x for x in cands if x[1].startswith("star_")], key=lambda x: x[0])
    pols = sorted([x for x in cands if x[1].startswith("pol_")], key=lambda x: x[0])
    merged = []
    si = pi = 0
    while len(merged) < max_twists and (si < len(stars) or pi < len(pols)):
        if si < len(stars):
            merged.append(stars[si]); si += 1
        if len(merged) < max_twists and pi < len(pols):
            merged.append(pols[pi]); pi += 1
    return [(tag, cg, co, m) for _, tag, cg, co, m in merged]


def run_g36_on_sbox(sbox_name: str, top_twists: int = 10, g23_sec: float = 10.0, g9h_sec: float = 26.0) -> int:
    tbl = load_sbox_table(sbox_name)
    front_pts = list(load_full_current_frontier().get(sbox_name, []))
    tmp_p = LAB_ROOT / "bench" / f"_tmp_g36_{sbox_name}_{os.getpid()}.slp"

    seed_files: List[Tuple[Tuple[int, int, int, int], Path]] = []
    for base in (LAB_ROOT / "records" / "sbox" / sbox_name, V9_REPO / "circuits" / sbox_name):
        if not base.exists():
            continue
        for cp in sorted(base.glob("*.circ.txt")):
            try:
                cg, co = load_sbox_circuit(cp)
                ok, m = verify_sbox(tbl, cg, co)
                if ok and m["NOT"] == 0:
                    seed_files.append(((m["A"], m["G"], m["AD"], m["GD"]), cp))
            except Exception:
                pass

    seed_files.sort(key=lambda x: (x[0][1], x[0][0], x[0][2], x[0][3]))
    picked: List[Path] = []
    seen_tier: Set[Tuple[int, int]] = set()
    for (a, g, ad, gd), cp in seed_files:
        tier = (a, ad)
        if tier not in seen_tier or len(picked) < 3:
            if cp not in picked:
                picked.append(cp)
                seen_tier.add(tier)
        if len(picked) >= 5:
            break

    print(
        f"\n================ G36 BILINEAR TWIST ENGINE [{sbox_name}] seeds={len(picked)} frontier={len(front_pts)} ================",
        flush=True,
    )

    wins = 0
    for sp in picked:
        cg0, co0 = load_sbox_circuit(sp)
        cg0, co0 = compact_sbox(tbl, cg0, co0)
        ok0, m0 = verify_sbox(tbl, cg0, co0)
        if not ok0:
            continue
        print(f"  [SEED] {sp.name}: {m0['A']}/{m0['AD']}/{m0['G']}/{m0['GD']}", flush=True)

        twists = generate_bilinear_twists(tbl, cg0, co0, max_twists=top_twists)
        print(
            f"    generated {len(twists)} distinct #AND-preserving bilinear twists "
            f"(best raw={twists[0][3]['G']}@{twists[0][3]['GD']})" if twists else "    0 twists",
            flush=True,
        )

        thr, _ = recommended_threads(max_busy=3, max_idle=6)
        w_cp = max(2, min(thr, 6))

        for idx, (tag, tg, to, tm) in enumerate(twists):
            cur_g, cur_o, cur_m = tg, to, tm

            def try_save(g_c, o_c, m_c, mtag: str) -> bool:
                nonlocal wins
                pt = (m_c["A"], m_c["AD"], m_c["G"], m_c["GD"])
                if is_dominated(pt, front_pts):
                    return False
                rec = save_verified_sbox_record(sbox_name, tbl, g_c, o_c, m_c, mtag)
                if rec:
                    wins += 1
                    front_pts.append(pt)
                    if sbox_name == "camellia-s1":
                        all_f = load_full_current_frontier()
                        derive_camellia_rotations_verified(g_c, o_c, all_f, [])
                    return True
                return False

            try_save(cur_g, cur_o, cur_m, f"G36-TwistRaw-{tag}")

            # Stage 1: G23 Complete 255-Universe Exact Dual-Zone CP-SAT (`minG` + `tight`)
            for zmode in ("minG", "tight"):
                try:
                    zg, zo, _ = optimize_sbox_exact_255_zones(
                        sbox_name, tbl, cur_g, cur_o, mode=zmode, time_limit_s=g23_sec, workers=w_cp
                    )
                    okz, mz = verify_sbox(tbl, zg, zo)
                    if okz and mz["NOT"] == 0:
                        try_save(zg, zo, mz, f"G36-255-{tag}-{zmode}")
                        if (mz["A"], mz["G"], mz["AD"], mz["GD"]) < (cur_m["A"], cur_m["G"], cur_m["AD"], cur_m["GD"]):
                            cur_g, cur_o, cur_m = zg, zo, mz
                except Exception as e:
                    print(f"    [G23 warn {tag}] {e}", flush=True)

            # Stage 2: HyperFlux zone splice + G5-B Multi-Zone Affine CP-SAT (for circuits within +4 of seed!)
            if cur_m["G"] <= m0["G"] + 4 and cur_m["G"] <= 180:
                try:
                    write_sbox_slp(tmp_p, cur_g, cur_o, "g36_mz_in")
                    _, _, hf_ex = splice_hyperflux_top_bottom(
                        tbl, cur_g, cur_o, hf_top_sec=0.8, hf_bot_sec=1.2, bot_cap=max(6, cur_m["GD"] // 3)
                    )
                    for cap_gd_try in sorted({max(12, cur_m["GD"] - 1), cur_m["GD"], cur_m["GD"] + 2}):
                        g2, o2, m2 = optimize_multizone_v2_cpsat(
                            sbox_name, tmp_p,
                            cap_gd=cap_gd_try, cap_ad=cur_m["AD"],
                            rounds=2, master_seconds=14.0, workers=w_cp,
                            extra_cols_per_round=80, extra_init_masks=hf_ex,
                        )
                        try_save(g2, o2, m2, f"G36-MZ2-{tag}")
                        if (m2["A"], m2["G"], m2["AD"], m2["GD"]) < (cur_m["A"], cur_m["G"], cur_m["AD"], cur_m["GD"]):
                            cur_g, cur_o, cur_m = g2, o2, m2
                except Exception as e:
                    print(f"    [G5B warn {tag}] {e}", flush=True)

            # Stage 3: G9-H ODC-v2 Multi-Gate SAT polish (on any twisted circuit within +2 of seed!)
            if cur_m["G"] <= m0["G"] + 2:
                try:
                    write_sbox_slp(tmp_p, cur_g, cur_o, "g36_odc_in")
                    for omode in ("gates", "depth"):
                        og, oo, om = run_odc_v2_polish(
                            sbox_name, tmp_p, seconds=g9h_sec, mode=omode, save_records=True,
                        )
                        try_save(og, oo, om, f"G36-ODC-{tag}-{omode}")
                        if (om["A"], om["G"], om["AD"], om["GD"]) < (cur_m["A"], cur_m["G"], cur_m["AD"], cur_m["GD"]):
                            cur_g, cur_o, cur_m = og, oo, om
                except Exception as e:
                    print(f"    [G9H warn {tag}] {e}", flush=True)

            print(
                f"    [twist {idx+1:02d}/{len(twists)} {tag:14s}] raw={tm['G']}@{tm['GD']} -> post={cur_m['A']}/{cur_m['AD']}/{cur_m['G']}/{cur_m['GD']}",
                flush=True,
            )

    try:
        if tmp_p.exists():
            tmp_p.unlink()
    except Exception:
        pass
    return wins


def main() -> None:
    if os.name == "nt":
        try:
            import ctypes
            ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00004000)
        except Exception:
            pass

    targets = sys.argv[1:] if len(sys.argv) > 1 else [
        "clefia-s1",
        "sm4-sbox",
        "aes-sbox",
        "aes-invsbox",
        "aria-s2",
        "aria-s2inv",
        "camellia-s1",
        "kuznyechik-pi",
        "whirlpool-sbox",
    ]
    total = 0
    for sb in targets:
        w = run_g36_on_sbox(sb, top_twists=10, g23_sec=10.0, g9h_sec=26.0)
        total += w
        print(f"[G36 PROGRESS] {sb}: +{w} new records (cum={total})", flush=True)
    print(f"\n=== G36 BILINEAR TWIST ENGINE COMPLETE: {total} NEW TRIPLE-VERIFIED S-BOX RECORDS ===", flush=True)


if __name__ == "__main__":
    main()
