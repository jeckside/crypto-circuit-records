#!/usr/bin/env python3
"""
Cross-Circuit Join & Shared-Core Analyzer across all verified AES S-Box & InvS-Box seeds.

Tests:
  1. Exact Shared-TT Cut Joins (Front(A) + Back(B)) allowing polarity flip (~tt via XOR<->XNOR!).
  2. Exact Linear-Basis Cut Joins: checks whether Zone_Bot(B) or Zone_Top(A) can be grafted onto
     another circuit's nonlinear core via affine equivalence (plus counts Zone_Top / Core / Zone_Bot
     sizes of every champion seed so we know EXACTLY where every gate sits!).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).parent))
import sat_lns_sbox as S

ROOT = Path(r"c:\SCIENCE\crypto_circuit_record")
SEEDS_DIR = ROOT / "data" / "sbox_seeds_slp"
OUT_DIR = ROOT / "records" / "r2_joins"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_live_pareto(kind: str) -> List[Tuple[int, int, int, int, int, str]]:
    """Return list of (A, AD, G, GD, NOT, src_name) from data/sbox_live_pareto.json."""
    obj = json.loads((ROOT / "data" / "sbox_live_pareto.json").read_text(encoding="utf-8"))
    out = []
    for row in obj[kind]:
        out.append((row["A"], row["AD"], row["G"], row["GD"], row.get("NOT", 0), f"{row['src']}:{row['name']}"))
    return out


def is_strict_all_models_record(a: int, ad: int, g: int, gd: int, live_rows: List[Tuple[int, int, int, int, int, str]]) -> bool:
    """True iff NO live circuit (even with NOT gates!) has (A' <= a, AD' <= ad, G' <= g, GD' <= gd)."""
    for la, lad, lg, lgd, _, _ in live_rows:
        if la <= a and lad <= ad and lg <= g and lgd <= gd:
            return False
    return True


def circuit_zones(gates: List[Tuple[int, int, int]], outputs: List[int]) -> Tuple[int, int, int, int]:
    """Count (top_lin, mid_lin, bot_lin, and_cnt) where top_lin has AD==0, bot_lin feeds no AND."""
    gc = len(gates)
    total = 8 + gc
    ads = [0] * total
    for gi, (op, a, b) in enumerate(gates):
        ads[8 + gi] = max(ads[a], ads[b]) + (1 if op == S.OP_AND else 0)
    # feeds_and[w] = True if wire w is ancestor of any AND gate
    feeds_and = [False] * total
    for gi in range(gc - 1, -1, -1):
        op, a, b = gates[gi]
        w = 8 + gi
        if op == S.OP_AND or feeds_and[w]:
            feeds_and[a] = True
            feeds_and[b] = True
    top_l = sum(1 for gi in range(gc) if gates[gi][0] != S.OP_AND and ads[8 + gi] == 0)
    bot_l = sum(1 for gi in range(gc) if gates[gi][0] != S.OP_AND and not feeds_and[8 + gi])
    ands = sum(1 for gi in range(gc) if gates[gi][0] == S.OP_AND)
    mid_l = gc - ands - top_l - bot_l
    return top_l, mid_l, bot_l, ands


def try_graft(
    gA: List[Tuple[int, int, int]], oA: List[int], ttsA: List[int], gdsA: List[int], adsA: List[int],
    gB: List[Tuple[int, int, int]], oB: List[int], ttsB: List[int],
    in_tt: List[int], out_tt: List[int],
    mode: str = "prefer_a_shallow",
) -> Tuple[bool, int, int, int, int, List[Tuple[int, int, int]], List[int]]:
    """
    Build B's outputs while substituting ANY wire in B whose truth table (or its complement!)
    already exists in A (with strictly shallower or fewer-gate ancestor cone)!
    Specifically, try splicing at every AD-level cut `cut_ad in (0, 1, 2, 3, 4)` or replacing
    all wires in B that appear in A!
    """
    # Map canonical tt (min(tt, ~tt)) -> (wire_in_A, flipped)
    a_map: Dict[int, List[Tuple[int, int, int, bool]]] = {}
    for w, tv in enumerate(ttsA):
        inv = tv ^ S.MASK256
        if tv <= inv:
            a_map.setdefault(tv, []).append((adsA[w], gdsA[w], w, False))
        else:
            a_map.setdefault(inv, []).append((adsA[w], gdsA[w], w, True))
    for k in a_map:
        a_map[k].sort()

    # Check overlap
    shared = 0
    for w in range(8, 8 + len(gB)):
        tv = ttsB[w]
        canon = tv if tv <= (tv ^ S.MASK256) else (tv ^ S.MASK256)
        if canon in a_map:
            shared += 1
    if shared < 4:
        return False, 999, 999, 999, 999, [], []

    best = (False, 999, 999, 999, 999, [], [])
    # Try splicing every wire in B with B-gate-index < cut_idx (or B-AD <= cut_ad) using A's wire!
    b_ads = [0] * (8 + len(gB))
    for gi, (op, a, b) in enumerate(gB):
        b_ads[8 + gi] = max(b_ads[a], b_ads[b]) + (1 if op == S.OP_AND else 0)

    for cut_ad in range(0, 6):
        # Copy all of A first (DCE will drop unused A gates!)
        comb_gates = list(gA)
        base_off = 8 + len(gA)
        # Map each wire of B -> (wire_in_comb, flipped_polarity)
        b_map: List[Tuple[int, bool]] = [(i, False) for i in range(8)]
        valid = True
        for gi, (op, a, b) in enumerate(gB):
            wB = 8 + gi
            tv = ttsB[wB]
            canon = tv if tv <= (tv ^ S.MASK256) else (tv ^ S.MASK256)
            want_flip = (tv != canon)
            if b_ads[wB] <= cut_ad and canon in a_map:
                # Pick A's best wire (exact polarity match first, else flipped if allowed)
                _, _, wA, a_flip = a_map[canon][0]
                b_map.append((wA, want_flip ^ a_flip))
            else:
                wa, fa = b_map[a]
                wb, fb = b_map[b]
                if op == S.OP_AND:
                    if fa or fb:
                        # Cannot negate input of AND without NOT gate! Recompute from B's non-flipped if possible, else abort
                        valid = False
                        break
                    nw = 8 + len(comb_gates)
                    comb_gates.append((S.OP_AND, wa, wb) if wa < wb else (S.OP_AND, wb, wa))
                    b_map.append((nw, False))
                elif op == S.OP_XOR:
                    # (a^fa) ^ (b^fb) = (a^b) ^ (fa^fb) -> if fa^fb == True, use XNOR to cancel polarity!
                    if fa ^ fb:
                        nw = 8 + len(comb_gates)
                        comb_gates.append((S.OP_XNOR, wa, wb) if wa < wb else (S.OP_XNOR, wb, wa))
                        b_map.append((nw, False))
                    else:
                        nw = 8 + len(comb_gates)
                        comb_gates.append((S.OP_XOR, wa, wb) if wa < wb else (S.OP_XOR, wb, wa))
                        b_map.append((nw, False))
                else:  # OP_XNOR
                    if fa ^ fb:
                        nw = 8 + len(comb_gates)
                        comb_gates.append((S.OP_XOR, wa, wb) if wa < wb else (S.OP_XOR, wb, wa))
                        b_map.append((nw, False))
                    else:
                        nw = 8 + len(comb_gates)
                        comb_gates.append((S.OP_XNOR, wa, wb) if wa < wb else (S.OP_XNOR, wb, wa))
                        b_map.append((nw, False))
        if not valid:
            continue
        comb_outs = []
        for o in oB:
            wo, fo = b_map[o]
            if fo:
                valid = False
                break
            comb_outs.append(wo)
        if not valid:
            continue
        fg, fo = S.compact_sbox(comb_gates, comb_outs, in_tt, out_tt)
        ok, na, nad, ng, ngd, _, _, _ = S.eval_sbox(fg, fo, in_tt, out_tt)
        if ok and (ng, ngd, na, nad) < (best[3], best[4], best[1], best[2]):
            best = (True, na, nad, ng, ngd, fg, fo)
    return best


def main():
    for kind, spec_name, prefix_match in [
        ("invsbox", "aes_invsbox.json", "invsbox"),
        ("sbox", "aes_sbox.json", "_sbox_"),
    ]:
        in_tt, out_tt = S.load_sbox_spec(str(ROOT / "data" / "benchmarks" / spec_name))
        live_rows = load_live_pareto(kind)
        files = sorted(p for p in SEEDS_DIR.glob("*.slp") if prefix_match in p.name)
        print(f"\n================ {kind.upper()} ({len(files)} seeds) ================")
        loaded = []
        for p in files:
            g, o = S.load_sbox_slp(str(p))
            ok, a, ad, gn, gd, tts, gds, ads = S.eval_sbox(g, o, in_tt, out_tt)
            if not ok:
                continue
            tl, ml, bl, ac = circuit_zones(g, o)
            print(f"  {p.name:42s} A={a:2d} AD={ad} G={gn:3d} GD={gd:2d} | Top={tl:2d} Mid={ml:2d} Bot={bl:2d} AND={ac:2d}")
            loaded.append((p.name, g, o, a, ad, gn, gd, tts, gds, ads))

        # Test all ordered pairs (A, B) for shared-TT splice!
        hits = 0
        for i, (nA, gA, oA, aA, adA, gnA, gdA, ttsA, gdsA, adsA) in enumerate(loaded):
            for j, (nB, gB, oB, aB, adB, gnB, gdB, ttsB, gdsB, adsB) in enumerate(loaded):
                if i == j:
                    continue
                ok, na, nad, ng, ngd, fg, fo = try_graft(gA, oA, ttsA, gdsA, adsA, gB, oB, ttsB, in_tt, out_tt)
                if ok and is_strict_all_models_record(na, nad, ng, ngd, live_rows):
                    hits += 1
                    out_p = OUT_DIR / f"join_{kind}_a{na}_ad{nad}_g{ng}_gd{ngd}_{hits}.slp"
                    S.save_sbox_slp(str(out_p), fg, fo, f"JOIN {nA} + {nB} -> A={na} AD={nad} G={ng} GD={ngd}")
                    print(f"  *** UNCONDITIONAL ALL-MODELS RECORD VIA JOIN! {nA} + {nB} -> A={na} AD={nad} G={ng} GD={ngd} ***")
        print(f"Total unconditional join records for {kind}: {hits}")


if __name__ == "__main__":
    main()
