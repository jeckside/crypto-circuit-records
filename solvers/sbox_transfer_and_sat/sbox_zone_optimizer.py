#!/usr/bin/env python3
"""
Exact Arrival-Depth-Aware Zone_Top & Zone_Bot Resynthesis + FULL 2,040 GF(2^8) Conjugate Engine
for ALL 46 verified AES S-Box and AES InvS-Box champions!

Upgrades v2:
  1. Full polarity-conflict resolution (ZERO aborts when both f and ~f feed AND gates: emits 1 sibling
     XNOR gate at the exact same depth, and handles ~x_i cleanly via (x_i ^ u) ~^ u!).
  2. Screens ALL 2,040 GF(2^8) automorphisms L_{alpha,k}(x) = alpha * x^{2^k} by exact depth feasibility
     + fast Hamming/Paar linear cost, then hammers the TOP 48 best conjugates with 80+ randomized
     Huffman-depth-feasible BP/RNBP/A1/A2 trials each!
  3. Tests BOTH Direct Independent Zone_Top / Zone_Bot Resynthesis AND Cross-Direction Conjugation
     (S-Box -> InvS-Box, InvS-Box -> S-Box, S-Box -> S-Box, InvS-Box -> InvS-Box) across a wide
     depth frontier [gd0-1 .. gd0+4] (hunting ALL-TIME InvS-Box <=104, S-Box 32/5 <=117@16,
     InvS-Box 32/4 <=116@21 / <=117@19 / <=121@16, S-Box 33/4 <=114@15 / <=118@14, etc.!).
  4. Every saved circuit is 100% exhaustively verified on all 256 inputs (0..255), has #NOT = 0, and
     strictly dominates ALL live Dec-2026 circuits (BOTH zero-NOT and NOT-permitted!).
"""

from __future__ import annotations

import heapq
import json
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).parent))
import sat_lns_sbox as S

ROOT = Path(r"c:\SCIENCE\crypto_circuit_record")
SEEDS_DIR = ROOT / "data" / "sbox_seeds_slp"
OUT_DIR = ROOT / "records" / "r2_sbox_zone"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Precomputed GF(2^8) AES Arithmetic & All 2,040 Conjugate Matrices
# ---------------------------------------------------------------------------

def gf_mul(a: int, b: int) -> int:
    p = 0
    for _ in range(8):
        if b & 1:
            p ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= 0x1B
        b >>= 1
    return p


def gf_sq_k(a: int, k: int) -> int:
    r = a
    for _ in range(k):
        r = gf_mul(r, r)
    return r


def aes_affine_byte(x: int) -> int:
    y = 0x63
    for i in range(8):
        bit = ((x >> i) ^ (x >> ((i + 4) & 7)) ^ (x >> ((i + 5) & 7)) ^ (x >> ((i + 6) & 7)) ^ (x >> ((i + 7) & 7))) & 1
        if bit:
            y ^= (1 << i)
    return y


A_FWD_TAB = [aes_affine_byte(b) for b in range(256)]
A_INV_TAB = [0] * 256
for _b in range(256):
    A_INV_TAB[A_FWD_TAB[_b]] = _b


def func_to_8x8_msb0(fn) -> Tuple[List[int], int]:
    c_byte = fn(0)
    c_msb0 = 0
    for r in range(8):
        if (c_byte >> (7 - r)) & 1:
            c_msb0 |= (1 << r)
    rows = [0] * 8
    for col in range(8):
        e_byte = 1 << (7 - col)
        y_byte = fn(e_byte) ^ c_byte
        for r in range(8):
            if (y_byte >> (7 - r)) & 1:
                rows[r] |= (1 << col)
    return rows, c_msb0


def mat_mul_8(A: List[int], B: List[int]) -> List[int]:
    out = []
    for row in A:
        acc = 0
        m = row
        while m:
            lsb = m & -m
            acc ^= B[lsb.bit_length() - 1]
            m ^= lsb
        out.append(acc)
    return out


def build_all_conjugates(src_kind: str, dst_kind: str) -> List[Tuple[int, int, List[int], int, List[int], int]]:
    out = []
    for alpha in range(1, 256):
        for k in range(8):
            k_inv = (8 - k) % 8
            def P(z, _a=alpha, _k=k):
                return gf_mul(_a, gf_sq_k(z, _k))
            def Q(w, _a=alpha, _ki=k_inv):
                return gf_sq_k(gf_mul(_a, w), _ki)
            if src_kind == "sbox" and dst_kind == "sbox":
                f_in = P
                f_out = lambda w, _Q=Q: A_FWD_TAB[_Q(A_INV_TAB[w])]
            elif src_kind == "sbox" and dst_kind == "invsbox":
                f_in = lambda x, _P=P: _P(A_INV_TAB[x])
                f_out = lambda w, _Q=Q: _Q(A_INV_TAB[w])
            elif src_kind == "invsbox" and dst_kind == "sbox":
                f_in = lambda x, _P=P: A_FWD_TAB[_P(x)]
                f_out = lambda w, _Q=Q: A_FWD_TAB[_Q(w)]
            else:
                f_in = lambda x, _P=P: A_FWD_TAB[_P(A_INV_TAB[x])]
                f_out = Q
            L_in, c_in = func_to_8x8_msb0(f_in)
            L_out, c_out = func_to_8x8_msb0(f_out)
            out.append((alpha, k, L_in, c_in, L_out, c_out))
    return out


# ---------------------------------------------------------------------------
# Exact Huffman-Depth-Feasible Randomized BP/RNBP/A1/A2 Linear Synthesizer
# ---------------------------------------------------------------------------

def huffman_depth(depths_list: List[int]) -> int:
    k = len(depths_list)
    if k == 0:
        return 0
    if k == 1:
        return depths_list[0]
    if k == 2:
        return (depths_list[0] if depths_list[0] > depths_list[1] else depths_list[1]) + 1
    h = list(depths_list)
    heapq.heapify(h)
    while len(h) > 1:
        a = heapq.heappop(h)
        b = heapq.heappop(h)
        heapq.heappush(h, (a if a > b else b) + 1)
    return h[0]


def synth_linear_depth_bounded(
    n_in: int,
    in_depths: List[int],
    targets: List[int],
    target_dcaps: List[int],
    rng: random.Random,
    max_gates: int,
    variant: int = 0,
) -> Optional[Tuple[List[Tuple[int, int]], List[int], List[int]]]:
    q = len(targets)
    vals: List[int] = [1 << i for i in range(n_in)]
    deps: List[int] = list(in_depths)
    val_map: Dict[int, List[int]] = {}
    for i in range(n_in):
        val_map.setdefault(vals[i], []).append(i)

    reps: List[List[int]] = []
    solved: List[Optional[int]] = [None] * q
    unsolved: List[int] = []
    for t in range(q):
        tv = targets[t]
        dcap = target_dcaps[t]
        hit = None
        for w in val_map.get(tv, []):
            if deps[w] <= dcap:
                hit = w
                break
        if hit is not None:
            solved[t] = hit
            reps.append([])
        else:
            r = []
            m = tv
            while m:
                lsb = m & -m
                r.append(lsb.bit_length() - 1)
                m ^= lsb
            if not r or huffman_depth([deps[w] for w in r]) > dcap:
                return None
            reps.append(r)
            unsolved.append(t)

    gates: List[Tuple[int, int]] = []

    def sub_pair_if_feasible(rep: List[int], a: int, b: int, wid: int, dcap: int) -> Optional[List[int]]:
        if a in rep and b in rep:
            nr = [x for x in rep if x != a and x != b]
            nr.append(wid)
            if huffman_depth([deps[x] for x in nr]) <= dcap:
                return nr
        return None

    while unsolved:
        if len(gates) + len(unsolved) > max_gates:
            return None

        did_easy = False
        ui = 0
        while ui < len(unsolved):
            t = unsolved[ui]
            tv = targets[t]
            dcap = target_dcaps[t]
            best_pair = None
            if len(reps[t]) == 2:
                a, b = reps[t][0], reps[t][1]
                dd = (deps[a] if deps[a] > deps[b] else deps[b]) + 1
                if dd <= dcap:
                    best_pair = (dd, a if a < b else b, b if a < b else a)
            if best_pair is None:
                blen = len(vals)
                for a in range(blen):
                    da = deps[a]
                    if da >= dcap:
                        continue
                    bs = val_map.get(tv ^ vals[a])
                    if bs:
                        for b in bs:
                            if b > a and deps[b] < dcap:
                                dd = (da if da > deps[b] else deps[b]) + 1
                                if best_pair is None or dd < best_pair[0]:
                                    best_pair = (dd, a, b)
            if best_pair is not None:
                dd, a, b = best_pair
                wid = len(vals)
                gates.append((a, b))
                vals.append(tv)
                deps.append(dd)
                val_map.setdefault(tv, []).append(wid)
                solved[t] = wid
                reps[t] = []
                unsolved.pop(ui)
                for ot in unsolved:
                    nr = sub_pair_if_feasible(reps[ot], a, b, wid, target_dcaps[ot])
                    if nr is not None:
                        reps[ot] = nr
                did_easy = True
            else:
                ui += 1
        if did_easy:
            continue

        if len(gates) + len(unsolved) >= max_gates:
            return None

        seen_pairs = set()
        for t in unsolved:
            r = reps[t]
            rl = len(r)
            for i in range(rl):
                ai = r[i]
                for j in range(i + 1, rl):
                    aj = r[j]
                    seen_pairs.add((ai, aj) if ai < aj else (aj, ai))

        cands: List[Tuple[int, int, int, int]] = []
        for a, b in seen_pairs:
            nv = vals[a] ^ vals[b]
            if nv == 0:
                continue
            dd = (deps[a] if deps[a] > deps[b] else deps[b]) + 1
            if any(deps[w] <= dd for w in val_map.get(nv, [])):
                continue
            feas_cnt = 0
            d1_made = 0
            norm_red = 0
            slack_pen = 0
            for t in unsolved:
                dcap = target_dcaps[t]
                if dd >= dcap:
                    continue
                bs = val_map.get(targets[t] ^ nv)
                if bs and any(deps[w] < dcap for w in bs):
                    d1_made += 1
                r = reps[t]
                if a in r and b in r:
                    nd_list = [deps[x] for x in r if x != a and x != b]
                    nd_list.append(dd)
                    hd = huffman_depth(nd_list)
                    if hd <= dcap:
                        feas_cnt += 1
                        norm_red += 2 * len(r) - 1
                        old_hd = huffman_depth([deps[x] for x in r])
                        if hd > old_hd:
                            slack_pen += (hd - old_hd)
            if feas_cnt == 0 and d1_made == 0:
                continue
            if variant == 0:
                sc = d1_made * 450 + feas_cnt * 165 - slack_pen * 45 - dd * 18 + rng.randrange(75)
            elif variant == 1:
                sc = d1_made * 400 + feas_cnt * 125 + norm_red * 15 - dd * 24 + rng.randrange(70)
            elif variant == 2:
                sc = feas_cnt * 210 + d1_made * 360 - slack_pen * 85 - dd * 10 + rng.randrange(85)
            else:
                sc = d1_made * 520 + feas_cnt * 130 - dd * 32 + rng.randrange(95)
            cands.append((sc, a, b, dd))

        if not cands:
            return None
        cands.sort(key=lambda x: -x[0])
        pick = cands[rng.randrange(min(3, len(cands)))] if rng.random() < 0.45 else cands[0]
        _, a, b, dd = pick
        nv = vals[a] ^ vals[b]
        wid = len(vals)
        gates.append((a, b))
        vals.append(nv)
        deps.append(dd)
        val_map.setdefault(nv, []).append(wid)
        for t in unsolved:
            dcap = target_dcaps[t]
            if dd >= dcap:
                continue
            nr = sub_pair_if_feasible(reps[t], a, b, wid, dcap)
            if nr is not None:
                reps[t] = nr
            else:
                bs = val_map.get(targets[t] ^ nv)
                if bs:
                    for bw in bs:
                        if bw != wid and max(deps[bw], dd) + 1 <= dcap:
                            reps[t] = [bw, wid]
                            break

    return gates, [solved[t] for t in range(q)], deps


# ---------------------------------------------------------------------------
# Decomposition + Full Polarity-Conflict-Safe Rebuild
# ---------------------------------------------------------------------------

def decompose_circuit(gates: List[Tuple[int, int, int]], outputs: List[int]):
    gc = len(gates)
    total = 8 + gc
    ads = [0] * total
    gds = [0] * total
    for gi, (op, a, b) in enumerate(gates):
        w = 8 + gi
        ads[w] = max(ads[a], ads[b]) + (1 if op == S.OP_AND else 0)
        gds[w] = max(gds[a], gds[b]) + 1

    feeds_and = [False] * total
    for gi in range(gc - 1, -1, -1):
        op, a, b = gates[gi]
        w = 8 + gi
        if op == S.OP_AND or feeds_and[w]:
            feeds_and[a] = True
            feeds_and[b] = True

    is_top = [w < 8 or (gates[w - 8][0] != S.OP_AND and ads[w] == 0) for w in range(total)]
    is_bot = [w >= 8 and gates[w - 8][0] != S.OP_AND and not feeds_and[w] for w in range(total)]
    is_core = [w >= 8 and not is_top[w] and not is_bot[w] for w in range(total)]

    top_mask = [0] * total
    top_pol = [0] * total
    for i in range(8):
        top_mask[i] = 1 << i
    for gi, (op, a, b) in enumerate(gates):
        w = 8 + gi
        if is_top[w]:
            top_mask[w] = top_mask[a] ^ top_mask[b]
            top_pol[w] = top_pol[a] ^ top_pol[b] ^ (1 if op == S.OP_XNOR else 0)

    top_used = set()
    top_feeds_and = set()
    for gi, (op, a, b) in enumerate(gates):
        w = 8 + gi
        if is_core[w]:
            if is_top[a]:
                top_used.add(a)
                if op == S.OP_AND:
                    top_feeds_and.add(a)
            if is_top[b]:
                top_used.add(b)
                if op == S.OP_AND:
                    top_feeds_and.add(b)

    gd_slack_full = [-1] * total
    for o in outputs:
        gd_slack_full[o] = 0
    for gi in range(gc - 1, -1, -1):
        w = 8 + gi
        if gd_slack_full[w] >= 0:
            _, a, b = gates[gi]
            if gd_slack_full[w] + 1 > gd_slack_full[a]:
                gd_slack_full[a] = gd_slack_full[w] + 1
            if gd_slack_full[w] + 1 > gd_slack_full[b]:
                gd_slack_full[b] = gd_slack_full[w] + 1

    bot_in_set = set()
    for gi, (_, a, b) in enumerate(gates):
        w = 8 + gi
        if is_bot[w]:
            if not is_bot[a]:
                bot_in_set.add(a)
            if not is_bot[b]:
                bot_in_set.add(b)
    for o in outputs:
        if not is_bot[o]:
            bot_in_set.add(o)
    for w in bot_in_set:
        if is_top[w]:
            top_used.add(w)

    top_req = sorted(top_used)
    bot_inputs = sorted(bot_in_set)

    bot_mask = [0] * total
    bot_pol = [0] * total
    for idx, w in enumerate(bot_inputs):
        bot_mask[w] = 1 << idx
    for gi, (op, a, b) in enumerate(gates):
        w = 8 + gi
        if is_bot[w]:
            bot_mask[w] = bot_mask[a] ^ bot_mask[b]
            bot_pol[w] = bot_pol[a] ^ bot_pol[b] ^ (1 if op == S.OP_XNOR else 0)

    core_gis = [gi for gi in range(gc) if is_core[8 + gi]]
    top_gis = [gi for gi in range(gc) if is_top[8 + gi]]
    bot_gis = [gi for gi in range(gc) if is_bot[8 + gi]]

    return {
        "orig_gates": gates,
        "orig_outputs": outputs,
        "orig_gds": gds,
        "top_req": top_req,
        "top_mask": [top_mask[w] for w in top_req],
        "top_pol": [top_pol[w] for w in top_req],
        "top_feeds_and": [w in top_feeds_and for w in top_req],
        "top_gd_slack": [gd_slack_full[w] for w in top_req],
        "core_gis": core_gis,
        "core_gates": [gates[gi] for gi in core_gis],
        "bot_inputs": bot_inputs,
        "out_bot_masks": [bot_mask[o] for o in outputs],
        "out_bot_pols": [bot_pol[o] for o in outputs],
        "orig_top_cnt": len(top_gis),
        "orig_bot_cnt": len(bot_gis),
        "orig_core_cnt": len(core_gis),
    }


def fast_top_bot_feasibility_score(decomp: dict, L_in: List[int], c_in: int, L_out: List[int], gd_target: int) -> Optional[int]:
    """Ultra-fast O(30) filter: returns None if depth-infeasible, else heuristic cost score (lower = better!)."""
    new_top_masks = mat_mul_8(decomp["top_mask"], L_in)
    top_feeds_and = decomp["top_feeds_and"]
    top_slacks = decomp["top_gd_slack"]
    seen_m = set()
    score = 0
    pol_sets: Dict[int, set] = {}
    for i, m in enumerate(new_top_masks):
        if m == 0:
            return None
        dcap = gd_target - top_slacks[i]
        if dcap < 0:
            return None
        pc = m.bit_count()
        # Min depth for pc inputs of depth 0 is ceil(log2(pc))!
        min_d = (pc - 1).bit_length()
        if min_d > dcap:
            return None
        pol = ((decomp["top_mask"][i] & c_in).bit_count() & 1) ^ decomp["top_pol"][i]
        if top_feeds_and[i]:
            if pc == 1 and pol == 1 and dcap < 2:
                return None  # ~x_i requires depth >= 2!
            pol_sets.setdefault(m, set()).add(pol)
        if m not in seen_m:
            seen_m.add(m)
            score += max(0, pc - 1) * 10
    # Penalize polarity conflicts (+12 each) and Bot row weights
    for pset in pol_sets.values():
        if len(pset) > 1:
            score += 14
    for r in range(8):
        lrow = L_out[r]
        m_acc = 0
        for k in range(8):
            if (lrow >> k) & 1:
                m_acc ^= decomp["out_bot_masks"][k]
        score += m_acc.bit_count() * 4
    return score


def rebuild_with_transform(
    decomp: dict,
    L_in: List[int],
    c_in: int,
    L_out: List[int],
    c_out: int,
    gd_target: int,
    rng: random.Random,
    n_top_trials: int,
    n_bot_trials: int,
    in_tt: List[int],
    out_tt: List[int],
    max_total_g: int,
    slack_relax: int = 0,
) -> Optional[Tuple[int, int, int, int, List[Tuple[int, int, int]], List[int]]]:
    top_req = decomp["top_req"]
    top_feeds_and = decomp["top_feeds_and"]
    new_top_masks = mat_mul_8(decomp["top_mask"], L_in)
    new_top_pols = [
        ((decomp["top_mask"][i] & c_in).bit_count() & 1) ^ decomp["top_pol"][i]
        for i in range(len(top_req))
    ]

    # Collect per-mask deadlines (allowing optional slack_relax on non-critical wires; Bot will check final GD!)
    mask_to_dcap: Dict[int, int] = {}
    mask_and_pols: Dict[int, set] = {}
    for i, m in enumerate(new_top_masks):
        if m == 0:
            return None
        dcap = gd_target - decomp["top_gd_slack"][i] + slack_relax
        if dcap < 0:
            return None
        if m not in mask_to_dcap or dcap < mask_to_dcap[m]:
            mask_to_dcap[m] = dcap
        if top_feeds_and[i]:
            mask_and_pols.setdefault(m, set()).add(new_top_pols[i])

    # Count extra gates needed for polarity conflicts (both 0 and 1 needed on same mask for AND!)
    extra_pol_gates = 0
    for m, pset in mask_and_pols.items():
        if m.bit_count() == 1 and 1 in pset:
            extra_pol_gates += 1  # ~x_i needs at least 1 gate (x_i ^ u) ~^ u
        elif len(pset) > 1:
            extra_pol_gates += 1  # sibling XNOR gate

    uniq_top_masks = list(mask_to_dcap.keys())
    uniq_top_dcaps = [mask_to_dcap[m] for m in uniq_top_masks]

    top_budget = min(decomp["orig_top_cnt"] + 6, max_total_g - decomp["orig_core_cnt"] - 8) - extra_pol_gates
    if top_budget < 1:
        return None

    best_top = None
    for tr in range(n_top_trials):
        cur_lim = (best_top[0] - 1) if best_top is not None else top_budget
        if cur_lim < 1:
            break
        res = synth_linear_depth_bounded(
            8, [0] * 8, uniq_top_masks, uniq_top_dcaps, rng, max_gates=cur_lim, variant=tr % 4
        )
        if res is not None:
            tg, tws, tdeps = res
            best_top = (len(tg), max(tdeps[w] for w in tws), tg, tws, tdeps)
    if best_top is None:
        return None
    _, _, top_gates_raw, top_tws, top_deps = best_top

    # Build Zone_Top with FULL polarity conflict resolution!
    mask_to_tw = {uniq_top_masks[i]: top_tws[i] for i in range(len(uniq_top_masks))}
    # Assign primary polarity of each gate wire w: prefer 0 unless ONLY pol=1 is needed by ANDs!
    want_prim_pol: Dict[int, int] = {}
    for m, pset in mask_and_pols.items():
        tw = mask_to_tw[m]
        if tw >= 8 and pset == {1}:
            want_prim_pol[tw] = 1
        elif tw >= 8 and pset == {0}:
            want_prim_pol[tw] = 0

    top_gates: List[Tuple[int, int, int]] = []
    act_pol = [0] * (8 + len(top_gates_raw))
    for gi, (a, b) in enumerate(top_gates_raw):
        w = 8 + gi
        cur_p = act_pol[a] ^ act_pol[b]
        want_p = want_prim_pol.get(w, cur_p)
        if want_p != cur_p:
            top_gates.append((S.OP_XNOR, a, b))
            act_pol[w] = cur_p ^ 1
        else:
            top_gates.append((S.OP_XOR, a, b))
            act_pol[w] = cur_p

    # Map (mask, pol) -> wire_id, emitting 1 sibling XNOR gate whenever the opposite polarity is ALSO needed!
    mask_pol_wire: Dict[Tuple[int, int], int] = {}
    for m, tw in mask_to_tw.items():
        mask_pol_wire[(m, act_pol[tw])] = tw

    # Resolve any missing polarity needed by AND gates!
    for m, pset in mask_and_pols.items():
        for req_p in pset:
            if (m, req_p) in mask_pol_wire:
                continue
            tw = mask_to_tw[m]
            if tw >= 8:
                # Sibling gate with exact same parents (a, b) and opposite op (XOR <-> XNOR)! Same depth!
                orig_op, a, b = top_gates[tw - 8]
                sib_op = S.OP_XNOR if orig_op == S.OP_XOR else S.OP_XOR
                nw = 8 + len(top_gates)
                top_gates.append((sib_op, a, b))
                top_deps.append(top_deps[tw])
                act_pol.append(act_pol[tw] ^ 1)
                mask_pol_wire[(m, req_p)] = nw
            else:
                # Primary input x_i needing ~x_i! Find any existing top gate `g = (op, x_i, u)`!
                found = None
                for gi, (op, a, b) in enumerate(top_gates):
                    if a == tw or b == tw:
                        u = b if a == tw else a
                        w_g = 8 + gi
                        # w_g has value (x_i ^ u ^ act_pol[w_g] ^ act_pol[u]) -> check exact polarity!
                        # Actually: val(w_g) ^ val(u) = (x_i ^ u ^ pol_g) ^ (u ^ pol_u) = x_i ^ (pol_g ^ pol_u)
                        # Wait: act_pol[w_g] is the absolute polarity of w_g (XOR of const bit)!
                        # Wait: top_gates[gi] computes `(lin(a)^pol(a)) ^ (lin(b)^pol(b)) ^ (op==XNOR)`, so
                        # lin(w_g) ^ lin(u) = lin(tw) = x_i, and pol(w_g ^ u) = act_pol[w_g] ^ act_pol[u]!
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
                    # 2 gates: tmp = x_i ^ x_j, neg = tmp ~^ x_j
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
            # Must be non-AND-feeding; use existing wire and record flip!
            if top_feeds_and[i]:
                return None
            tw = mask_to_tw[m]
            old_to_new[ow] = tw
            old_flip[ow] = act_pol[tw] ^ req_p

    # Propagate Core gates!
    comb_gates = list(top_gates)
    comb_deps = list(top_deps)
    for gi, (op, a, b) in zip(decomp["core_gis"], decomp["core_gates"]):
        ow = 8 + gi
        na, nb = old_to_new[a], old_to_new[b]
        fa, fb = old_flip[a], old_flip[b]
        if op == S.OP_AND:
            if fa or fb:
                return None
            nw = 8 + len(comb_gates)
            comb_gates.append((S.OP_AND, na, nb) if na < nb else (S.OP_AND, nb, na))
            comb_deps.append(max(comb_deps[na], comb_deps[nb]) + 1)
            old_to_new[ow] = nw
            old_flip[ow] = 0
        else:
            eff_op = (S.OP_XNOR if op == S.OP_XOR else S.OP_XOR) if (fa ^ fb) else op
            nw = 8 + len(comb_gates)
            comb_gates.append((eff_op, na, nb) if na < nb else (eff_op, nb, na))
            comb_deps.append(max(comb_deps[na], comb_deps[nb]) + 1)
            old_to_new[ow] = nw
            old_flip[ow] = 0

    # Zone_Bot inputs & arrival depths
    bot_inputs = decomp["bot_inputs"]
    bi_new = [old_to_new[w] for w in bot_inputs]
    bi_deps = [comb_deps[nw] for nw in bi_new]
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

    bot_budget = max_total_g - len(comb_gates)
    if bot_budget < 8:
        return None

    best_bot = None
    for tr in range(n_bot_trials):
        cur_lim = (best_bot[0] - 1) if best_bot is not None else bot_budget
        if cur_lim < 1:
            break
        res = synth_linear_depth_bounded(
            n_bi, bi_deps, new_bot_masks, [gd_target] * 8, rng, max_gates=cur_lim, variant=tr % 4
        )
        if res is not None:
            bg, bws, bdeps = res
            best_bot = (len(bg), max(bdeps[w] for w in bws), bg, bws, bdeps)
    if best_bot is None:
        return None
    _, _, bot_gates_raw, bot_tws, _ = best_bot

    want_bot_pol: Dict[int, int] = {}
    conflict_outs: List[int] = []
    for r in range(8):
        bw = bot_tws[r]
        if bw < n_bi and new_bot_pols[r] == 1:
            return None
        if bw in want_bot_pol and want_bot_pol[bw] != new_bot_pols[r]:
            conflict_outs.append(r)
        else:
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
            # Emit 1 sibling XNOR/XOR gate!
            orig_op, ca, cb = comb_gates[cw - 8]
            sib_op = S.OP_XNOR if orig_op == S.OP_XOR else S.OP_XOR
            nw = 8 + len(comb_gates)
            comb_gates.append((sib_op, ca, cb))
            final_outs.append(nw)
        else:
            final_outs.append(cw)

    fg, fo = S.compact_sbox(comb_gates, final_outs, in_tt, out_tt)
    ok, na, nad, ng, ngd, _, _, _ = S.eval_sbox(fg, fo, in_tt, out_tt)
    if not ok or ngd > gd_target:
        return None
    return na, nad, ng, ngd, fg, fo


# ---------------------------------------------------------------------------
# Worker: Screen ALL 2,040 Conjugates -> Hammer Top-48 -> Emit Records!
# ---------------------------------------------------------------------------

def run_seed_task(task):
    (
        seed_path_str, src_kind, dst_kind, dst_spec_path,
        gd_targets, top_k_conj, top_tr, bot_tr, live_rows, rseed
    ) = task
    rng = random.Random(rseed)
    in_tt, out_tt = S.load_sbox_spec(dst_spec_path)
    g0, o0 = S.load_sbox_slp(seed_path_str)
    decomp = decompose_circuit(g0, o0)
    seed_name = Path(seed_path_str).name

    a_seed = sum(1 for op, _, _ in g0 if op == S.OP_AND)
    ads0 = [0] * (8 + len(g0))
    for gi, (op, a, b) in enumerate(g0):
        ads0[8 + gi] = max(ads0[a], ads0[b]) + (1 if op == S.OP_AND else 0)
    ad_seed = max(ads0[o] for o in o0)

    def live_best_g_for(gd_cap: int) -> int:
        best = 999
        for la, lad, lg, lgd, _, _ in live_rows:
            if la <= a_seed and lad <= ad_seed and lgd <= gd_cap:
                if lg < best:
                    best = lg
        return best

    all_conjs = build_all_conjugates(src_kind, dst_kind)
    records = []

    for gd_t in gd_targets:
        sota_g = live_best_g_for(gd_t)
        if sota_g <= decomp["orig_core_cnt"] + 20:
            continue
        best_here = sota_g  # must achieve strictly < best_here!

        # Screen ALL 2,040 conjugates in ~5ms!
        scored = []
        for idx_c, (alpha, k, L_in, c_in, L_out, c_out) in enumerate(all_conjs):
            sc = fast_top_bot_feasibility_score(decomp, L_in, c_in, L_out, gd_t)
            if sc is not None:
                scored.append((sc, idx_c))
        if not scored:
            continue
        scored.sort(key=lambda x: x[0])
        # Always include canonical (1,0) if feasible + top K lowest-score conjugates!
        chosen_idxs = [ic for _, ic in scored[:top_k_conj]]
        if 0 not in chosen_idxs and any(ic == 0 for _, ic in scored):
            chosen_idxs.insert(0, 0)

        for rank, ic in enumerate(chosen_idxs):
            alpha, k, L_in, c_in, L_out, c_out = all_conjs[ic]
            t_tr = top_tr * 3 if rank < 5 else top_tr
            b_tr = bot_tr * 3 if rank < 5 else bot_tr
            for relax in (0, 1):
                res = rebuild_with_transform(
                    decomp, L_in, c_in, L_out, c_out,
                    gd_target=gd_t, rng=rng,
                    n_top_trials=t_tr, n_bot_trials=b_tr,
                    in_tt=in_tt, out_tt=out_tt,
                    max_total_g=best_here - 1,
                    slack_relax=relax,
                )
                if res is not None:
                    na, nad, ng, ngd, fg, fo = res
                    if ng < best_here:
                        best_here = ng
                        records.append((dst_kind, seed_name, src_kind, alpha, k, na, nad, ng, ngd, sota_g, fg, fo))
                        print(
                            f"  *** UNCONDITIONAL {dst_kind.upper()} RECORD! "
                            f"from {seed_name} (a={alpha},k={k}) -> A={na} AD={nad} G={ng} GD={ngd} "
                            f"(LIVE ALL-MODELS SOTA was {sota_g}@{gd_t}, DELTA={ng - sota_g:+d}!) ***",
                            flush=True,
                        )
    return records


def main():
    t0 = time.perf_counter()
    live_obj = json.loads((ROOT / "data" / "sbox_live_pareto.json").read_text(encoding="utf-8"))
    live_map = {
        k: [(r["A"], r["AD"], r["G"], r["GD"], r.get("NOT", 0), f"{r['src']}:{r['name']}") for r in live_obj[k]]
        for k in ("sbox", "invsbox")
    }

    sbox_spec = str(ROOT / "data" / "benchmarks" / "aes_sbox.json")
    invsbox_spec = str(ROOT / "data" / "benchmarks" / "aes_invsbox.json")

    seeds = sorted(SEEDS_DIR.glob("*.slp"))
    tasks = []
    idx = 0
    for p in seeds:
        src_kind = "invsbox" if "invsbox" in p.name else "sbox"
        in_tt_s, out_tt_s = S.load_sbox_spec(invsbox_spec if src_kind == "invsbox" else sbox_spec)
        g0, o0 = S.load_sbox_slp(str(p))
        ok, a0, ad0, gn0, gd0, _, _, _ = S.eval_sbox(g0, o0, in_tt_s, out_tt_s)
        if not ok:
            continue
        # Wide depth range: [gd0-1 .. gd0+4] (and up to 34 for low-gate global-min seeds!)
        gd_set = {max(12, gd0 - 1), gd0, gd0 + 1, gd0 + 2, gd0 + 3}
        if gn0 <= 108:
            gd_set.update([gd0 + 4, gd0 + 5, 30, 32])
        gd_list = sorted(gd_set)
        for dst_kind, dst_spec in [("sbox", sbox_spec), ("invsbox", invsbox_spec)]:
            idx += 1
            tasks.append((
                str(p), src_kind, dst_kind, dst_spec,
                gd_list, 32, 35, 35, live_map[dst_kind], 123456 + idx * 1009
            ))

    print(f"[ZONE-OPT v2] Launching {len(tasks)} seed-direction tasks across 20 workers (ALL 2040 conjugates screened -> top 32 hammered!)...", flush=True)
    all_recs = []
    with ProcessPoolExecutor(max_workers=20) as ex:
        futs = [ex.submit(run_seed_task, t) for t in tasks]
        for f in as_completed(futs):
            all_recs.extend(f.result())

    # Pareto filter and save!
    saved = 0
    for dst_kind in ("sbox", "invsbox"):
        sub = [r for r in all_recs if r[0] == dst_kind]
        best_bucket: Dict[Tuple[int, int, int], tuple] = {}
        for r in sub:
            key = (r[5], r[6], r[8])  # (A, AD, GD)
            if key not in best_bucket or r[7] < best_bucket[key][7]:
                best_bucket[key] = r
        # Remove internally dominated records
        keys = sorted(best_bucket.keys())
        non_dom = []
        for k1 in keys:
            r1 = best_bucket[k1]
            a1, ad1, g1, gd1 = r1[5], r1[6], r1[7], r1[8]
            dom = False
            for k2 in keys:
                if k2 == k1:
                    continue
                r2 = best_bucket[k2]
                a2, ad2, g2, gd2 = r2[5], r2[6], r2[7], r2[8]
                if a2 <= a1 and ad2 <= ad1 and g2 <= g1 and gd2 <= gd1:
                    dom = True
                    break
            if not dom:
                non_dom.append(r1)
        print(f"\n=== SUMMARY UNCONDITIONAL ALL-MODELS {dst_kind.upper()} RECORDS ({len(non_dom)} non-dominated!) ===")
        for r in non_dom:
            _, sname, skind, alpha, k, na, nad, ng, ngd, sota_g, fg, fo = r
            out_p = OUT_DIR / f"rec_{dst_kind}_a{na}_ad{nad}_g{ng}_gd{ngd}.slp"
            S.save_sbox_slp(
                str(out_p), fg, fo,
                f"UNCONDITIONAL ALL-MODELS RECORD {dst_kind} A={na} AD={nad} G={ng} GD={ngd} (old SOTA {sota_g}, from {sname} a={alpha} k={k})"
            )
            saved += 1
            print(f"  [SAVED] {out_p.name:44s} OLD_SOTA={sota_g:3d} -> NEW={ng:3d}@{ngd:2d} (DELTA={ng - sota_g:+d}) src={sname} (a={alpha},k={k})")
    print(f"\n=== ZONE-OPT v2 COMPLETE in {time.perf_counter()-t0:.1f}s | {saved} UNCONDITIONAL ALL-MODELS RECORDS SAVED ===", flush=True)


if __name__ == "__main__":
    main()
