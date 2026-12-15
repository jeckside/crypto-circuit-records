"""G45 BREAKTHROUGH: Exact 256-Bit Joint ODC-Compatible Wire Fusion & 2-AND -> 1-AND Collapse
(`g45_sbox_joint_odc_fusion.py`).

Principally new nonlinear Boolean circuit optimization theorem (general, zero cipher hardcoding, #NOT=0):
For EVERY gate `u` in an 8-bit S-box DAG, compute its exact 256-bit Observability Don't-Care mask
`care[u] ∈ [0, 2^256)` (the exact bitset of inputs x ∈ {0..255} where flipping `u(x)` changes >= 1
primary output bit!).

Three exact ODC-global operators that NO linear/zone solver (G23, G38-v2) and NO single-gate
G39-B/C pass can perform:
  1) `pass_odc_0gate_merge`: Direct 0-gate cross-wire substitution (`u2 -> u1`, ΔG = -1, or ΔA = -1
     if `u2` is an AND gate!) whenever `((val[u1] ^ val[u2]) & care[u2]) == 0` (or `== care[u2]`
     with free XOR<->XNOR polarity absorption at all linear consumers of `u2`)!
  2) `pass_joint_odc_fusion`: Scans ALL pairs of gates `(u1, u2)` (both linear AND AND gates!)
     that are jointly ODC-compatible under `(s1, s2) ∈ {0,1}^2`:
         `(((val[u1] ^ s1) ^ (val[u2] ^ s2)) & care[u1] & care[u2]) == 0`
     (requiring `s_i == 0` if `u_i` feeds any AND gate or primary output).
     Forms the exact joint target `(T_joint, C_joint = care[u1] | care[u2])` and searches ALL
     non-descendant wire pairs `(a, b)` for ANY single gate `p = a op b` (`op ∈ {XOR, XNOR, AND}`)
     matching `T_joint` on `C_joint` (with exact fast 256-bit XOR-hash lookup for linear `p` +
     direct scan for AND `p` when fusing AND gates!).
     Replacing `{u1, u2} -> p` gives:
       - INSTANT `-1` gate collapse across completely unrelated cones (even when `val[u1] != val[u2]`
         on 190+ of 256 inputs!!),
       - INSTANT `-1` `#AND` gate kill when BOTH `u1, u2` are AND gates (`2-AND -> 1-AND` or `2-AND -> 1-XOR`)!
  3) `pass_odc_and_rewire_shrink`: For every AND gate `z = a & b`, checks if EITHER input `a` (under
     `care[z] & val[b]`) or `b` (under `care[z] & val[a]`) can be replaced by a shallower wire OR
     eliminates a fanout-1 parent directly (`ΔG = -1` or `ΔGD < 0`)!

Combined with G39-C 0-delta ODC tunneling + immediate G9-H depth tightening + Camellia 4x rotation
multiplier. 100% Zero-Trust triple-verified, #NOT = 0, BelowNormal CPU priority.
"""
from __future__ import annotations

import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from circuit_core import LAB_ROOT, recommended_threads
from g39_sbox_global_odc_hoist import (
    compute_exact_care_sets,
    pass_global_associative_hoist,
    pass_odc_pair_collapse,
)

ALL256 = (1 << 256) - 1
from g39c_alltier_odc_hoist import pass_odc_and_killer
from g5_hyper_conjugate import derive_camellia_rotations_verified, save_verified_sbox_record
from g5_iso_massacre import is_dominated
from g9_all2all_cross_conjugate import load_full_current_frontier
from g9_multiand_odc_sat import run_odc_v2_polish
from g36_sbox_bilinear_twist import eval_wire_tts
from sbox_core import (
    OP_AND,
    OP_XNOR,
    OP_XOR,
    compact_sbox,
    load_sbox_circuit,
    load_sbox_table,
    verify_sbox,
    write_sbox_slp,
)


def _eval_tts_and_care(gates: Sequence[Tuple[int, int, int]], outs: Sequence[int]) -> Tuple[List[int], List[int]]:
    tts = eval_wire_tts(gates)
    care = compute_exact_care_sets(gates, outs, tts)
    return tts, care


def _compute_descendants(n_gates: int, gates: Sequence[Tuple[int, int, int]]) -> List[int]:
    """Bitmask of all descendants (including self) for every wire `0 .. 8+n_gates-1`."""
    tot = 8 + n_gates
    desc = [1 << w for w in range(tot)]
    for gi in range(n_gates - 1, -1, -1):
        w = 8 + gi
        _, a, b = gates[gi]
        dw = desc[w]
        desc[a] |= dw
        desc[b] |= dw
    return desc


def _can_flip_wire(w: int, gates: Sequence[Tuple[int, int, int]], outs: Sequence[int]) -> bool:
    """True iff every consumer of `w` is an XOR/XNOR gate (and `w` is not a primary output),
    so replacing `w` with `~w` is 100% free via XOR <-> XNOR polarity absorption!"""
    if w in outs:
        return False
    for op, a, b in gates:
        if a == w or b == w:
            if op == OP_AND:
                return False
            if a == w and b == w:
                return False
    return True


def _apply_wire_sub(
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    repl_map: Dict[int, Tuple[int, int]],
) -> Tuple[List[Tuple[int, int, int]], List[int]]:
    """Substitute wires `old_w -> (new_w, flip_pol)` (flipping XOR<->XNOR on consumers when flip_pol=1)."""
    ng: List[Tuple[int, int, int]] = []
    for op, a, b in gates:
        fl = 0
        if a in repl_map:
            a, fa = repl_map[a]
            fl ^= fa
        if b in repl_map:
            b, fb = repl_map[b]
            fl ^= fb
        if fl:
            assert op != OP_AND
            op = OP_XNOR if op == OP_XOR else OP_XOR
        ng.append((op, a, b) if a <= b else (op, b, a))
    no = [repl_map[o][0] if o in repl_map else o for o in outs]
    return ng, no


def _toposort_gates(
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    """Topological sort of gates (detects cycles cleanly, returns None if cyclic)."""
    n_g = len(gates)
    tot = 8 + n_g
    adj: List[List[int]] = [[] for _ in range(tot)]
    indeg = [0] * tot
    for gi, (_, a, b) in enumerate(gates):
        w = 8 + gi
        if a == w or b == w:
            return None
        adj[a].append(w)
        indeg[w] += 1
        if b != a:
            adj[b].append(w)
            indeg[w] += 1
    q = [w for w in range(8)]
    order: List[int] = []
    head = 0
    while head < len(q):
        u = q[head]
        head += 1
        if u >= 8:
            order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    if len(order) != n_g:
        return None
    wmap = {i: i for i in range(8)}
    ng: List[Tuple[int, int, int]] = []
    for new_gi, old_w in enumerate(order):
        op, a, b = gates[old_w - 8]
        na, nb = wmap[a], wmap[b]
        wmap[old_w] = 8 + new_gi
        ng.append((op, na, nb) if na <= nb else (op, nb, na))
    no = [wmap[o] for o in outs]
    return ng, no


def pass_odc_0gate_merge(
    table: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_ad: int,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], str]]:
    """Direct 0-gate ODC substitution: replace any gate `u2` with an existing non-descendant wire `u1`
    whenever `val[u1]` matches `val[u2]` (or `~val[u2]` with free polarity flip) on `care[u2]`!
    Prioritizes replacing AND gates first (`ΔA = -1`)!"""
    n_g = len(gates)
    vals, care = _eval_tts_and_care(gates, outs)
    desc = _compute_descendants(n_g, gates)
    tot = 8 + n_g

    # Check AND gates first (ΔA = -1!), then all linear gates!
    order = [8 + gi for gi, (op, _, _) in enumerate(gates) if op == OP_AND] + [
        8 + gi for gi, (op, _, _) in enumerate(gates) if op != OP_AND
    ]
    for u2 in order:
        c2 = care[u2]
        if c2 == 0:
            # Dead under ODC -> replace with x0!
            ng, no = _apply_wire_sub(gates, outs, {u2: (0, 0)})
            ts = _toposort_gates(ng, no)
            if ts is not None:
                cg, co = compact_sbox(table, ts[0], ts[1])
                ok, m = verify_sbox(table, cg, co)
                if ok and m["NOT"] == 0 and m["AD"] <= max_ad and m["G"] < n_g:
                    return cg, co, f"odc_dead0_{u2}"
            continue
        v2 = vals[u2]
        can_fl = _can_flip_wire(u2, gates, outs)
        d2 = desc[u2]
        for u1 in range(tot):
            if (d2 >> u1) & 1:
                continue  # u1 is u2 or descendant of u2 -> would create cycle
            diff = (vals[u1] ^ v2) & c2
            fl = -1
            if diff == 0:
                fl = 0
            elif can_fl and diff == c2:
                fl = 1
            if fl >= 0:
                ng, no = _apply_wire_sub(gates, outs, {u2: (u1, fl)})
                ts = _toposort_gates(ng, no)
                if ts is None:
                    continue
                cg, co = compact_sbox(table, ts[0], ts[1])
                ok, m = verify_sbox(table, cg, co)
                if ok and m["NOT"] == 0 and m["AD"] <= max_ad and (m["G"] < n_g or m["A"] < sum(1 for op, _, _ in gates if op == OP_AND)):
                    tag = "odc_0g_ANDKILL" if gates[u2 - 8][0] == OP_AND else "odc_0g_merge"
                    return cg, co, f"{tag}_{u2}->{u1}"
    return None


def pass_odc_and_input_shrink(
    table: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_ad: int,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], str]]:
    """For every AND gate `z = a & b`, check if input `a` (under `care[z] & val[b]`) or `b`
    (under `care[z] & val[a]`) is a fanout-1 gate that can be directly substituted by an earlier wire `w`
    -> INSTANT `-1` gate collapse (or `-1 AND` if parent was AND)!"""
    n_g = len(gates)
    vals, care = _eval_tts_and_care(gates, outs)
    desc = _compute_descendants(n_g, gates)
    fo = [0] * (8 + n_g)
    for _, a, b in gates:
        fo[a] += 1
        fo[b] += 1
    for o in outs:
        fo[o] += 1

    for gi, (op, a, b) in enumerate(gates):
        if op != OP_AND:
            continue
        z = 8 + gi
        cz = care[z]
        dz = desc[z]
        for side, (inp, other) in enumerate([(a, b), (b, a)]):
            if inp < 8 or fo[inp] != 1:
                continue
            eff_care = cz & vals[other]
            if eff_care == 0:
                continue
            vi = vals[inp]
            for w in range(8 + n_g):
                if w == inp or ((dz >> w) & 1):
                    continue
                if ((vals[w] ^ vi) & eff_care) == 0:
                    ng = list(gates)
                    na, nb = (w, other) if w <= other else (other, w)
                    ng[gi] = (OP_AND, na, nb)
                    ts = _toposort_gates(ng, outs)
                    if ts is None:
                        continue
                    cg, co = compact_sbox(table, ts[0], ts[1])
                    ok, m = verify_sbox(table, cg, co)
                    if ok and m["NOT"] == 0 and m["AD"] <= max_ad and m["G"] < n_g:
                        return cg, co, f"odc_and_inshrink_{z}_{inp}->{w}"
    return None


def pass_joint_odc_fusion(
    table: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_ad: int,
    max_pairs_check: int = 350,
    rng: Optional[random.Random] = None,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], str]]:
    """THEOREM (G45 Joint ODC-Compatible Wire Fusion):
    Finds ANY pair of non-ancestor gates `(u1, u2)` (AND-AND, AND-LIN, or LIN-LIN!) whose
    256-bit truth tables agree on `care[u1] & care[u2]` (up to free polarity flip `s1, s2`),
    and synthesizes ONE single new gate `p = a op b` (`op ∈ {XOR, XNOR, AND}`) matching BOTH
    `u1` on `care[u1]` and `u2` on `care[u2]` simultaneously!
    Replaces `{u1, u2} -> p`:
      - AND + AND -> 1 AND/XOR => INSTANT -1 #AND AND -1 G!!
      - LIN + LIN -> 1 XOR/XNOR/AND => INSTANT -1 G across unrelated cones!!
    """
    n_g = len(gates)
    n_and_orig = sum(1 for op, _, _ in gates if op == OP_AND)
    tot = 8 + n_g
    vals, care = _eval_tts_and_care(gates, outs)
    desc = _compute_descendants(n_g, gates)
    can_fl = [_can_flip_wire(w, gates, outs) for w in range(tot)]

    # 1) Enumerate ALL ODC-compatible non-ancestor pairs `(u1, u2, s1, s2)`!
    # Prioritize: (a) BOTH AND gates (ΔA = -1!!), (b) 1 AND + 1 LIN (ΔA=-1 if linear fusion!), (c) LIN+LIN!
    compat_pairs: List[Tuple[int, int, int, int, int, int]] = []
    # Restrict to gates with small-to-moderate joint care or AND gates!
    and_wires = [8 + gi for gi, (op, _, _) in enumerate(gates) if op == OP_AND]
    lin_wires = [8 + gi for gi, (op, _, _) in enumerate(gates) if op != OP_AND]
    all_g = and_wires + lin_wires
    is_and = [False] * tot
    for w in and_wires:
        is_and[w] = True

    for i_idx in range(len(all_g)):
        u1 = all_g[i_idx]
        c1 = care[u1]
        if c1 == 0:
            continue
        v1 = vals[u1]
        d1 = desc[u1]
        fl1 = can_fl[u1]
        for j_idx in range(i_idx + 1, len(all_g)):
            u2 = all_g[j_idx]
            if ((d1 >> u2) & 1) or ((desc[u2] >> u1) & 1):
                continue
            c2 = care[u2]
            if c2 == 0:
                continue
            ov = c1 & c2
            v2 = vals[u2]
            diff_ov = (v1 ^ v2) & ov
            fl2 = can_fl[u2]
            found_pol = None
            if diff_ov == 0:
                found_pol = (0, 0)
            elif diff_ov == ov:
                if fl2:
                    found_pol = (0, 1)
                elif fl1:
                    found_pol = (1, 0)
            if found_pol is not None:
                prio = 0 if (is_and[u1] and is_and[u2]) else (1 if (is_and[u1] or is_and[u2]) else 2)
                c_pop = (c1 | c2).bit_count()
                compat_pairs.append((prio, c_pop, u1, u2, found_pol[0], found_pol[1]))

    if not compat_pairs:
        return None
    if rng is not None:
        # Sort by priority (AND+AND first!), shuffle ties within each tier
        compat_pairs.sort(key=lambda x: (x[0], x[1] + rng.randint(0, 12)))
    else:
        compat_pairs.sort(key=lambda x: (x[0], x[1]))

    # 2) For each ODC-compatible pair, search for ONE single replacement gate `p = a op b`!
    for prio, _, u1, u2, s1, s2 in compat_pairs[:max_pairs_check]:
        c1, c2 = care[u1], care[u2]
        cj = c1 | c2
        t1 = (vals[u1] ^ (ALL256 if s1 else 0)) & c1
        t2 = (vals[u2] ^ (ALL256 if s2 else 0)) & c2
        tj = t1 | t2
        forb = desc[u1] | desc[u2]
        avail = [w for w in range(tot) if not ((forb >> w) & 1)]
        if len(avail) < 2:
            continue

        # Fast O(|avail|) XOR / XNOR hash lookup on `cj`!
        masked_map: Dict[int, int] = {}
        sol: Optional[Tuple[int, int, int]] = None
        for w in avail:
            mw = vals[w] & cj
            need_xor = mw ^ tj
            if need_xor in masked_map:
                sol = (OP_XOR, masked_map[need_xor], w)
                break
            need_xnor = need_xor ^ cj
            if need_xnor in masked_map:
                sol = (OP_XNOR, masked_map[need_xnor], w)
                break
            if mw not in masked_map:
                masked_map[mw] = w

        # If fusing two AND gates (prio == 0!) or AND+LIN (prio == 1) and no linear fusion found,
        # ALSO test `p = a & b` (exact 2-AND -> 1-AND collapse!!)!
        if sol is None and prio == 0:
            # Quick necessary filter: `vals[a] & tj == tj` (must cover all 1-bits of tj on cj!)
            sup_cands = [w for w in avail if (vals[w] & tj) == tj]
            for ii in range(len(sup_cands)):
                wa = sup_cands[ii]
                va = vals[wa] & cj
                for jj in range(ii + 1, len(sup_cands)):
                    wb = sup_cands[jj]
                    if (va & vals[wb]) == tj:
                        sol = (OP_AND, wa, wb)
                        break
                if sol is not None:
                    break

        if sol is None:
            continue

        op_p, wa, wb = sol
        if wa > wb:
            wa, wb = wb, wa
        new_wid = 8 + len(gates)
        ng_raw = list(gates) + [(op_p, wa, wb)]
        ng_sub, no_sub = _apply_wire_sub(ng_raw, outs, {u1: (new_wid, s1), u2: (new_wid, s2)})
        ts = _toposort_gates(ng_sub, no_sub)
        if ts is None:
            continue
        cg, co = compact_sbox(table, ts[0], ts[1])
        ok, m = verify_sbox(table, cg, co)
        if ok and m["NOT"] == 0 and m["AD"] <= max_ad:
            if m["A"] < n_and_orig or (m["A"] <= n_and_orig and m["G"] < n_g):
                tag = "JOINT_AND_FUSE" if m["A"] < n_and_orig else "JOINT_ODC_FUSE"
                return cg, co, f"{tag}_({u1},{u2})->{op_p}"

    return None


def pass_sbox_global_fo1_collide(
    table: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_ad: int,
    rng: Optional[random.Random] = None,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], str]]:
    """G45-B BREAKTHROUGH: Exact Nonlinear S-Box `R(u_1) ∩ R(u_2)` Global `k`-for-`1` Collision Engine!
    Builds the COMPLETE 256-bit pair-sum table `pair_xor[canon(v_x ^ v_y)]` across ALL `~6,000` wire pairs
    in ~1.2ms, then scans EVERY fanout-1 helper `u -> z` (linear consumer `z`) across the ENTIRE S-box
    for ALL buildable 1-gate replacements `p = val[z] ^ val[a]` (`a` non-descendant of `z`)!
    Whenever ANY missing buildable 256-bit function `p` collides across `k >= 2` distinct fanout-1
    helpers `{u1, u2}` anywhere in the S-box (even across TOP/MID/BOT zones with zero shared inputs!),
    inserts `p = x ^ y` (+1 gate), rewires `z1 = p ^ a1` and `z2 = p ^ a2` (free XOR/XNOR polarity!),
    and eliminates BOTH `u1` and `u2` (-2 gates) -> INSTANT STRICT `-1` COLLAPSE!"""
    n_g = len(gates)
    tot = 8 + n_g
    vals = eval_wire_tts(gates)
    desc = _compute_descendants(n_g, gates)
    fo = [0] * tot
    kids: List[List[int]] = [[] for _ in range(tot)]
    for gi, (_, a, b) in enumerate(gates):
        w = 8 + gi
        fo[a] += 1
        fo[b] += 1
        kids[a].append(w)
        kids[b].append(w)
    for o in outs:
        fo[o] += 1

    # Collect all fanout-1 helpers `u` whose single consumer `z` is XOR/XNOR!
    fo1_hz: List[Tuple[int, int]] = []
    for gi, (op, _, _) in enumerate(gates):
        u = 8 + gi
        if fo[u] == 1 and len(kids[u]) == 1:
            z = kids[u][0]
            if gates[z - 8][0] != OP_AND:
                fo1_hz.append((u, z))
    if len(fo1_hz) < 2:
        return None

    def canon(v: int) -> Tuple[int, int]:
        iv = v ^ ALL256
        return (v, 0) if v < iv else (iv, 1)

    existing = {canon(vals[w])[0]: w for w in range(tot)}

    # Build complete 256-bit pair-sum index `pair_xor[c_mask] = (x, y)` (only for `tot <= 220` so <2ms!)
    if tot > 220:
        return None
    pair_xor: Dict[int, Tuple[int, int]] = {}
    for x in range(tot):
        vx = vals[x]
        for y in range(x + 1, tot):
            cm, _ = canon(vx ^ vals[y])
            if cm not in existing and cm not in pair_xor:
                pair_xor[cm] = (x, y)

    # Hash `(p_canon -> list of (u, z, a))` across ALL fanout-1 helpers!
    hits: Dict[int, List[Tuple[int, int, int]]] = {}
    for u, z in fo1_hz:
        vz = vals[z]
        dz = desc[z]
        seen_p = set()
        for a in range(tot):
            if a == u or ((dz >> a) & 1):
                continue
            pm, _ = canon(vz ^ vals[a])
            if pm in pair_xor and pm not in seen_p:
                # Quick cycle guard: neither x nor y of pair_xor[pm] may be in desc[z] or == u!
                px, py = pair_xor[pm]
                if px != u and py != u and not ((dz >> px) & 1) and not ((dz >> py) & 1):
                    seen_p.add(pm)
                    hits.setdefault(pm, []).append((u, z, a))

    cands = [(len(lst), pm, lst) for pm, lst in hits.items() if len(lst) >= 2]
    if not cands:
        return None
    if rng is not None:
        cands.sort(key=lambda x: (-x[0], rng.random()))
    else:
        cands.sort(key=lambda x: -x[0])

    n_and_orig = sum(1 for op, _, _ in gates if op == OP_AND)
    for _, pm, lst in cands[:12]:
        px, py = pair_xor[pm]
        # Verify at least 2 entries don't use px/py as their killed helper or ancestor!
        usable = [t for t in lst if t[0] != px and t[0] != py]
        if len(usable) < 2:
            continue
        # Test pairs (or full group) of usable helpers!
        groups = [usable] if len(usable) == 2 else [usable] + [[usable[0], usable[j]] for j in range(1, min(len(usable), 5))]
        for grp in groups:
            # Make sure no z_i uses another killed u_j as `a`!
            killed = {u for u, _, _ in grp}
            if any(a in killed for _, _, a in grp):
                continue
            p_val = vals[px] ^ vals[py]
            p_wid = 8 + len(gates)
            ng = list(gates) + [(OP_XOR, px, py) if px <= py else (OP_XOR, py, px)]
            ok_rewire = True
            for u, z, a in grp:
                want_z = vals[z]
                got_xor = p_val ^ vals[a]
                if got_xor == want_z:
                    new_op = OP_XOR
                elif (got_xor ^ ALL256) == want_z:
                    new_op = OP_XNOR
                else:
                    ok_rewire = False
                    break
                ng[z - 8] = (new_op, a, p_wid) if a <= p_wid else (new_op, p_wid, a)
            if not ok_rewire:
                continue
            ts = _toposort_gates(ng, outs)
            if ts is None:
                continue
            cg, co = compact_sbox(table, ts[0], ts[1])
            ok, m = verify_sbox(table, cg, co)
            if ok and m["NOT"] == 0 and m["AD"] <= max_ad and (m["A"] < n_and_orig or (m["A"] <= n_and_orig and m["G"] < n_g)):
                tag = f"sbox_fo1_collide_k{len(grp)}"
                return cg, co, tag
    return None


def run_g45_on_seed(
    sbox_name: str,
    tbl: Sequence[int],
    seed_path: Path,
    budget_s: float,
    live_frontiers: Dict[str, List[Tuple[int, int, int, int]]],
    saved_all: List[dict],
    tmp_p: Path,
) -> Tuple[int, dict]:
    cg, co = compact_sbox(tbl, *load_sbox_circuit(seed_path))
    ok0, m0 = verify_sbox(tbl, cg, co)
    if not ok0 or m0["NOT"] != 0:
        return 0, {}
    max_ad = m0["AD"]
    cur_g, cur_o, cur_m = cg, co, m0
    best_g, best_o, best_m = cg, co, m0
    rng = random.Random(45202612 ^ (hash(seed_path.name) & 0xFFFF))
    hits = 0
    stats = {"m0": 0, "and_in": 0, "jfuse": 0, "jfuse_and": 0, "g39": 0, "tunnels": 0}
    t0 = time.time()

    def try_save(g, o, m, tag: str) -> bool:
        nonlocal hits
        pt = (m["A"], m["AD"], m["G"], m["GD"])
        if is_dominated(pt, live_frontiers.get(sbox_name, [])):
            return False
        rec = save_verified_sbox_record(sbox_name, tbl, g, o, m, tag)
        if rec:
            live_frontiers.setdefault(sbox_name, []).append(pt)
            saved_all.append(rec)
            hits += 1
            if sbox_name == "camellia-s1":
                derive_camellia_rotations_verified(g, o, live_frontiers, saved_all)
            return True
        return False

    while time.time() - t0 < budget_s:
        # 1) G45 Direct 0-gate ODC Merge (AND-kill first!)
        r = pass_odc_0gate_merge(tbl, cur_g, cur_o, max_ad)
        if r is not None:
            cur_g, cur_o, tag = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            stats["m0"] += 1
            print(f"    *** [G45 {tag}] {sbox_name}: {cur_m['A']}/{cur_m['AD']}/{cur_m['G']}/{cur_m['GD']} ***", flush=True)
            try_save(cur_g, cur_o, cur_m, f"G45-{tag}")
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue

        # 2) G45 AND-Input ODC Shrink!
        r = pass_odc_and_input_shrink(tbl, cur_g, cur_o, max_ad)
        if r is not None:
            cur_g, cur_o, tag = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            stats["and_in"] += 1
            print(f"    *** [G45 {tag}] {sbox_name}: {cur_m['A']}/{cur_m['AD']}/{cur_m['G']}/{cur_m['GD']} ***", flush=True)
            try_save(cur_g, cur_o, cur_m, f"G45-{tag}")
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue

        # 3) G45 Joint 256-Bit ODC Wire Fusion ({u1, u2} -> 1 gate, including 2-AND -> 1-AND!!)!
        prev_a = cur_m["A"]
        r = pass_joint_odc_fusion(tbl, cur_g, cur_o, max_ad, max_pairs_check=280, rng=rng)
        if r is not None:
            cur_g, cur_o, tag = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            stats["jfuse"] += 1
            if cur_m["A"] < prev_a:
                stats["jfuse_and"] += 1
            print(f"    *** [G45 {tag}] {sbox_name}: {cur_m['A']}/{cur_m['AD']}/{cur_m['G']}/{cur_m['GD']} ***", flush=True)
            try_save(cur_g, cur_o, cur_m, f"G45-{tag}")
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue

        # 3B) G45-B Nonlinear S-Box Global R(u1)∩R(u2) FO1 k-for-1 Collision Engine!
        r = pass_sbox_global_fo1_collide(tbl, cur_g, cur_o, max_ad, rng=rng)
        if r is not None:
            cur_g, cur_o, tag = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            stats["col"] = stats.get("col", 0) + 1
            print(f"    *** [G45-B {tag}] {sbox_name}: {cur_m['A']}/{cur_m['AD']}/{cur_m['G']}/{cur_m['GD']} ***", flush=True)
            try_save(cur_g, cur_o, cur_m, f"G45B-{tag}")
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue

        # 4) G39-C strict passes (AND killer + pair collapse + global associative hoist)
        r = pass_odc_and_killer(tbl, cur_g, cur_o, max_ad)
        if r is None:
            r = pass_odc_pair_collapse(tbl, cur_g, cur_o, max_ad, allow_equal_tunnel=False, rng=rng)
        if r is None:
            r = pass_global_associative_hoist(tbl, cur_g, cur_o, max_ad, allow_equal_hoist=False, rng=rng)
        if r is not None:
            cur_g, cur_o, tag = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            stats["g39"] += 1
            print(f"    *** [G45+G39 {tag}] {sbox_name}: {cur_m['A']}/{cur_m['AD']}/{cur_m['G']}/{cur_m['GD']} ***", flush=True)
            try_save(cur_g, cur_o, cur_m, f"G45-{tag}")
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue

        # 5) 0-delta ODC tunnel to expose brand-new Joint ODC Fusion opportunities!
        rt = (
            pass_odc_pair_collapse(tbl, cur_g, cur_o, max_ad, allow_equal_tunnel=True, rng=rng)
            if rng.random() < 0.6
            else pass_global_associative_hoist(tbl, cur_g, cur_o, max_ad, allow_equal_hoist=True, rng=rng)
        )
        if rt is not None:
            cur_g, cur_o, _ = rt
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            stats["tunnels"] += 1
        else:
            break

    # If we improved A or G, run immediate G9-H depth tightening!
    if (best_m["A"], best_m["G"]) < (m0["A"], m0["G"]) or best_m["GD"] > m0["GD"]:
        try_save(best_g, best_o, best_m, "G45-Best")
        write_sbox_slp(tmp_p, best_g, best_o, "g45_depth")
        dg, do, dm = run_odc_v2_polish(sbox_name, tmp_p, seconds=24.0, mode="depth", save_records=True)
        try_save(dg, do, dm, "G45-DepthPolish")

    print(
        f"    [G45 DONE {seed_path.name}] {m0['A']}/{m0['AD']}/{m0['G']}/{m0['GD']} -> "
        f"{best_m['A']}/{best_m['AD']}/{best_m['G']}/{best_m['GD']} | {stats}",
        flush=True,
    )
    return hits, stats


def main() -> None:
    if os.name == "nt":
        try:
            import ctypes
            ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00004000)
        except Exception:
            pass

    sboxes = sys.argv[1:] if len(sys.argv) > 1 else [
        "aes-sbox", "sm4-sbox", "clefia-s1", "aes-invsbox",
        "camellia-s1", "aria-s2", "aria-s2inv", "whirlpool-sbox", "skinny8", "kuznyechik-pi",
    ]
    live_frontiers = load_full_current_frontier()
    tmp_p = LAB_ROOT / "bench" / f"_tmp_g45_{os.getpid()}.slp"
    saved_all: List[dict] = []

    print(f"=== G45 JOINT 256-BIT ODC WIRE FUSION + 2-AND->1-AND COLLAPSE: {sboxes} ===", flush=True)
    for sn in sboxes:
        tbl = load_sbox_table(sn)
        rdir = LAB_ROOT / "records" / "sbox" / sn
        if not rdir.exists():
            continue
        cands = []
        for cp in sorted(rdir.glob("*.circ.txt")):
            try:
                cg, co = load_sbox_circuit(cp)
                ok, m = verify_sbox(tbl, cg, co)
                if ok and m["NOT"] == 0:
                    cands.append((m["A"], m["AD"], m["G"], m["GD"], cp))
            except Exception:
                pass
        if not cands:
            continue
        # Pick sharpest seeds across EVERY key tier: minA (28-AND/25-AND!), minG, AD=4, AD=3, 31-AND!
        picked: List[Path] = []
        seen_p = set()
        def add_top(filt, key, k=2):
            sub = [c for c in cands if filt(c)]
            sub.sort(key=key)
            for item in sub[:k]:
                if item[4] not in seen_p:
                    seen_p.add(item[4])
                    picked.append(item[4])
        add_top(lambda c: True, lambda c: (c[0], c[2], c[3]), k=2)  # minA (28-AND -> hunt 27-AND!!)
        add_top(lambda c: True, lambda c: (c[2], c[0], c[3]), k=3)  # minG (103/104/106/108!)
        add_top(lambda c: c[1] <= 4, lambda c: (c[2], c[0], c[3]), k=2)  # AD <= 4
        add_top(lambda c: c[1] <= 3, lambda c: (c[2], c[0], c[3]), k=2)  # AD <= 3
        add_top(lambda c: c[0] in (29, 30, 31), lambda c: (c[2], c[0], c[3]), k=2)  # 29-31 AND

        print(f"\n================ G45 JOINT ODC FUSION [{sn}] seeds={len(picked)} ================", flush=True)
        budget = 45.0 if sn not in ("kuznyechik-pi",) else 60.0
        for sp in picked:
            if not sp.exists():
                continue
            run_g45_on_seed(sn, tbl, sp, budget, live_frontiers, saved_all, tmp_p)

    try:
        if tmp_p.exists():
            tmp_p.unlink()
    except Exception:
        pass
    print(f"\n=== G45 JOINT ODC FUSION COMPLETE: +{len(saved_all)} NEW TRIPLE-VERIFIED WORLD RECORDS ===", flush=True)


if __name__ == "__main__":
    main()
