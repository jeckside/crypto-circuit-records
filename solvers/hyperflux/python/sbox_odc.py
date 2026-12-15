"""Exact 256-bit Observability Don't-Care (ODC) optimization passes for 8-bit S-box circuits.

Operates in the zero-NOT {AND, XOR, XNOR} basis and implements:
  - Exact bit-parallel 256-bit observability care-set computation (compute_exact_care_sets)
  - Fanout-1 ODC pair collapse (pass_odc_pair_collapse)
  - Non-local associative pivot hoisting across linear gates (pass_global_associative_hoist)
  - Direct 0-gate ODC wire substitution (pass_odc_0gate_merge)
  - AND-gate input ODC shrinking (pass_odc_and_input_shrink)
  - Joint ODC-compatible wire fusion (pass_joint_odc_fusion)
  - Global nonlinear FO1/FO2 intersection collapse (pass_sbox_global_fo1_collide)
"""
from __future__ import annotations

import random
from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Set, Tuple

from sbox_core import (
    MASK256,
    OP_AND,
    OP_XNOR,
    OP_XOR,
    compact_sbox,
    verify_sbox,
)

ALL256 = MASK256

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


def compute_exact_care_sets(
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    tts: Sequence[int],
) -> List[int]:
    """Compute exact 256-bit observability care-set `care[w]` for EVERY wire `w = 0..8+G-1`!
    `care[w]` bit x is 1 iff flipping wire `w` on input x flips AT LEAST ONE S-box output bit `y_0..y_7`.
    Exact bit-parallel evaluation: ~1.5 ms for a 130-gate S-box!
    """
    n_in = 8
    n_g = len(gates)
    n_tot = n_in + n_g
    out_set = set(outs)
    care = [0] * n_tot
    base_out_tts = [tts[o] for o in outs]

    # Exact forward toggle propagation for each internal wire `w` (100% exact even with reconvergent fanout!)
    # Only propagate through descendants of `w`!
    kids: List[List[int]] = [[] for _ in range(n_tot)]
    for gi, (_, a, b) in enumerate(gates):
        w = n_in + gi
        kids[a].append(w)
        kids[b].append(w)

    for w in range(n_in, n_tot):
        if w in out_set:
            care[w] = MASK256
            continue
        # Propagate flipped `w` forward in topological index order!
        sim = list(tts)
        sim[w] ^= MASK256
        # Only need to re-evaluate gates `gi > w - n_in` whose inputs changed
        changed = {w}
        for gi in range(w - n_in + 1, n_g):
            op, a, b = gates[gi]
            if a in changed or b in changed:
                ta, tb = sim[a], sim[b]
                if op == OP_AND:
                    nv = ta & tb
                elif op == OP_XOR:
                    nv = ta ^ tb
                else:
                    nv = (ta ^ tb) ^ MASK256
                wid = n_in + gi
                if nv != tts[wid]:
                    sim[wid] = nv
                    changed.add(wid)
        c_mask = 0
        for oi, o in enumerate(outs):
            if o in changed:
                c_mask |= sim[o] ^ base_out_tts[oi]
        care[w] = c_mask
    return care


def wire_ad_depths(gates: Sequence[Tuple[int, int, int]]) -> List[int]:
    n_in = 8
    ad = [0] * (n_in + len(gates))
    for gi, (op, a, b) in enumerate(gates):
        ad[n_in + gi] = max(ad[a], ad[b]) + (1 if op == OP_AND else 0)
    return ad


def pass_odc_pair_collapse(
    tbl: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_ad: int,
    allow_equal_tunnel: bool = False,
    rng: Optional[random.Random] = None,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], str]]:
    """Exact 256-Bit ODC Fanout-1 Pair Collapse + ODC Single-Wire Alias Collapse!
    Checks EVERY gate `z`:
      (A) Single-wire ODC collapse: does `z` match an existing earlier wire `w` on `care[z]`? -> `-1` (or `-2`!)
      (B) Fanout-1 pair collapse: if `z` has a fanout-1 parent `u`, does ANY earlier non-descendant
          pair `(p, q)` under `{XOR, XNOR, AND}` match `tt[z]` on `care[z]` (with `ad <= max_ad` and
          no increase in `#AND`)? -> `u` DIES -> INSTANT `-1` GATE (or `-1` AND!) COLLAPSE!
      (C) Optional `allow_equal_tunnel`: find a novel `0`-delta ODC-equivalent rewire `(p, q)` for `z`
          that changes `z`'s parents (unlocking fresh associative hoists on the next step!).
    """
    n_in = 8
    n_g = len(gates)
    n_tot = n_in + n_g
    tts = eval_wire_tts(gates)
    care = compute_exact_care_sets(gates, outs, tts)
    desc = descendants_map(n_in, gates)
    ad = wire_ad_depths(gates)
    out_set = set(outs)

    fanout = [0] * n_tot
    for _, a, b in gates:
        fanout[a] += 1
        fanout[b] += 1
    for o in outs:
        fanout[o] += 1

    # (A) Check instant single-wire ODC alias (rewire `z -> w` directly -> kills `z` + any fanout-1 parents!)
    for gi in range(n_g):
        z = n_in + gi
        cz = care[z]
        tz_c = tts[z] & cz
        for w in range(n_tot):
            if w == z or w in desc[z]:
                continue
            if (tts[w] & cz) == tz_c:
                # Rewire every consumer of `z` to `w`!
                defs = {n_in + k: gates[k] for k in range(n_g)}
                for nid in list(defs.keys()):
                    op, a, b = defs[nid]
                    na = w if a == z else a
                    nb = w if b == z else b
                    if na != a or nb != b:
                        defs[nid] = (op, na, nb)
                new_outs = [w if o == z else o for o in outs]
                res = _topo_compact_verify(tbl, n_in, defs, new_outs)
                if res is not None:
                    cg, co = res
                    ok, m = verify_sbox(tbl, cg, co)
                    if ok and m["NOT"] == 0 and m["AD"] <= max_ad and len(cg) < n_g:
                        return cg, co, f"odc_alias_{z}_{w}"

    # (B) Fanout-1 Pair Collapse (`(u, z) -> 1 gate`)!
    # Also collect `0`-delta ODC tunnel candidates if requested!
    tunnel_cands: List[Tuple[int, int, int, int]] = []  # (z, op, p, q)

    z_order = list(range(n_g))
    if rng is not None:
        rng.shuffle(z_order)

    for gi in z_order:
        z = n_in + gi
        z_op, za, zb = gates[gi]
        u_fo1 = [x for x in (za, zb) if x >= n_in and fanout[x] == 1 and x not in out_set]
        if not u_fo1 and not allow_equal_tunnel:
            continue

        cz = care[z]
        tz_c = tts[z] & cz
        nz_c = (tts[z] ^ MASK256) & cz
        forbidden = desc[z] | {z} | set(u_fo1)

        # Valid candidate input wires `p` (excluding `z`, its descendants, and the fanout-1 parent we want to kill!)
        valid_w = [w for w in range(n_tot) if w not in forbidden]
        # O(V) hash table for exact XOR / XNOR match under `care[z]`!
        masked_map: Dict[int, int] = {}
        for w in valid_w:
            mw = tts[w] & cz
            # Check XOR: mw ^ mp == tz_c  =>  mp == mw ^ tz_c
            need_xor = mw ^ tz_c
            if need_xor in masked_map:
                p = masked_map[need_xor]
                if not (z_op == OP_XOR and {p, w} == {za, zb}):
                    if u_fo1:
                        defs = {n_in + k: gates[k] for k in range(n_g)}
                        defs[z] = (OP_XOR, p, w)
                        res = _topo_compact_verify(tbl, n_in, defs, outs)
                        if res is not None:
                            cg, co = res
                            ok, m = verify_sbox(tbl, cg, co)
                            if ok and m["NOT"] == 0 and m["AD"] <= max_ad and len(cg) < n_g:
                                return cg, co, f"odc_fo1_xor_{z}"
                    elif allow_equal_tunnel and ad[p] <= ad[z] and ad[w] <= ad[z]:
                        tunnel_cands.append((z, OP_XOR, p, w))
            # Check XNOR: ~(mw ^ mp) == tz_c  =>  mp == mw ^ nz_c
            need_xnor = mw ^ nz_c
            if need_xnor in masked_map:
                p = masked_map[need_xnor]
                if not (z_op == OP_XNOR and {p, w} == {za, zb}):
                    if u_fo1:
                        defs = {n_in + k: gates[k] for k in range(n_g)}
                        defs[z] = (OP_XNOR, p, w)
                        res = _topo_compact_verify(tbl, n_in, defs, outs)
                        if res is not None:
                            cg, co = res
                            ok, m = verify_sbox(tbl, cg, co)
                            if ok and m["NOT"] == 0 and m["AD"] <= max_ad and len(cg) < n_g:
                                return cg, co, f"odc_fo1_xnor_{z}"
                    elif allow_equal_tunnel and ad[p] <= ad[z] and ad[w] <= ad[z]:
                        tunnel_cands.append((z, OP_XNOR, p, w))
            if mw not in masked_map:
                masked_map[mw] = w

        # Also check AND pair `(p & q)` ONLY if `z_op == OP_AND` OR a killed `u_fo1` is an `OP_AND` (never increase #AND!)
        can_use_and = (z_op == OP_AND) or any(gates[u - n_in][0] == OP_AND for u in u_fo1)
        if can_use_and and u_fo1:
            # Restrict to wires that cover `tz_c` (`(tts[w] & tz_c) == tz_c`)! Huge speedup (~5..15 wires!)
            sup_w = [w for w in valid_w if (tts[w] & tz_c) == tz_c and ad[w] + 1 <= max_ad]
            for i in range(len(sup_w)):
                p = sup_w[i]
                tp = tts[p] & cz
                for j in range(i + 1, len(sup_w)):
                    q = sup_w[j]
                    if (tp & tts[q]) == tz_c:
                        defs = {n_in + k: gates[k] for k in range(n_g)}
                        defs[z] = (OP_AND, p, q)
                        res = _topo_compact_verify(tbl, n_in, defs, outs)
                        if res is not None:
                            cg, co = res
                            ok, m = verify_sbox(tbl, cg, co)
                            if ok and m["NOT"] == 0 and m["AD"] <= max_ad and len(cg) < n_g:
                                return cg, co, f"odc_fo1_and_{z}"

    if allow_equal_tunnel and tunnel_cands:
        if rng is not None:
            rng.shuffle(tunnel_cands)
        for z, op, p, q in tunnel_cands[:6]:
            defs = {n_in + k: gates[k] for k in range(n_g)}
            defs[z] = (op, p, q)
            res = _topo_compact_verify(tbl, n_in, defs, outs)
            if res is not None:
                cg, co = res
                ok, m = verify_sbox(tbl, cg, co)
                if ok and m["NOT"] == 0 and m["AD"] <= max_ad and len(cg) <= n_g:
                    return cg, co, f"odc_tunnel_{z}"
    return None


def pass_global_associative_hoist(
    tbl: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outs: Sequence[int],
    max_ad: int,
    allow_equal_hoist: bool = False,
    rng: Optional[random.Random] = None,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], str]]:
    """Global O(G) Non-Local k-Way Associative Pivot-Hoisting across ALL linear zones of an S-Box!
    Enumerates every associative re-grouping `z = (a op1 b) op2 v -> (a ^ v) op2' b` (up to exact
    XOR/XNOR polarity!) for fanout-1 linear parents `u`, groups identical canonical pivot truth tables
    `canon(tt) = min(tt, ~tt)` across the ENTIRE DAG, and applies:
      - Tier 1: Existing `pm` killing `k >= 1` fanout-1 parents -> INSTANT `-k` gate collapse!
      - Tier 2: Missing `pm` shared by `k >= 2` distant fanout-1 parents -> inject 1 wire `pm`,
                rewire all `k` gates -> INSTANT `-(k-1)` gate collapse!
      - Tier 3 (if `allow_equal_hoist`): `0`-delta global associative re-parenthesization!
    """
    n_in = 8
    n_g = len(gates)
    n_tot = n_in + n_g
    tts = eval_wire_tts(gates)
    desc = descendants_map(n_in, gates)
    out_set = set(outs)

    fanout = [0] * n_tot
    for _, a, b in gates:
        fanout[a] += 1
        fanout[b] += 1
    for o in outs:
        fanout[o] += 1

    # Map canonical truth table -> existing wire `(wire_id, is_negated)`
    canon_to_wire: Dict[int, Tuple[int, bool]] = {}
    for w, t in enumerate(tts):
        nt = t ^ MASK256
        if t <= nt:
            canon_to_wire.setdefault(t, (w, False))
        else:
            canon_to_wire.setdefault(nt, (w, True))

    # Group associative hoist entries by `canon_pm`:
    # entry = `(z, u_kill, p1, p2, rem_wire, flip_parity)` where `z = (p1 ^ p2) ^ rem_wire ^ flip_parity`
    groups: Dict[int, List[Tuple[int, int, int, int, int, int]]] = defaultdict(list)

    for gi in range(n_g):
        z = n_in + gi
        z_op, zu, zv = gates[gi]
        if z_op not in (OP_XOR, OP_XNOR):
            continue
        z_flip = 1 if z_op == OP_XNOR else 0

        for u, v in ((zu, zv), (zv, zu)):
            if u < n_in or fanout[u] != 1 or u in out_set:
                continue
            u_op, a, b = gates[u - n_in]
            if u_op not in (OP_XOR, OP_XNOR):
                continue
            tot_flip = z_flip ^ (1 if u_op == OP_XNOR else 0)
            for p1, rem in ((a, b), (b, a)):
                pm_tt = tts[p1] ^ tts[v]
                if pm_tt == 0 or pm_tt == MASK256:
                    continue
                cpm = min(pm_tt, pm_tt ^ MASK256)
                groups[cpm].append((z, u, p1, v, rem, tot_flip))

    # Score candidate groups!
    scored: List[Tuple[int, int, bool, List[Tuple[int, int, int, int, int, int]]]] = []
    for cpm, entries in groups.items():
        # Deduplicate by `u_kill`
        by_u: Dict[int, Tuple[int, int, int, int, int, int]] = {}
        for e in entries:
            by_u.setdefault(e[1], e)
        uniq = list(by_u.values())
        k = len(uniq)
        exists = cpm in canon_to_wire
        if exists:
            sc = 10_000 + k * 500
        elif k >= 2:
            sc = 5_000 + k * 500
        elif allow_equal_hoist:
            sc = 500 + (rng.randint(0, 99) if rng else 0)
        else:
            continue
        scored.append((sc, cpm, exists, uniq))

    scored.sort(key=lambda x: x[0], reverse=True)
    for sc, cpm, exists, uniq in scored[:12]:
        defs = {n_in + k: gates[k] for k in range(n_g)}
        next_id = n_tot

        if exists:
            pw, _ = canon_to_wire[cpm]
            # Check topological safety: `pw` must not be descendant of `z`
            ok_entries = [e for e in uniq if pw != e[0] and pw not in desc[e[0]]]
            if not ok_entries:
                continue
            pw_tt = tts[pw]
        else:
            # Build `pw = OP_XOR(p1, v)` from the earliest (lowest index) entry!
            uniq_s = sorted(uniq, key=lambda e: max(e[2], e[3]))
            _, _, bp1, bv, _, _ = uniq_s[0]
            pw = next_id
            next_id += 1
            defs[pw] = (OP_XOR, bp1, bv)
            pw_tt = tts[bp1] ^ tts[bv]
            ok_entries = [e for e in uniq_s if bp1 not in desc[e[0]] and bv not in desc[e[0]]]
            if len(ok_entries) < (1 if allow_equal_hoist else 2):
                continue

        # Rewire every compatible `z` to `(pw op_new rem)`!
        for z, u_kill, p1, v, rem, tot_flip in ok_entries:
            # Verify exact parity: `tts[z] == pw_tt ^ tts[rem] ^ need_flip`
            need_xnor = ((pw_tt ^ tts[rem]) ^ tts[z]) == MASK256
            if not need_xnor and (pw_tt ^ tts[rem]) != tts[z]:
                continue
            defs[z] = (OP_XNOR if need_xnor else OP_XOR, pw, rem)

        res = _topo_compact_verify(tbl, n_in, defs, outs)
        if res is not None:
            cg, co = res
            ok, m = verify_sbox(tbl, cg, co)
            if ok and m["NOT"] == 0 and m["AD"] <= max_ad:
                if len(cg) < n_g:
                    return cg, co, f"hoist_drop_k{len(ok_entries)}"
                if allow_equal_hoist and len(cg) == n_g and cg != list(gates):
                    return cg, co, f"hoist_eq_k{len(ok_entries)}"
    return None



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



