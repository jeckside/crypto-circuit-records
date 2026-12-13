#!/usr/bin/env python3
"""
Exact Dual-Mode SAT Window LNS (CaDiCaL 3.0 / Kissat 4.0) for AES S-Box & InvS-Box ({AND, XOR, XNOR}, #NOT = 0).

TWO EXACT SAT ENGINES IN ONE:
  Mode 1 (Affine Subspace-Projected Linear/XNOR SAT, K = 6..15 gates):
    - Excises pure {XOR, XNOR} windows anywhere in the S-Box (Zone_Top, Zone_Bot, or middle mixing layers),
      even across 14+ nonlinear AND inputs!
    - Projects 256-bit truth tables into their exact r-dim (r <= 20) affine GF(2) subspace (with constant-1
      bit on coordinate 0 so XNOR = XOR ^ 1_const!), harvesting ALL coset-0 surviving wires across the entire
      circuit!
    - Enforces EXACT Gate Depth (GD) and Multiplicative Depth (AD) bounds via unary thermometer variables!
  Mode 2 (Compressed Truth-Table Mixed Nonlinear {AND, XOR, XNOR} SAT, K = 4..9 gates):
    - Excises mixed windows crossing AND boundaries!
    - Quotients the 256-row truth table by equivalence classes of window inputs (C <= 64 rows), harvesting all
      surviving wires constant on those classes for free!
    - Jointly synthesizes {AND, XOR, XNOR} with strict #AND <= a_rem (or a_rem - 1!), AD <= AD_cap, GD <= GD_cap!

All accepted circuits are 100% exhaustively verified on all 256 inputs (0..255) and contain ZERO NOT gates
(so every improvement holds unconditionally under BOTH zero-NOT and NOT-permitted models!).
"""

from __future__ import annotations

import argparse
import json
import random
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from pysat.solvers import Cadical300, Cadical195, Kissat404

MASK256 = (1 << 256) - 1

# Gate op codes: 0=AND, 1=XOR, 2=XNOR
OP_AND = 0
OP_XOR = 1
OP_XNOR = 2
OP_STR = {OP_AND: "AND", OP_XOR: "XOR", OP_XNOR: "XNOR"}


# ---------------------------------------------------------------------------
# S-Box Spec, Circuit I/O, Exact 256-Input Eval, Compaction & Reparenting
# ---------------------------------------------------------------------------

def load_sbox_spec(json_path: str) -> Tuple[List[int], List[int]]:
    """Return (in_tt[0..7], out_tt[0..7]) in msb0 bit convention (x0 = bit 7, x7 = bit 0)."""
    data = json.loads(Path(json_path).read_text(encoding="utf-8"))
    table = data["table"] if isinstance(data, dict) and "table" in data else data
    assert len(table) == 256
    in_tt = [0] * 8
    out_tt = [0] * 8
    for x in range(256):
        y = table[x]
        for b in range(8):
            if (x >> (7 - b)) & 1:
                in_tt[b] |= (1 << x)
            if (y >> (7 - b)) & 1:
                out_tt[b] |= (1 << x)
    return in_tt, out_tt


def load_sbox_slp(path: str) -> Tuple[List[Tuple[int, int, int]], List[int]]:
    gates: List[Tuple[int, int, int]] = []
    out_map: Dict[int, int] = {}
    wire_map: Dict[str, int] = {f"x{i}": i for i in range(8)}
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln or ln.startswith("#") or ln.startswith("INPUTS"):
            continue
        if ln.startswith("OUTPUTS"):
            for oi, tok in enumerate(ln.split()[1:]):
                out_map[oi] = wire_map[tok]
            continue
        if "=" not in ln:
            continue
        lhs, rhs = [p.strip() for p in ln.split("=", 1)]
        op = None
        if "~^" in rhs:
            a_s, b_s = [p.strip() for p in rhs.split("~^", 1)]
            op = OP_XNOR
        elif "XNOR" in rhs:
            a_s, b_s = [p.strip() for p in rhs.split("XNOR", 1)]
            op = OP_XNOR
        elif "^" in rhs:
            a_s, b_s = [p.strip() for p in rhs.split("^", 1)]
            op = OP_XOR
        elif "XOR" in rhs:
            a_s, b_s = [p.strip() for p in rhs.split("XOR", 1)]
            op = OP_XOR
        elif "&" in rhs:
            a_s, b_s = [p.strip() for p in rhs.split("&", 1)]
            op = OP_AND
        elif "AND" in rhs:
            a_s, b_s = [p.strip() for p in rhs.split("AND", 1)]
            op = OP_AND
        if op is not None:
            a, b = wire_map[a_s], wire_map[b_s]
            wid = 8 + len(gates)
            gates.append((op, a, b) if a <= b else (op, b, a))
            wire_map[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
        else:
            wid = wire_map[rhs]
            wire_map[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
    outputs = [out_map[i] for i in range(8)]
    return gates, outputs


def save_sbox_slp(path: str, gates: List[Tuple[int, int, int]], outputs: List[int], comment: str = "") -> None:
    def wname(w: int) -> str:
        return f"x{w}" if w < 8 else f"t{w - 8}"
    lines = []
    if comment:
        lines.append(f"# {comment}")
    for gi, (op, a, b) in enumerate(gates):
        lines.append(f"t{gi} = {wname(a)} {OP_STR[op]} {wname(b)}")
    for oi, o in enumerate(outputs):
        lines.append(f"y{oi} = {wname(o)}")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def eval_sbox(
    gates: List[Tuple[int, int, int]],
    outputs: List[int],
    in_tt: List[int],
    out_tt: List[int],
) -> Tuple[bool, int, int, int, int, List[int], List[int], List[int]]:
    """Return (ok, A, AD, G, GD, tts, gds, ads)."""
    total = 8 + len(gates)
    tts = list(in_tt) + [0] * len(gates)
    gds = [0] * total
    ads = [0] * total
    a_cnt = 0
    for gi, (op, a, b) in enumerate(gates):
        w = 8 + gi
        if a < 0 or b < 0 or a >= w or b >= w or a == b:
            return False, 999, 999, 999, 999, tts, gds, ads
        ta, tb = tts[a], tts[b]
        if op == OP_AND:
            tts[w] = ta & tb
            ads[w] = max(ads[a], ads[b]) + 1
            a_cnt += 1
        elif op == OP_XOR:
            tts[w] = ta ^ tb
            ads[w] = max(ads[a], ads[b])
        else:
            tts[w] = (ta ^ tb) ^ MASK256
            ads[w] = max(ads[a], ads[b])
        gds[w] = max(gds[a], gds[b]) + 1
    if len(outputs) != 8:
        return False, 999, 999, 999, 999, tts, gds, ads
    max_gd = 0
    max_ad = 0
    for oi, ow in enumerate(outputs):
        if ow < 0 or ow >= total or tts[ow] != out_tt[oi]:
            return False, 999, 999, 999, 999, tts, gds, ads
        if gds[ow] > max_gd:
            max_gd = gds[ow]
        if ads[ow] > max_ad:
            max_ad = ads[ow]
    return True, a_cnt, max_ad, len(gates), max_gd, tts, gds, ads


def compact_sbox(
    gates: List[Tuple[int, int, int]],
    outputs: List[int],
    in_tt: List[int],
    out_tt: List[int],
) -> Tuple[List[Tuple[int, int, int]], List[int]]:
    """Exact DCE + exact duplicate-TT elimination (keeping (ad, gd)-dominating wire)."""
    total = 8 + len(gates)
    tts = list(in_tt) + [0] * len(gates)
    gds = [0] * total
    ads = [0] * total
    best_tt: Dict[int, List[Tuple[int, int, int]]] = {in_tt[i]: [(0, 0, i)] for i in range(8)}
    remap = list(range(total))
    new_gates: List[Tuple[int, int, int]] = []

    for gi, (op, a, b) in enumerate(gates):
        ra, rb = remap[a], remap[b]
        ta, tb = tts[ra], tts[rb]
        if op == OP_AND:
            tv = ta & tb
            ad = max(ads[ra], ads[rb]) + 1
        elif op == OP_XOR:
            tv = ta ^ tb
            ad = max(ads[ra], ads[rb])
        else:
            tv = (ta ^ tb) ^ MASK256
            ad = max(ads[ra], ads[rb])
        gd = max(gds[ra], gds[rb]) + 1
        # Check if an existing wire dominates (ad <= ad_new and gd <= gd_new)
        dom = None
        for e_ad, e_gd, e_w in best_tt.get(tv, []):
            if e_ad <= ad and e_gd <= gd:
                dom = e_w
                break
        if dom is not None:
            remap[8 + gi] = dom
        else:
            nw = 8 + len(new_gates)
            new_gates.append((op, ra, rb) if ra < rb else (op, rb, ra))
            tts[nw] = tv
            ads[nw] = ad
            gds[nw] = gd
            best_tt.setdefault(tv, []).append((ad, gd, nw))
            remap[8 + gi] = nw

    new_outs = [remap[o] for o in outputs]
    # DCE
    gc = len(new_gates)
    used = [False] * (8 + gc)
    stack = list(new_outs)
    for o in new_outs:
        used[o] = True
    while stack:
        u = stack.pop()
        if u >= 8:
            _, a, b = new_gates[u - 8]
            if not used[a]:
                used[a] = True
                stack.append(a)
            if not used[b]:
                used[b] = True
                stack.append(b)
    o2n = list(range(8)) + [-1] * gc
    fg: List[Tuple[int, int, int]] = []
    for gi, (op, a, b) in enumerate(new_gates):
        if used[8 + gi]:
            o2n[8 + gi] = 8 + len(fg)
            na, nb = o2n[a], o2n[b]
            fg.append((op, na, nb) if na < nb else (op, nb, na))
    fo = [o2n[o] for o in new_outs]
    return fg, fo


# ---------------------------------------------------------------------------
# GF(2) RREF over 256-bit truth tables (with constant-1 pinned at basis[0]!)
# ---------------------------------------------------------------------------

def gf2_affine_rref(vectors: List[int]) -> Tuple[List[int], List[int]]:
    """
    Build RREF basis of span({MASK256} U vectors) over GF(2)^256.
    We ALWAYS put MASK256 first (pivot bit 255 -> index 0), so coordinate bit 0 is the exact XNOR constant-1 bit!
    """
    basis: List[int] = [MASK256]
    pivots: List[int] = [255]
    for v in vectors:
        x = v
        for p, b in zip(pivots, basis):
            if (x >> p) & 1:
                x ^= b
        if x:
            p = x.bit_length() - 1
            for i in range(len(basis)):
                if (basis[i] >> p) & 1:
                    basis[i] ^= x
            basis.append(x)
            pivots.append(p)
    # Keep MASK256-derived pivot (index 0, pivot=255) FIRST; sort rest descending
    # Wait: after eliminating bit p from basis[0], basis[0] might no longer equal MASK256!
    # So instead of modifying basis[0] in-place, compute coord of MASK256 directly as `const_coord`!
    return pivots, basis


def gf2_reduce_256(v: int, pivots: List[int], basis: List[int]) -> Tuple[int, int]:
    x = v
    coord = 0
    for i, (p, b) in enumerate(zip(pivots, basis)):
        if (x >> p) & 1:
            x ^= b
            coord |= (1 << i)
    return x, coord


# ---------------------------------------------------------------------------
# MODE 1: Exact Affine {XOR, XNOR} Subspace-Projected SAT Window Solver
# ---------------------------------------------------------------------------

def solve_linear_xnor_sat(
    base_coords: List[int],
    base_gds: List[int],
    base_ads: List[int],
    const_coord: int,
    target_coords: List[int],
    target_gdcaps: List[int],
    target_adcaps: List[int],
    r_bits: int,
    K: int,
    solver_name: str,
    conflict_budget: int,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    """
    Synthesize `target_coords` from `base_coords` using EXACTLY K {XOR, XNOR} gates,
    respecting exact GD <= target_gdcaps[t] and AD <= target_adcaps[t].
    """
    m = len(base_coords)
    q = len(target_coords)
    if K < q or m < 2:
        return None
    gd_max = max(target_gdcaps)
    ad_max = max(target_adcaps)
    if gd_max <= 0:
        return None

    nv = 1
    def new_var() -> int:
        nonlocal nv
        v = nv
        nv += 1
        return v

    clauses: List[List[int]] = []
    selA: List[List[int]] = []
    selB: List[List[int]] = []
    PA: List[List[int]] = []
    PB: List[List[int]] = []
    is_xnor: List[int] = []
    val: List[List[int]] = []

    for g in range(K):
        W = m + g
        sA = [new_var() for _ in range(W)]
        sB = [new_var() for _ in range(W)]
        pA = [new_var() for _ in range(W)]
        pB = [new_var() for _ in range(W)]
        xn = new_var()
        selA.append(sA)
        selB.append(sB)
        PA.append(pA)
        PB.append(pB)
        is_xnor.append(xn)

        clauses.append([-sA[W - 1]])
        clauses.append([-sB[0]])
        clauses.append([-sA[0], pA[0]])
        clauses.append([-pA[0], sA[0]])
        for i in range(1, W):
            clauses.append([-pA[i - 1], pA[i]])
            clauses.append([-sA[i], pA[i]])
            clauses.append([-pA[i], pA[i - 1], sA[i]])
            clauses.append([-pA[i - 1], -sA[i]])
        clauses.append([pA[W - 1]])

        clauses.append([-sB[0], pB[0]])
        clauses.append([-pB[0], sB[0]])
        for i in range(1, W):
            clauses.append([-pB[i - 1], pB[i]])
            clauses.append([-sB[i], pB[i]])
            clauses.append([-pB[i], pB[i - 1], sB[i]])
            clauses.append([-pB[i - 1], -sB[i]])
        clauses.append([pB[W - 1]])

        for j in range(1, W):
            clauses.append([-sB[j], pA[j - 1]])

        # Monotonicity symmetry breaking: b_{g-1} <= b_g!
        if g > 0:
            prev_W = m + g - 1
            for j in range(prev_W):
                clauses.append([-pB[j], PB[g - 1][j]])
            for j in range(1, prev_W):
                clauses.append([-selB[g - 1][j], -sB[j], -sA[0]])
                for i in range(1, j):
                    clauses.append([-selB[g - 1][j], -sB[j], -sA[i], PA[g - 1][i - 1]])

        # Affine value propagation across r_bits coordinates
        vG = [new_var() for _ in range(r_bits)]
        val.append(vG)
        for c in range(r_bits):
            va = new_var()
            vb = new_var()
            vg = vG[c]
            for i in range(m):
                if (base_coords[i] >> c) & 1:
                    clauses.append([-sA[i], va])
                    clauses.append([-sB[i], vb])
                else:
                    clauses.append([-sA[i], -va])
                    clauses.append([-sB[i], -vb])
            for h in range(g):
                wi = m + h
                vh = val[h][c]
                clauses.append([-sA[wi], -va, vh])
                clauses.append([-sA[wi], va, -vh])
                clauses.append([-sB[wi], -vb, vh])
                clauses.append([-sB[wi], vb, -vh])
            # If const_coord has bit c == 1, then vg = va ^ vb ^ xn; else vg = va ^ vb!
            if (const_coord >> c) & 1:
                vx = new_var()
                clauses.append([-va, -vb, -vx])
                clauses.append([va, vb, -vx])
                clauses.append([-va, vb, vx])
                clauses.append([va, -vb, vx])
                clauses.append([-vx, -xn, -vg])
                clauses.append([vx, xn, -vg])
                clauses.append([-vx, xn, vg])
                clauses.append([vx, -xn, vg])
            else:
                clauses.append([-va, -vb, -vg])
                clauses.append([va, vb, -vg])
                clauses.append([-va, vb, vg])
                clauses.append([va, -vb, vg])

    # Targets
    hit: List[List[int]] = [[new_var() for _ in range(K)] for _ in range(q)]
    for t in range(q):
        clauses.append(hit[t][:])
        tc = target_coords[t]
        for g in range(K):
            htg = hit[t][g]
            for c in range(r_bits):
                if (tc >> c) & 1:
                    clauses.append([-htg, val[g][c]])
                else:
                    clauses.append([-htg, -val[g][c]])
    for g in range(K):
        for t1 in range(q):
            for t2 in range(t1 + 1, q):
                clauses.append([-hit[t1][g], -hit[t2][g]])
    for g in range(K):
        cl = [hit[t][g] for t in range(q)]
        wi = m + g
        for gp in range(g + 1, K):
            cl.append(selA[gp][wi])
            cl.append(selB[gp][wi])
        clauses.append(cl)

    # Exact GD thermometer `glev[g][d-1]` for d = 1..gd_max
    glev: List[List[int]] = [[new_var() for _ in range(gd_max)] for _ in range(K)]
    for g in range(K):
        for d in range(1, gd_max):
            clauses.append([-glev[g][d - 1], glev[g][d]])
        clauses.append([glev[g][gd_max - 1]])
        for d in range(1, gd_max + 1):
            lgd = glev[g][d - 1]
            for i in range(m):
                if base_gds[i] >= d:
                    clauses.append([-lgd, -selA[g][i]])
                    clauses.append([-lgd, -selB[g][i]])
            for h in range(g):
                wi = m + h
                if d == 1:
                    clauses.append([-lgd, -selA[g][wi]])
                    clauses.append([-lgd, -selB[g][wi]])
                else:
                    clauses.append([-lgd, -selA[g][wi], glev[h][d - 2]])
                    clauses.append([-lgd, -selB[g][wi], glev[h][d - 2]])
    for t in range(q):
        dt = target_gdcaps[t]
        if dt <= 0:
            return None
        for g in range(K):
            clauses.append([-hit[t][g], glev[g][dt - 1]])

    # Exact AD thermometer `alev[g][a]` for a = 0..ad_max (XOR/XNOR has AD = max(AD(a), AD(b))!)
    alev: List[List[int]] = [[new_var() for _ in range(ad_max + 1)] for _ in range(K)]
    for g in range(K):
        for a in range(ad_max):
            clauses.append([-alev[g][a], alev[g][a + 1]])
        clauses.append([alev[g][ad_max]])
        for a in range(ad_max + 1):
            lga = alev[g][a]
            for i in range(m):
                if base_ads[i] > a:
                    clauses.append([-lga, -selA[g][i]])
                    clauses.append([-lga, -selB[g][i]])
            for h in range(g):
                wi = m + h
                clauses.append([-lga, -selA[g][wi], alev[h][a]])
                clauses.append([-lga, -selB[g][wi], alev[h][a]])
    for t in range(q):
        at = target_adcaps[t]
        if at < 0:
            return None
        for g in range(K):
            clauses.append([-hit[t][g], alev[g][at]])

    solver = Kissat404(bootstrap_with=clauses) if solver_name == "kissat404" else (
        Cadical195(bootstrap_with=clauses) if solver_name == "cadical195" else Cadical300(bootstrap_with=clauses)
    )
    try:
        if conflict_budget > 0 and hasattr(solver, "conf_budget"):
            solver.conf_budget(conflict_budget)
            res = solver.solve_limited(expect_interrupt=True)
        else:
            res = solver.solve()
        if res is not True:
            return None
        model = set(v for v in solver.get_model() if v > 0)
    finally:
        solver.delete()

    out_gates: List[Tuple[int, int, int]] = []
    for g in range(K):
        a = next(i for i, v in enumerate(selA[g]) if v in model)
        b = next(i for i, v in enumerate(selB[g]) if v in model)
        op = OP_XNOR if is_xnor[g] in model else OP_XOR
        out_gates.append((op, a, b))
    out_targets = [m + next(gg for gg in range(K) if hit[t][gg] in model) for t in range(q)]
    return out_gates, out_targets


# ---------------------------------------------------------------------------
# MODE 2: Exact Compressed Truth-Table Mixed {AND, XOR, XNOR} SAT Window Solver
# ---------------------------------------------------------------------------

def solve_mixed_nonlinear_sat(
    base_ctts: List[int],
    base_gds: List[int],
    base_ads: List[int],
    target_ctts: List[int],
    target_gdcaps: List[int],
    target_adcaps: List[int],
    n_rows: int,
    K: int,
    max_ands: int,
    solver_name: str,
    conflict_budget: int,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    """Exact mixed {AND, XOR, XNOR} SAT synthesis over n_rows <= 64 compressed truth-table rows!"""
    m = len(base_ctts)
    q = len(target_ctts)
    if K < q or m < 2 or max_ands < 0:
        return None
    gd_max = max(target_gdcaps)
    ad_max = max(target_adcaps)
    if gd_max <= 0:
        return None

    nv = 1
    def new_var() -> int:
        nonlocal nv
        v = nv
        nv += 1
        return v

    clauses: List[List[int]] = []
    selA: List[List[int]] = []
    selB: List[List[int]] = []
    PA: List[List[int]] = []
    PB: List[List[int]] = []
    is_and: List[int] = []
    is_xor: List[int] = []
    is_xnor: List[int] = []
    val: List[List[int]] = []

    for g in range(K):
        W = m + g
        sA = [new_var() for _ in range(W)]
        sB = [new_var() for _ in range(W)]
        pA = [new_var() for _ in range(W)]
        pB = [new_var() for _ in range(W)]
        ga = new_var()
        gx = new_var()
        gn = new_var()
        selA.append(sA)
        selB.append(sB)
        PA.append(pA)
        PB.append(pB)
        is_and.append(ga)
        is_xor.append(gx)
        is_xnor.append(gn)

        # Exactly-One of {AND, XOR, XNOR}
        clauses.append([ga, gx, gn])
        clauses.append([-ga, -gx])
        clauses.append([-ga, -gn])
        clauses.append([-gx, -gn])

        clauses.append([-sA[W - 1]])
        clauses.append([-sB[0]])
        clauses.append([-sA[0], pA[0]])
        clauses.append([-pA[0], sA[0]])
        for i in range(1, W):
            clauses.append([-pA[i - 1], pA[i]])
            clauses.append([-sA[i], pA[i]])
            clauses.append([-pA[i], pA[i - 1], sA[i]])
            clauses.append([-pA[i - 1], -sA[i]])
        clauses.append([pA[W - 1]])

        clauses.append([-sB[0], pB[0]])
        clauses.append([-pB[0], sB[0]])
        for i in range(1, W):
            clauses.append([-pB[i - 1], pB[i]])
            clauses.append([-sB[i], pB[i]])
            clauses.append([-pB[i], pB[i - 1], sB[i]])
            clauses.append([-pB[i - 1], -sB[i]])
        clauses.append([pB[W - 1]])

        for j in range(1, W):
            clauses.append([-sB[j], pA[j - 1]])

        # Monotonicity symmetry breaking: b_{g-1} <= b_g
        if g > 0:
            prev_W = m + g - 1
            for j in range(prev_W):
                clauses.append([-pB[j], PB[g - 1][j]])

        # Truth table propagation across n_rows compressed classes
        vG = [new_var() for _ in range(n_rows)]
        val.append(vG)
        for c in range(n_rows):
            va = new_var()
            vb = new_var()
            vg = vG[c]
            for i in range(m):
                if (base_ctts[i] >> c) & 1:
                    clauses.append([-sA[i], va])
                    clauses.append([-sB[i], vb])
                else:
                    clauses.append([-sA[i], -va])
                    clauses.append([-sB[i], -vb])
            for h in range(g):
                wi = m + h
                vh = val[h][c]
                clauses.append([-sA[wi], -va, vh])
                clauses.append([-sA[wi], va, -vh])
                clauses.append([-sB[wi], -vb, vh])
                clauses.append([-sB[wi], vb, -vh])
            # AND: ga => (vg <=> va & vb)
            clauses.append([-ga, -vg, va])
            clauses.append([-ga, -vg, vb])
            clauses.append([-ga, -va, -vb, vg])
            # XOR: gx => (vg <=> va ^ vb)
            clauses.append([-gx, -va, -vb, -vg])
            clauses.append([-gx, va, vb, -vg])
            clauses.append([-gx, -va, vb, vg])
            clauses.append([-gx, va, -vb, vg])
            # XNOR: gn => (vg <=> ~(va ^ vb))
            clauses.append([-gn, -va, -vb, vg])
            clauses.append([-gn, va, vb, vg])
            clauses.append([-gn, -va, vb, -vg])
            clauses.append([-gn, va, -vb, -vg])

    # Cardinality constraint: sum(is_and) <= max_ands (sequential counter!)
    if max_ands == 0:
        for g in range(K):
            clauses.append([-is_and[g]])
    elif max_ands < K:
        # s[i][j] means sum_{0..i} is_and >= j+1 (j = 0..max_ands-1)
        sc = [[new_var() for _ in range(max_ands)] for _ in range(K)]
        clauses.append([-is_and[0], sc[0][0]])
        for j in range(1, max_ands):
            clauses.append([-sc[0][j]])
        for i in range(1, K):
            clauses.append([-is_and[i], sc[i][0]])
            clauses.append([-sc[i - 1][0], sc[i][0]])
            for j in range(1, max_ands):
                clauses.append([-is_and[i], -sc[i - 1][j - 1], sc[i][j]])
                clauses.append([-sc[i - 1][j], sc[i][j]])
            clauses.append([-is_and[i], -sc[i - 1][max_ands - 1]])

    # Targets
    hit: List[List[int]] = [[new_var() for _ in range(K)] for _ in range(q)]
    for t in range(q):
        clauses.append(hit[t][:])
        tc = target_ctts[t]
        for g in range(K):
            htg = hit[t][g]
            for c in range(n_rows):
                if (tc >> c) & 1:
                    clauses.append([-htg, val[g][c]])
                else:
                    clauses.append([-htg, -val[g][c]])
    for g in range(K):
        for t1 in range(q):
            for t2 in range(t1 + 1, q):
                clauses.append([-hit[t1][g], -hit[t2][g]])
    for g in range(K):
        cl = [hit[t][g] for t in range(q)]
        wi = m + g
        for gp in range(g + 1, K):
            cl.append(selA[gp][wi])
            cl.append(selB[gp][wi])
        clauses.append(cl)

    # Exact GD thermometer
    glev: List[List[int]] = [[new_var() for _ in range(gd_max)] for _ in range(K)]
    for g in range(K):
        for d in range(1, gd_max):
            clauses.append([-glev[g][d - 1], glev[g][d]])
        clauses.append([glev[g][gd_max - 1]])
        for d in range(1, gd_max + 1):
            lgd = glev[g][d - 1]
            for i in range(m):
                if base_gds[i] >= d:
                    clauses.append([-lgd, -selA[g][i]])
                    clauses.append([-lgd, -selB[g][i]])
            for h in range(g):
                wi = m + h
                if d == 1:
                    clauses.append([-lgd, -selA[g][wi]])
                    clauses.append([-lgd, -selB[g][wi]])
                else:
                    clauses.append([-lgd, -selA[g][wi], glev[h][d - 2]])
                    clauses.append([-lgd, -selB[g][wi], glev[h][d - 2]])
    for t in range(q):
        dt = target_gdcaps[t]
        if dt <= 0:
            return None
        for g in range(K):
            clauses.append([-hit[t][g], glev[g][dt - 1]])

    # Exact AD thermometer (AND adds +1 to AD; XOR/XNOR adds +0!)
    alev: List[List[int]] = [[new_var() for _ in range(ad_max + 1)] for _ in range(K)]
    for g in range(K):
        for a in range(ad_max):
            clauses.append([-alev[g][a], alev[g][a + 1]])
        clauses.append([alev[g][ad_max]])
        ga = is_and[g]
        for a in range(ad_max + 1):
            lga = alev[g][a]
            if a == 0:
                # If AD(g) == 0, g CANNOT be an AND gate!
                clauses.append([-lga, -ga])
            for i in range(m):
                if base_ads[i] > a:
                    clauses.append([-lga, -selA[g][i]])
                    clauses.append([-lga, -selB[g][i]])
                elif base_ads[i] == a and a > 0:
                    # If g is AND, input AD must be <= a - 1!
                    clauses.append([-lga, -ga, -selA[g][i]])
                    clauses.append([-lga, -ga, -selB[g][i]])
            for h in range(g):
                wi = m + h
                # Non-AND: alev[g][a] & sel[wi] => alev[h][a]
                clauses.append([-lga, -selA[g][wi], alev[h][a]])
                clauses.append([-lga, -selB[g][wi], alev[h][a]])
                # AND: alev[g][a] & ga & sel[wi] => alev[h][a-1] (for a >= 1)
                if a >= 1:
                    clauses.append([-lga, -ga, -selA[g][wi], alev[h][a - 1]])
                    clauses.append([-lga, -ga, -selB[g][wi], alev[h][a - 1]])
    for t in range(q):
        at = target_adcaps[t]
        if at < 0:
            return None
        for g in range(K):
            clauses.append([-hit[t][g], alev[g][at]])

    solver = Kissat404(bootstrap_with=clauses) if solver_name == "kissat404" else (
        Cadical195(bootstrap_with=clauses) if solver_name == "cadical195" else Cadical300(bootstrap_with=clauses)
    )
    try:
        if conflict_budget > 0 and hasattr(solver, "conf_budget"):
            solver.conf_budget(conflict_budget)
            res = solver.solve_limited(expect_interrupt=True)
        else:
            res = solver.solve()
        if res is not True:
            return None
        model = set(v for v in solver.get_model() if v > 0)
    finally:
        solver.delete()

    out_gates: List[Tuple[int, int, int]] = []
    for g in range(K):
        a = next(i for i, v in enumerate(selA[g]) if v in model)
        b = next(i for i, v in enumerate(selB[g]) if v in model)
        op = OP_AND if is_and[g] in model else (OP_XNOR if is_xnor[g] in model else OP_XOR)
        out_gates.append((op, a, b))
    out_targets = [m + next(gg for gg in range(K) if hit[t][gg] in model) for t in range(q)]
    return out_gates, out_targets


# ---------------------------------------------------------------------------
# Window Picker & Step Executor (Both Linear-Affine Mode 1 & Mixed Mode 2!)
# ---------------------------------------------------------------------------

def try_sbox_sat_step(
    gates: List[Tuple[int, int, int]],
    outputs: List[int],
    in_tt: List[int],
    out_tt: List[int],
    rng: random.Random,
    cap_a: int,
    cap_ad: int,
    cap_gd: int,
    pull_mode: bool,
    solver_name: str,
    conflict_budget: int,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int], int, int, int, int]]:
    ok, cur_a, cur_ad, cur_g, cur_gd, tts, gds, ads = eval_sbox(gates, outputs, in_tt, out_tt)
    if not ok:
        return None
    total = 8 + cur_g
    consumers: List[List[int]] = [[] for _ in range(total)]
    for gi, (_, a, b) in enumerate(gates):
        consumers[a].append(gi)
        consumers[b].append(gi)
    is_out = [False] * total
    for o in outputs:
        is_out[o] = True

    target_gd = (cur_gd - 1) if pull_mode else cap_gd

    # Choose Mode 1 (65%: pure XOR/XNOR window, K = 6..13) or Mode 2 (35%: mixed AND+XOR+XNOR window, K = 5..8)
    linear_only = (rng.random() < 0.65)
    k_min = 6 if linear_only else 5
    k_max = 13 if linear_only else 8
    k_target = rng.randint(k_min, k_max)

    # Pick seed gate (critical path in pull_mode, or linear/mixed gate in squeeze mode)
    if pull_mode:
        crit_outs = [o - 8 for o in outputs if o >= 8 and gds[o] >= cur_gd]
        if not crit_outs:
            return None
        cur = rng.choice(crit_outs)
        path = [cur]
        while True:
            _, a, b = gates[cur]
            cands = []
            if a >= 8 and gds[a] == gds[8 + cur] - 1:
                cands.append(a - 8)
            if b >= 8 and gds[b] == gds[8 + cur] - 1:
                cands.append(b - 8)
            if not cands:
                break
            cur = rng.choice(cands)
            path.append(cur)
        if linear_only:
            lpath = [g for g in path if gates[g][0] != OP_AND]
            if not lpath:
                linear_only = False
                k_min, k_max = 5, 8
                k_target = rng.randint(k_min, k_max)
                seed = rng.choice(path)
            else:
                seed = rng.choice(lpath)
        else:
            seed = rng.choice(path)
    else:
        if linear_only:
            lpool = [gi for gi in range(cur_g) if gates[gi][0] != OP_AND]
            if len(lpool) < k_min:
                return None
            seed = rng.choice(lpool)
        else:
            apool = [gi for gi in range(cur_g) if gates[gi][0] == OP_AND]
            seed = rng.choice(apool) if apool else rng.randrange(cur_g)

    removed = [False] * cur_g
    removed[seed] = True
    rem_cnt = 1
    tries = 0
    while rem_cnt < k_target and tries < k_target * 6:
        tries += 1
        cands: List[Tuple[int, int]] = []
        for gi in range(cur_g):
            if not removed[gi]:
                continue
            _, a, b = gates[gi]
            for pw in (a, b):
                if pw >= 8 and not removed[pw - 8]:
                    pg = pw - 8
                    if linear_only and gates[pg][0] == OP_AND:
                        continue
                    in_r = sum(1 for cg in consumers[pw] if removed[cg])
                    out_r = len(consumers[pw]) - in_r + (1 if is_out[pw] else 0)
                    sc = (1000 if out_r == 0 else 220 * in_r - 120 * out_r) + rng.randrange(90)
                    cands.append((sc, pg))
            for cg in consumers[8 + gi]:
                if not removed[cg]:
                    if linear_only and gates[cg][0] == OP_AND:
                        continue
                    _, ca, cb = gates[cg]
                    both = (ca >= 8 and removed[ca - 8]) and (cb >= 8 and removed[cb - 8])
                    sc = (650 if both else 140) + rng.randrange(120)
                    cands.append((sc, cg))
        if not cands:
            break
        cands.sort(key=lambda x: -x[0])
        pick = cands[rng.randrange(min(3, len(cands)))][1]
        if not removed[pick]:
            removed[pick] = True
            rem_cnt += 1

    if rem_cnt < k_min:
        return None

    # Descendants
    down = [False] * total
    for gi, (_, a, b) in enumerate(gates):
        w = 8 + gi
        if removed[gi] or down[a] or down[b]:
            down[w] = True

    # Required boundary wires
    req_wires = [
        8 + gi for gi in range(cur_g)
        if removed[gi] and (is_out[8 + gi] or any(not removed[cg] for cg in consumers[8 + gi]))
    ]
    if not req_wires:
        return None

    # Exact downstream GD & AD slacks!
    gd_slack = [-1] * total
    ad_slack = [-1] * total
    for o in outputs:
        gd_slack[o] = 0
        ad_slack[o] = 0
    for gi in range(cur_g - 1, -1, -1):
        if removed[gi]:
            continue
        w = 8 + gi
        op, a, b = gates[gi]
        if gd_slack[w] >= 0:
            gs = gd_slack[w] + 1
            as_ = ad_slack[w] + (1 if op == OP_AND else 0)
            if gs > gd_slack[a]:
                gd_slack[a] = gs
            if gs > gd_slack[b]:
                gd_slack[b] = gs
            if as_ > ad_slack[a]:
                ad_slack[a] = as_
            if as_ > ad_slack[b]:
                ad_slack[b] = as_

    # Surviving pre-base wires
    surv_by_tt: Dict[int, List[Tuple[int, int, int]]] = {}
    for w in range(total):
        if not down[w]:
            surv_by_tt.setdefault(tts[w], []).append((ads[w], gds[w], w))

    solved_base: Dict[int, int] = {}
    req_t_info: Dict[int, Tuple[int, int]] = {}  # tt -> (gdcap, adcap)
    for w in req_wires:
        tv = tts[w]
        gdc = target_gd - gd_slack[w]
        adc = cap_ad - ad_slack[w]
        if gdc < 0 or adc < 0:
            return None
        hit_w = None
        for e_ad, e_gd, e_w in surv_by_tt.get(tv, []):
            if e_ad <= adc and e_gd <= gdc:
                hit_w = e_w
                break
        if hit_w is not None:
            solved_base[w] = hit_w
        else:
            if tv not in req_t_info:
                req_t_info[tv] = (gdc, adc)
            else:
                og, oa = req_t_info[tv]
                req_t_info[tv] = (min(og, gdc), min(oa, adc))

    target_tts = list(req_t_info.keys())
    target_gdcaps = [req_t_info[tv][0] for tv in target_tts]
    target_adcaps = [req_t_info[tv][1] for tv in target_tts]
    q = len(target_tts)

    K_budget = rem_cnt if pull_mode else (rem_cnt - 1)
    a_rem = sum(1 for gi in range(cur_g) if removed[gi] and gates[gi][0] == OP_AND)
    max_ands_allowed = a_rem + max(0, cap_a - cur_a)

    if q == 0:
        sat_sol = ([], [])
        base_wires: List[int] = []
    else:
        if K_budget < q:
            return None
        direct_set = set()
        for gi in range(cur_g):
            if removed[gi]:
                _, a, b = gates[gi]
                if not down[a]:
                    direct_set.add(a)
                if not down[b]:
                    direct_set.add(b)
        direct_wires = sorted(direct_set)
        if len(direct_wires) < 2:
            return None

        if linear_only and a_rem == 0:
            # --- MODE 1: Affine Subspace-Projected {XOR, XNOR} SAT! ---
            if len(direct_wires) > 26:
                return None
            piv0, bas0 = gf2_affine_rref([tts[w] for w in direct_wires])
            if len(piv0) > 20:
                return None
            base_wires = list(direct_wires)
            chosen_keys = {(tts[w], ads[w], gds[w]) for w in base_wires}
            max_gd_t = max(target_gdcaps)
            max_ad_t = max(target_adcaps)
            # Harvest ALL coset-0 surviving wires!
            extra: List[int] = []
            for tv_s, lst in surv_by_tt.items():
                # pick best (min gd, min ad) wire for this tv_s
                lst_ok = [x for x in lst if x[0] <= max_ad_t and x[1] < max_gd_t]
                if not lst_ok:
                    continue
                lst_ok.sort(key=lambda x: (x[1], x[0]))
                _, _, w_s = lst_ok[0]
                if w_s in direct_set:
                    continue
                rem, _ = gf2_reduce_256(tv_s, piv0, bas0)
                if rem == 0:
                    extra.append(w_s)
            rng.shuffle(extra)
            for w_s in extra:
                if len(base_wires) >= 32:
                    break
                base_wires.append(w_s)
            # Re-project all base_wires + MASK256 + targets!
            piv, bas = gf2_affine_rref([tts[w] for w in base_wires])
            r_bits = len(piv)
            if r_bits > 20:
                return None
            rem_c, const_coord = gf2_reduce_256(MASK256, piv, bas)
            if rem_c != 0:
                return None
            base_coords = []
            for w in base_wires:
                rem, c = gf2_reduce_256(tts[w], piv, bas)
                if rem != 0:
                    return None
                base_coords.append(c)
            target_coords = []
            for tv in target_tts:
                rem, c = gf2_reduce_256(tv, piv, bas)
                if rem != 0:
                    return None
                target_coords.append(c)

            sat_sol = solve_linear_xnor_sat(
                base_coords=base_coords,
                base_gds=[gds[w] for w in base_wires],
                base_ads=[ads[w] for w in base_wires],
                const_coord=const_coord,
                target_coords=target_coords,
                target_gdcaps=target_gdcaps,
                target_adcaps=target_adcaps,
                r_bits=r_bits,
                K=K_budget,
                solver_name=solver_name,
                conflict_budget=conflict_budget,
            )
        else:
            # --- MODE 2: Compressed Truth-Table Mixed {AND, XOR, XNOR} SAT! ---
            if len(direct_wires) > 6:
                return None
            # Partition 0..255 by tuples of direct_wires
            classes: Dict[int, List[int]] = {}
            for x in range(256):
                sig = 0
                for idx, w in enumerate(direct_wires):
                    if (tts[w] >> x) & 1:
                        sig |= (1 << idx)
                classes.setdefault(sig, []).append(x)
            n_rows = len(classes)
            if n_rows > 64 or n_rows < 2:
                return None
            class_lists = list(classes.values())
            reps_x = [xs[0] for xs in class_lists]

            def compress_if_constant(tv: int) -> Optional[int]:
                ctt = 0
                for ri, xs in enumerate(class_lists):
                    b0 = (tv >> xs[0]) & 1
                    for xx in xs[1:]:
                        if ((tv >> xx) & 1) != b0:
                            return None
                    if b0:
                        ctt |= (1 << ri)
                return ctt

            base_wires = list(direct_wires)
            base_ctts = []
            for w in base_wires:
                c = compress_if_constant(tts[w])
                if c is None:
                    return None
                base_ctts.append(c)
            # Harvest ALL surviving wires constant on these classes (ZERO new rows!)
            seen_ctts = set(base_ctts)
            max_gd_t = max(target_gdcaps)
            max_ad_t = max(target_adcaps)
            extra_m: List[Tuple[int, int]] = []
            for tv_s, lst in surv_by_tt.items():
                lst_ok = [x for x in lst if x[0] <= max_ad_t and x[1] < max_gd_t]
                if not lst_ok:
                    continue
                lst_ok.sort(key=lambda x: (x[1], x[0]))
                _, _, w_s = lst_ok[0]
                if w_s in direct_set:
                    continue
                c = compress_if_constant(tv_s)
                if c is not None and c not in seen_ctts:
                    extra_m.append((w_s, c))
                    seen_ctts.add(c)
            rng.shuffle(extra_m)
            for w_s, c in extra_m[:10]:
                base_wires.append(w_s)
                base_ctts.append(c)

            target_ctts = []
            for tv in target_tts:
                c = compress_if_constant(tv)
                if c is None:
                    return None
                target_ctts.append(c)

            sat_sol = solve_mixed_nonlinear_sat(
                base_ctts=base_ctts,
                base_gds=[gds[w] for w in base_wires],
                base_ads=[ads[w] for w in base_wires],
                target_ctts=target_ctts,
                target_gdcaps=target_gdcaps,
                target_adcaps=target_adcaps,
                n_rows=n_rows,
                K=K_budget,
                max_ands=max_ands_allowed,
                solver_name=solver_name,
                conflict_budget=conflict_budget,
            )

        if sat_sol is None:
            return None

    # Reconstruct full circuit cleanly!
    sat_gates, sat_t_idx = sat_sol
    tv_to_sat = {tv: sat_t_idx[i] for i, tv in enumerate(target_tts)}
    old_to_new = [-1] * total
    for i in range(8):
        old_to_new[i] = i
    out_gates: List[Tuple[int, int, int]] = []
    for gi in range(cur_g):
        w = 8 + gi
        if not down[w]:
            op, a, b = gates[gi]
            na, nb = old_to_new[a], old_to_new[b]
            nw = 8 + len(out_gates)
            out_gates.append((op, na, nb) if na < nb else (op, nb, na))
            old_to_new[w] = nw
    b_to_new = [old_to_new[w] for w in base_wires]
    for op, a, b in sat_gates:
        na, nb = b_to_new[a], b_to_new[b]
        if na < 0 or nb < 0 or na == nb:
            return None
        nw = 8 + len(out_gates)
        out_gates.append((op, na, nb) if na < nb else (op, nb, na))
        b_to_new.append(nw)
    for w in req_wires:
        if w in solved_base:
            old_to_new[w] = old_to_new[solved_base[w]]
        else:
            old_to_new[w] = b_to_new[tv_to_sat[tts[w]]]
    for gi in range(cur_g):
        w = 8 + gi
        if down[w] and not removed[gi]:
            op, a, b = gates[gi]
            na, nb = old_to_new[a], old_to_new[b]
            if na < 0 or nb < 0 or na == nb:
                return None
            nw = 8 + len(out_gates)
            out_gates.append((op, na, nb) if na < nb else (op, nb, na))
            old_to_new[w] = nw
    new_outs = [old_to_new[o] for o in outputs]

    fg, fo = compact_sbox(out_gates, new_outs, in_tt, out_tt)
    ok2, na, nad, ng, ngd, _, _, _ = eval_sbox(fg, fo, in_tt, out_tt)
    if not ok2 or na > cap_a or nad > cap_ad or ngd > cap_gd:
        return None
    if pull_mode:
        if (ngd, ng, na, nad) < (cur_gd, cur_g, cur_a, cur_ad):
            return fg, fo, na, nad, ng, ngd
    else:
        if (ng, ngd, na, nad) < (cur_g, cur_gd, cur_a, cur_ad):
            return fg, fo, na, nad, ng, ngd
    return None


def worker_sbox(args_tuple):
    (
        wid, init_g, init_o, in_tt, out_tt,
        seconds, cap_a, cap_ad, cap_gd, pull_mode,
        solver_name, conflict_budget, seed
    ) = args_tuple
    rng = random.Random(seed)
    t0 = time.perf_counter()
    cur_g, cur_o = compact_sbox(init_g, init_o, in_tt, out_tt)
    ok, ba, bad, bg, bgd, _, _, _ = eval_sbox(cur_g, cur_o, in_tt, out_tt)
    assert ok
    best = (ba, bad, bg, bgd, cur_g, cur_o)
    trials = 0
    hits = 0

    while time.perf_counter() - t0 < seconds:
        trials += 1
        res = try_sbox_sat_step(
            cur_g, cur_o, in_tt, out_tt, rng,
            cap_a=cap_a, cap_ad=cap_ad, cap_gd=cap_gd,
            pull_mode=pull_mode,
            solver_name=solver_name,
            conflict_budget=conflict_budget,
        )
        if res is not None:
            fg, fo, na, nad, ng, ngd = res
            cur_g, cur_o = fg, fo
            hits += 1
            better = ((ngd, ng, na, nad) < (best[3], best[2], best[0], best[1])) if pull_mode else (
                (ng, ngd, na, nad) < (best[2], best[3], best[0], best[1])
            )
            if better:
                best = (na, nad, ng, ngd, fg, fo)
                print(f"  [W{wid:02d} t={time.perf_counter()-t0:5.1f}s tr={trials}] IMPROVED -> A={na} AD={nad} G={ng} GD={ngd}!", flush=True)
    return (*best, trials, hits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sbox_json")
    ap.add_argument("seed_slp")
    ap.add_argument("out_slp")
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--rounds", type=int, default=2)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--cap-a", type=int, default=0)
    ap.add_argument("--cap-ad", type=int, default=0)
    ap.add_argument("--cap-gd", type=int, default=0)
    ap.add_argument("--pull", action="store_true")
    ap.add_argument("--solver", default="cadical300", choices=["cadical300", "cadical195", "kissat404"])
    ap.add_argument("--conflicts", type=int, default=60000)
    args = ap.parse_args()

    in_tt, out_tt = load_sbox_spec(args.sbox_json)
    cur_g, cur_o = load_sbox_slp(args.seed_slp)
    cur_g, cur_o = compact_sbox(cur_g, cur_o, in_tt, out_tt)
    ok, ba, bad, bg, bgd, _, _, _ = eval_sbox(cur_g, cur_o, in_tt, out_tt)
    assert ok, f"Seed {args.seed_slp} invalid!"

    cap_a = args.cap_a if args.cap_a > 0 else ba
    cap_ad = args.cap_ad if args.cap_ad > 0 else bad
    cap_gd = args.cap_gd if args.cap_gd > 0 else bgd

    print(f"[SBOX-SAT] Spec={Path(args.sbox_json).name} Seed=A{ba}/AD{bad}/G{bg}/GD{bgd} "
          f"caps=({cap_a},{cap_ad},{cap_gd}) pull={args.pull} solver={args.solver} W={args.workers}", flush=True)

    sec_per_rd = args.seconds / max(1, args.rounds)
    tot_tr = 0
    tot_ht = 0
    for rd in range(args.rounds):
        tasks = [
            (
                w, cur_g, cur_o, in_tt, out_tt,
                sec_per_rd, cap_a, cap_ad, cap_gd, args.pull,
                args.solver, args.conflicts,
                (rd + 1) * 1000033 + w * 9973 + int(time.time()) % 991
            )
            for w in range(args.workers)
        ]
        rd_best = (ba, bad, bg, bgd, cur_g, cur_o)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(worker_sbox, t) for t in tasks]
            for f in as_completed(futs):
                na, nad, ng, ngd, fg, fo, tr, ht = f.result()
                tot_tr += tr
                tot_ht += ht
                better = ((ngd, ng, na, nad) < (rd_best[3], rd_best[2], rd_best[0], rd_best[1])) if args.pull else (
                    (ng, ngd, na, nad) < (rd_best[2], rd_best[3], rd_best[0], rd_best[1])
                )
                if better:
                    rd_best = (na, nad, ng, ngd, fg, fo)
        if rd_best[:4] != (ba, bad, bg, bgd):
            ba, bad, bg, bgd, cur_g, cur_o = rd_best
            save_sbox_slp(args.out_slp, cur_g, cur_o, f"SBOX-SAT {args.solver} A={ba} AD={bad} G={bg} GD={bgd}")
            print(f"[SBOX-SAT ROUND {rd+1}/{args.rounds}] NEW BEST -> A={ba} AD={bad} G={bg} GD={bgd} (saved!)", flush=True)
        else:
            print(f"[SBOX-SAT ROUND {rd+1}/{args.rounds}] steady A={ba} AD={bad} G={bg} GD={bgd} (tr={tot_tr}, ht={tot_ht})", flush=True)

    save_sbox_slp(args.out_slp, cur_g, cur_o, f"SBOX-SAT {args.solver} final A={ba} AD={bad} G={bg} GD={bgd}")
    print(f"=== SBOX-SAT DONE | BEST A={ba} AD={bad} G={bg} GD={bgd} | tr={tot_tr} ht={tot_ht} ===", flush=True)


if __name__ == "__main__":
    main()
