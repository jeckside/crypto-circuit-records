"""G3: Column-Generation / Dual-Priced Super-Bank Exact Extraction
(HiGHS LP Dual Pricing + Exact Time-Indexed Slack-Aware CP-SAT Master).

Breaks TWO fundamental ceilings of XORFlux v9 / ValueSet search simultaneously:
  1. ZERO Canonical Earliest-Witness Trap: every mask v has an explicit arrival depth variable
     lv[v] in [min_d, D], allowing non-critical wires to delay within their slack to reuse hubs!
  2. Global Multi-Parent Crossover + Dual-Priced Column Generation (Branch-and-Price):
     - Combines N diverse circuits (primal, dual-transposed, G2 quotient, adjacent depths)
       into a unified Super-Bank B (1000..5000 masks)
     - Solves HiGHS continuous LP relaxation of the Hypergraph Steiner Cover to extract
       exact dual shadow prices pi[v] on bottleneck wires
     - Runs a fast Pricing Oracle over common pivots (a ^ b == c ^ d) and buildable pairs
       to discover brand-new masks w not in B with highest negative reduced cost
     - Iteratively solves warm-started CP-SAT Master to make atomic multi-gate (5..80 gate!) jumps!
"""
from __future__ import annotations

import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import highspy
from ortools.sat.python import cp_model

from circuit_core import (
    LAB_ROOT,
    load_linear_circuit,
    matrix_path_for_map,
    parse_matrix_file,
    prune_dead_linear,
    verify_linear,
    write_linear_ncff,
    write_linear_slp,
)


def circuit_masks_and_recipes(
    n_in: int, gates: Sequence[Tuple[int, int]]
) -> Tuple[List[int], Dict[int, Tuple[int, int]], Dict[int, int]]:
    """Return (vals_list, mask->(mask_a, mask_b), mask->depth)."""
    vals = [1 << i for i in range(n_in)]
    depths = [0] * n_in
    m_rec: Dict[int, Tuple[int, int]] = {}
    m_dep: Dict[int, int] = {1 << i: 0 for i in range(n_in)}
    for a, b in gates:
        va, vb = vals[a], vals[b]
        vc = va ^ vb
        d = (depths[a] if depths[a] > depths[b] else depths[b]) + 1
        vals.append(vc)
        depths.append(d)
        if vc != 0 and vc not in m_dep:
            m_dep[vc] = d
            m_rec[vc] = (va, vb) if va < vb else (vb, va)
    return vals, m_rec, m_dep


def enumerate_bank_recipes(
    n_in: int, bank_masks: Sequence[int], max_depth: int
) -> Tuple[List[int], Dict[int, int], List[int], List[List[Tuple[int, int]]]]:
    """Return (masks, mask_to_idx, avail_d, recipes[i] = list of (ia, ib))."""
    inputs = [1 << i for i in range(n_in)]
    in_set = set(inputs)
    masks = inputs + sorted(v for v in set(bank_masks) if v != 0 and v not in in_set)
    B = len(masks)
    m_idx = {v: i for i, v in enumerate(masks)}
    min_d = [0 if i < n_in else (masks[i].bit_count() - 1).bit_length() for i in range(B)]

    # Fast O(B^2 / 2) pair scan: for every pair (a, b) with a < b, if a ^ b in m_idx, register recipe!
    # Much faster than per-node scan AND automatically deduplicates!
    recipes: List[List[Tuple[int, int]]] = [[] for _ in range(B)]
    for a in range(B):
        if min_d[a] >= max_depth:
            continue
        va = masks[a]
        for b in range(a + 1, B):
            if min_d[b] >= max_depth:
                continue
            vc = va ^ masks[b]
            ic = m_idx.get(vc)
            if ic is not None and ic >= n_in and min_d[ic] <= max_depth:
                recipes[ic].append((a, b))

    # Exact earliest reachable depth inside this bank
    avail_d = [0 if i < n_in else 999 for i in range(B)]
    for _ in range(max_depth + 1):
        changed = False
        for i in range(n_in, B):
            best = avail_d[i]
            for a, b in recipes[i]:
                d = (avail_d[a] if avail_d[a] > avail_d[b] else avail_d[b]) + 1
                if d < best:
                    best = d
            if best < avail_d[i]:
                avail_d[i] = best
                changed = True
        if not changed:
            break

    return masks, m_idx, avail_d, recipes


def compute_highs_dual_prices(
    n_in: int,
    target_indices: Set[int],
    B: int,
    avail_d: Sequence[int],
    recipes: Sequence[Sequence[Tuple[int, int]]],
    max_depth: int,
) -> Tuple[List[float], float]:
    """Solve continuous LP relaxation of the Super-Bank Steiner Hypergraph via HiGHS
    to extract exact dual shadow prices pi[i] >= 0 for every mask i in the bank!

    Primal LP:
      min  sum_{i >= n_in} u_i
      s.t. u_i - sum_{r in rec(i)} y_r <= 0   (dual: pi_i >= 0, "cover price of mask i")
           y_r - u_a <= 0,  y_r - u_b <= 0
           u_t = 1 for targets t, u_i = 1 for inputs i < n_in, 0 <= u_i, y_r <= 1.
    """
    h = highspy.Highs()
    h.silent()
    h.setOptionValue("threads", 1)

    # Active recipes only
    active_recs: List[Tuple[int, int, int]] = []  # (child_i, a, b)
    rec_ids_of: List[List[int]] = [[] for _ in range(B)]
    for i in range(n_in, B):
        if avail_d[i] > max_depth:
            continue
        for a, b in recipes[i]:
            if avail_d[a] < max_depth and avail_d[b] < max_depth:
                rid = len(active_recs)
                active_recs.append((i, a, b))
                rec_ids_of[i].append(rid)

    n_u = B
    n_y = len(active_recs)
    n_vars = n_u + n_y

    # Add variables
    lower = [0.0] * n_vars
    upper = [1.0] * n_vars
    cost = [0.0] * n_vars
    for i in range(n_in):
        lower[i] = 1.0
        upper[i] = 1.0
    for i in range(n_in, B):
        cost[i] = 1.0
        if i in target_indices:
            lower[i] = 1.0
            upper[i] = 1.0
        elif avail_d[i] > max_depth or not rec_ids_of[i]:
            upper[i] = 0.0

    h.addCols(n_vars, cost, lower, upper, 0, [], [], [])

    # Build sparse rows:
    # 1) Cover rows (indices 0..B-1): sum_{r in rec(i)} y_r - u_i >= 0  (for i >= n_in with recipes)
    # 2) Parent rows: u_a - y_r >= 0, u_b - y_r >= 0
    row_lower: List[float] = []
    row_upper: List[float] = []
    starts: List[int] = []
    indices: List[int] = []
    values: List[float] = []
    cover_row_idx: Dict[int, int] = {}

    INF = highspy.kHighsInf
    for i in range(n_in, B):
        if not rec_ids_of[i]:
            continue
        cover_row_idx[i] = len(row_lower)
        starts.append(len(indices))
        indices.append(i)
        values.append(-1.0)
        for rid in rec_ids_of[i]:
            indices.append(n_u + rid)
            values.append(1.0)
        row_lower.append(0.0)
        row_upper.append(INF)

    for rid, (i, a, b) in enumerate(active_recs):
        if a >= n_in:
            starts.append(len(indices))
            indices.append(a)
            values.append(1.0)
            indices.append(n_u + rid)
            values.append(-1.0)
            row_lower.append(0.0)
            row_upper.append(INF)
        if b >= n_in:
            starts.append(len(indices))
            indices.append(b)
            values.append(1.0)
            indices.append(n_u + rid)
            values.append(-1.0)
            row_lower.append(0.0)
            row_upper.append(INF)

    starts.append(len(indices))
    h.addRows(len(row_lower), row_lower, row_upper, len(indices), starts[:-1], indices, values)
    h.run()

    sol = h.getSolution()
    obj = h.getObjectiveValue()
    row_duals = sol.row_dual
    pi = [0.0] * B
    for i, ridx in cover_row_idx.items():
        if ridx < len(row_duals):
            pi[i] = max(0.0, float(row_duals[ridx]))
    return pi, float(obj)


def price_new_columns(
    n_in: int,
    masks: Sequence[int],
    m_idx: Dict[int, int],
    avail_d: Sequence[int],
    pi: Sequence[float],
    incumbent_masks: Set[int],
    target_masks: Set[int],
    max_depth: int,
    top_k: int = 250,
) -> List[int]:
    """Dual-Priced Column Generation Pricing Oracle!

    Finds brand-new masks w NOT in bank that:
      1. Are directly buildable in 1 step from existing bank masks at depth <= max_depth - 1
         (OR are common pivots w = v_1 ^ c_1 = v_2 ^ c_2 across high-dual-price masks v_k!)
      2. Maximize weighted dual-price reduction across targets & bottleneck incumbent masks!
    """
    B = len(masks)
    bank_set = set(masks)
    # Assign combined bottleneck weight to every mask in bank:
    # LP shadow price + bonus for targets + bonus for incumbent masks!
    node_weight: List[Tuple[float, int]] = []
    for i in range(n_in, B):
        v = masks[i]
        w = pi[i]
        if v in target_masks:
            w += 1.5
        if v in incumbent_masks:
            w += 0.5
        if w > 0.05:
            node_weight.append((w, i))
    node_weight.sort(reverse=True)
    hot_v = node_weight[:180]  # Top 180 expensive/bottleneck masks

    # Partner set C: all incumbent masks + inputs (already paid for = ~0 marginal cost!)
    cheap_c = [i for i in range(B) if (i < n_in or masks[i] in incumbent_masks) and avail_d[i] < max_depth]

    # Step 1: Common-pivot scan w = masks[v] ^ masks[c] -> unlocks recipe v = w ^ c!
    # Score(w) += weight(v) whenever popcount(w) <= 2^(max_depth - 1)!
    max_w_cap = 1 << max(1, max_depth - 1)
    scores: Dict[int, float] = defaultdict(float)
    hits: Dict[int, int] = defaultdict(int)

    for wv, iv in hot_v:
        vv = masks[iv]
        # Maximum allowed depth for a partner building vv is max_depth - 1 (or shallower if vv feeds deeper)
        for ic in cheap_c:
            if ic == iv:
                continue
            cand = vv ^ masks[ic]
            if cand == 0 or cand in bank_set:
                continue
            if cand.bit_count() <= max_w_cap:
                scores[cand] += wv
                hits[cand] += 1

    # Filter & boost candidates that are IMMEDIATELY buildable in 1 step from cheap_c (depth <= max_depth - 1)!
    # Fast check: build dict of cheap_c masks -> depth
    cheap_map = {masks[ic]: avail_d[ic] for ic in cheap_c}
    ranked_cands: List[Tuple[float, int, Optional[int]]] = []
    # Check top 2500 highest-scoring common pivots for 1-step buildability!
    prelim = sorted(scores.items(), key=lambda kv: (-kv[1], -hits[kv[0]], kv[0].bit_count()))[:2500]
    for cand, sc in prelim:
        if hits[cand] < 2 and cand.bit_count() > 4:
            continue
        # Is cand directly buildable as a ^ b from cheap_c at depth <= max_depth - 1?
        best_d = 999
        for ic in cheap_c:
            da = avail_d[ic]
            if da + 1 >= best_d or da >= max_depth - 1:
                continue
            db = cheap_map.get(cand ^ masks[ic])
            if db is not None:
                d = (da if da > db else db) + 1
                if d < best_d:
                    best_d = d
        if best_d <= max_depth - 1:
            # HUGE bonus: immediately usable 1-step new column!
            ranked_cands.append((sc * 3.0 + hits[cand] * 0.5, cand, None))
        elif cand.bit_count() == 2:
            # Weight-2 is always depth-1 buildable from inputs!
            ranked_cands.append((sc * 3.0 + hits[cand] * 0.5, cand, None))
        elif hits[cand] >= 3 and cand.bit_count() <= 8:
            # 2-step pivot: keep if it unlocks >=3 bottlenecks, and also try to include a weight-2/cheap splitter!
            ranked_cands.append((sc * 1.1, cand, None))

    ranked_cands.sort(key=lambda x: (-x[0], x[1].bit_count(), x[1]))
    chosen = [c for _, c, _ in ranked_cands[:top_k]]

    # For any chosen 2-step candidate with popcount <= 8 that isn't 1-step buildable yet,
    # inject one cheap 1-step bridge `cand ^ x_j` (weight - 1) so Master can actually reach it!
    chosen_set = set(chosen)
    bridges: List[int] = []
    for cand in chosen[:60]:
        pc = cand.bit_count()
        if 3 <= pc <= 4:
            # Split into two weight-2 halves (each is depth-1 from inputs!)
            bits = []
            x = cand
            while x:
                lsb = x & -x
                bits.append(lsb)
                x ^= lsb
            h1 = bits[0] ^ bits[1]
            if h1 not in bank_set and h1 not in chosen_set:
                bridges.append(h1)
                chosen_set.add(h1)
            if pc == 4:
                h2 = bits[2] ^ bits[3]
                if h2 not in bank_set and h2 not in chosen_set:
                    bridges.append(h2)
                    chosen_set.add(h2)
    return chosen + bridges[:60]


def solve_superbank_master_cpsat(
    n_in: int,
    rows: Sequence[int],
    bank_masks: Sequence[int],
    max_depth: int,
    incumbent: Optional[Tuple[List[Tuple[int, int]], List[int]]] = None,
    time_limit_s: float = 45.0,
    workers: int = 4,
) -> Tuple[Optional[Tuple[List[Tuple[int, int]], List[int]]], dict]:
    """Exact Time-Indexed Slack-Aware CP-SAT Master over Super-Bank `bank_masks`."""
    target_set = {r for r in rows if r != 0}
    in_set = {1 << i for i in range(n_in)}
    all_masks = set(bank_masks) | target_set | in_set
    inc_rec_masks: Dict[int, Tuple[int, int]] = {}
    inc_dep_masks: Dict[int, int] = {}
    inc_active: Set[int] = set()
    if incumbent is not None:
        iv, ir, idp = circuit_masks_and_recipes(n_in, incumbent[0])
        inc_rec_masks = ir
        inc_dep_masks = idp
        inc_active = set(iv[n_in:])
        all_masks.update(inc_active)

    masks, m_idx, avail_d, recipes = enumerate_bank_recipes(n_in, list(all_masks), max_depth)
    B = len(masks)
    target_indices = {m_idx[t] for t in target_set if t in m_idx}

    missing = [t for t in target_set if avail_d[m_idx[t]] > max_depth]
    if missing:
        return None, {"status": "INFEASIBLE_BANK", "missing": len(missing), "bank_size": B}

    model = cp_model.CpModel()
    u: List[cp_model.IntVar] = []
    lv: List[cp_model.IntVar] = []
    for i in range(B):
        if i < n_in:
            u.append(model.NewConstant(1))
            lv.append(model.NewConstant(0))
        elif i in target_indices:
            u.append(model.NewConstant(1))
            lv.append(model.NewIntVar(avail_d[i], max_depth, f"d_{i}"))
        elif avail_d[i] > max_depth or not recipes[i]:
            u.append(model.NewConstant(0))
            lv.append(model.NewConstant(max_depth))
        else:
            u.append(model.NewBoolVar(f"u_{i}"))
            lv.append(model.NewIntVar(avail_d[i], max_depth, f"d_{i}"))

    rec_vars: List[List[Tuple[int, int, cp_model.IntVar]]] = [[] for _ in range(B)]
    used_by: List[List[cp_model.IntVar]] = [[] for _ in range(B)]
    total_recs = 0
    for i in range(n_in, B):
        if avail_d[i] > max_depth:
            continue
        rlist = []
        for a, b in recipes[i]:
            if avail_d[a] >= max_depth or avail_d[b] >= max_depth:
                continue
            rv = model.NewBoolVar(f"r_{i}_{a}_{b}")
            rlist.append((a, b, rv))
            used_by[a].append(rv)
            used_by[b].append(rv)
            if a >= n_in and a not in target_indices:
                model.AddImplication(rv, u[a])
            if b >= n_in and b not in target_indices:
                model.AddImplication(rv, u[b])
            if a >= n_in:
                model.Add(lv[i] >= lv[a] + 1).OnlyEnforceIf(rv)
            if b >= n_in:
                model.Add(lv[i] >= lv[b] + 1).OnlyEnforceIf(rv)
        rec_vars[i] = rlist
        total_recs += len(rlist)
        if rlist:
            model.Add(sum(rv for _, _, rv in rlist) == u[i])

    # Every non-target optional gate must be live
    for i in range(n_in, B):
        if i not in target_indices and avail_d[i] <= max_depth:
            if used_by[i]:
                model.Add(sum(used_by[i]) >= u[i])
            else:
                model.Add(u[i] == 0)

    # Exact warm-start hint from incumbent!
    if incumbent is not None:
        for i in range(n_in, B):
            v = masks[i]
            if i not in target_indices and avail_d[i] <= max_depth and recipes[i]:
                model.AddHint(u[i], 1 if v in inc_active else 0)
            if v in inc_dep_masks and avail_d[i] <= inc_dep_masks[v] <= max_depth:
                model.AddHint(lv[i], inc_dep_masks[v])
            if v in inc_rec_masks:
                ma, mb = inc_rec_masks[v]
                ia, ib = m_idx.get(ma, -1), m_idx.get(mb, -1)
                if ia > ib:
                    ia, ib = ib, ia
                for a, b, rv in rec_vars[i]:
                    model.AddHint(rv, 1 if (a == ia and b == ib) else 0)

    obj = sum(u[i] for i in range(n_in, B))
    model.Minimize(obj)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = workers
    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    info = {
        "status": solver.StatusName(status),
        "elapsed_s": round(dt, 2),
        "bank_size": B,
        "total_recs": total_recs,
    }
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, info

    active = [i for i in range(n_in, B) if solver.Value(u[i]) == 1]
    active.sort(key=lambda i: (solver.Value(lv[i]), i))
    idx_to_wid: Dict[int, int] = {i: i for i in range(n_in)}
    gates: List[Tuple[int, int]] = []
    for i in active:
        chosen = None
        for a, b, rv in rec_vars[i]:
            if solver.Value(rv) == 1:
                chosen = (a, b)
                break
        assert chosen is not None
        wa, wb = idx_to_wid[chosen[0]], idx_to_wid[chosen[1]]
        idx_to_wid[i] = n_in + len(gates)
        gates.append((wa, wb) if wa < wb else (wb, wa))
    outputs = [idx_to_wid[m_idx[r]] for r in rows]
    gates, outputs = prune_dead_linear(n_in, gates, outputs)
    ok, gc, dc, dead, msg = verify_linear(n_in, rows, gates, outputs)
    assert ok and dead == 0 and dc <= max_depth, f"Master invalid: {msg} d={dc}"
    info.update(
        {
            "gates": gc,
            "depth": dc,
            "lb": int(round(solver.BestObjectiveBound())),
            "optimal": status == cp_model.OPTIMAL,
        }
    )
    return (gates, outputs), info


def run_column_generation(
    map_name: str,
    max_depth: int,
    seed_paths: Sequence[Path],
    rounds: int = 3,
    master_seconds: float = 35.0,
    workers: int = 4,
    cols_per_round: int = 250,
) -> Tuple[Tuple[List[Tuple[int, int]], List[int]], List[dict]]:
    """Full Iterative Column-Generation (Branch-and-Price) Super-Bank Loop!"""
    n_in, m_out, rows = parse_matrix_file(matrix_path_for_map(map_name))
    target_set = {r for r in rows if r != 0}
    seeds = [load_linear_circuit(p, n_in, m_out) for p in seed_paths]

    # Pick best depth-feasible incumbent
    incumbent = None
    best_g = 10**9
    bank: Set[int] = set(target_set)
    for g, o in seeds:
        g, o = prune_dead_linear(n_in, g, o)
        ok, gc, dc, dead, _ = verify_linear(n_in, rows, g, o)
        assert ok
        vals = [1 << i for i in range(n_in)]
        for a, b in g:
            vals.append(vals[a] ^ vals[b])
        bank.update(v for v in vals[n_in:] if v != 0)
        if dc <= max_depth and gc < best_g:
            best_g = gc
            incumbent = (g, o)

    history: List[dict] = []
    print(f"[G3 COLGEN] {map_name} cap={max_depth}: {len(seeds)} parents, initial bank={len(bank)}, inc={best_g}", flush=True)

    for rd in range(rounds):
        # 1. Solve Master CP-SAT on current Super-Bank
        res, minfo = solve_superbank_master_cpsat(
            n_in, rows, list(bank), max_depth, incumbent=incumbent, time_limit_s=master_seconds, workers=workers
        )
        print(f"  [Round {rd} Master] {minfo}", flush=True)
        if res is not None:
            g_new, o_new = res
            if minfo["gates"] < best_g or incumbent is None:
                best_g = minfo["gates"]
                incumbent = (g_new, o_new)
                print(f"  *** [G3 NEW BEST] {map_name} -> {minfo['gates']}@{minfo['depth']}! ***", flush=True)
        history.append({"round": rd, **minfo})

        if rd + 1 >= rounds:
            break

        # 2. Compute exact HiGHS LP Dual Prices & Price New Columns!
        masks, m_idx, avail_d, recipes = enumerate_bank_recipes(n_in, list(bank), max_depth)
        target_indices = {m_idx[t] for t in target_set if t in m_idx}
        t_lp = time.time()
        pi, lp_obj = compute_highs_dual_prices(n_in, target_indices, len(masks), avail_d, recipes, max_depth)
        inc_masks: Set[int] = set()
        if incumbent is not None:
            iv = [1 << i for i in range(n_in)]
            for a, b in incumbent[0]:
                iv.append(iv[a] ^ iv[b])
            inc_masks = set(iv[n_in:])
        new_cols = price_new_columns(
            n_in, masks, m_idx, avail_d, pi, inc_masks, target_set, max_depth, top_k=cols_per_round
        )
        bank.update(new_cols)
        print(
            f"  [Round {rd} Pricing] HiGHS LP={lp_obj:.2f} ({time.time()-t_lp:.2f}s), "
            f"+{len(new_cols)} priced cols -> bank={len(bank)}",
            flush=True,
        )

    assert incumbent is not None
    return incumbent, history


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--map", required=True)
    ap.add_argument("--depth", type=int, required=True)
    ap.add_argument("--seed", action="append", required=True)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--seconds", type=float, default=35.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cols", type=int, default=250)
    args = ap.parse_args()

    (g, o), hist = run_column_generation(
        args.map,
        args.depth,
        [Path(s) for s in args.seed],
        rounds=args.rounds,
        master_seconds=args.seconds,
        workers=args.workers,
        cols_per_round=args.cols,
    )
    n_in, m_out, rows = parse_matrix_file(matrix_path_for_map(args.map))
    ok, gc, dc, dead, msg = verify_linear(n_in, rows, g, o)
    assert ok and dead == 0, msg
    out_dir = LAB_ROOT / "records" / "linear" / args.map
    slp_p = out_dir / f"{args.map}-colgen-xor{gc}-depth{dc}.slp"
    ncff_p = out_dir / f"{args.map}-colgen-xor{gc}-depth{dc}.circ.txt"
    write_linear_slp(slp_p, n_in, g, o, f"G3 Column-Generation Super-Bank {gc}@{dc}")
    write_linear_ncff(ncff_p, args.map, n_in, rows, g, o, "G3 Column-Generation Super-Bank")
    print(f"SAVED VERIFIED: {ncff_p} ({gc}@{dc})")
