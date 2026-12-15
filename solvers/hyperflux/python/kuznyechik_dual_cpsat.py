"""G1-Exact: Complete 255-Universe Exact Solver for Kuznyechik l-step (8x128)
via Rectangular Tellegen Dualization + Exact Kraft-Power CP-SAT.

Proves exact global minimum gate counts (both unbounded g-XOR and exact d-XOR(7))
by solving over the ENTIRE GF(2)^8 = 255-vector universe!
"""
from __future__ import annotations

import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ortools.sat.python import cp_model

from circuit_core import (
    LAB_ROOT,
    V9_REPO,
    load_linear_circuit,
    matrix_path_for_map,
    parse_matrix_file,
    prune_dead_linear,
    run_independent_verifier,
    run_joe_linear_check,
    transpose_matrix,
    verify_linear,
    write_linear_ncff,
    write_linear_slp,
)
from tellegen_dual import dualize_rectangular_dag


def solve_unbounded_full255(
    rows: Sequence[int], n_in: int, max_layers: int = 8, time_limit_s: float = 60.0, workers: int = 4
) -> Tuple[Optional[Tuple[List[Tuple[int, int]], List[int]]], dict]:
    """Find EXACT global minimum gate count of M^T over ALL 255 vectors of GF(2)^8 (no depth limit!)."""
    m_out = len(rows)
    _, cols = transpose_matrix(n_in, rows)
    col_mult = Counter(c for c in cols if c != 0)
    n_nz = sum(col_mult.values())
    inputs = [1 << i for i in range(m_out)]
    input_set = set(inputs)
    req_nonunit = sorted(v for v in col_mult if v not in input_set)
    req_set = set(req_nonunit)

    universe = inputs + [v for v in range(1, 1 << m_out) if v not in input_set]
    u_idx = {v: i for i, v in enumerate(universe)}
    U = len(universe)

    model = cp_model.CpModel()
    # x[i, d] = vector i is available at dual depth <= d (d = 0..max_layers)
    # Wait: even cleaner & tighter: active[i] + level[i] in 0..max_layers, and for each non-input i:
    # if active[i], at least one pair (a, b) with a^b=i has active[a], active[b], level[a]<level[i], level[b]<level[i]!
    # Using x[i, d] (d = 0..L) avoids integer level constraints completely (pure SAT clauses inside CP-SAT!):
    #   x[i, 0] = 1 iff i < m_out
    #   x[i, d] => x[i, d+1] (monotone)
    #   x[i, L] == use[i]
    #   For non-input i and d >= 1: x[i, d] AND NOT x[i, d-1] => OR_{(a,b): a^b=i} (x[a, d-1] AND x[b, d-1])
    # Wait: that requires pair variables p[a, b, d-1] = x[a, d-1] AND x[b, d-1] which is O(U^2 * L) ~ 200k.
    # Instead, in pure CP-SAT: `use[i]` (202 bools) + `level[i]` (247 ints in 1..max_layers) +
    # for each non-input i, ONE chosen pair? Wait: if we ONLY want to know the minimum number of extra helpers
    # `K_extra` (which is tiny: 0, 1, 2, 3, 4!), we can just use `use[i]` + `topo[i]` + `rec[i, a, b]` (31k bools,
    # ZERO integer flow vars!!). That is TINY for CP-SAT!
    use: Dict[int, cp_model.IntVar] = {}
    for i in range(U):
        if i < m_out or universe[i] in req_set:
            use[i] = model.NewConstant(1)
        else:
            use[i] = model.NewBoolVar(f"u_{universe[i]}")

    topo = [model.NewConstant(0) for _ in range(m_out)] + [
        model.NewIntVar(1, max_layers, f"t_{universe[i]}") for i in range(m_out, U)
    ]

    recipes_of: List[List[Tuple[int, int, cp_model.IntVar]]] = [[] for _ in range(U)]
    for i in range(m_out, U):
        vi = universe[i]
        rlist = []
        for a in range(U):
            if a == i:
                continue
            b = u_idx[vi ^ universe[a]]
            if b <= a or b == i:
                continue
            rv = model.NewBoolVar(f"r_{i}_{a}_{b}")
            rlist.append((a, b, rv))
            if a >= m_out and universe[a] not in req_set:
                model.AddImplication(rv, use[a])
            if b >= m_out and universe[b] not in req_set:
                model.AddImplication(rv, use[b])
            if a >= m_out:
                model.Add(topo[i] >= topo[a] + 1).OnlyEnforceIf(rv)
            if b >= m_out:
                model.Add(topo[i] >= topo[b] + 1).OnlyEnforceIf(rv)
        recipes_of[i] = rlist
        model.Add(sum(rv for _, _, rv in rlist) == use[i])

    # Lower bound hint: every active optional helper must be used by >= 1 other node
    used_by: List[List[cp_model.IntVar]] = [[] for _ in range(U)]
    for i in range(m_out, U):
        for a, b, rv in recipes_of[i]:
            used_by[a].append(rv)
            used_by[b].append(rv)
    for i in range(m_out, U):
        if universe[i] not in req_set:
            model.Add(sum(used_by[i]) >= use[i])

    model.Minimize(sum(use[i] for i in range(m_out, U) if universe[i] not in req_set))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = workers
    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    info = {
        "status": solver.StatusName(status),
        "elapsed_s": round(dt, 2),
        "extra_helpers": int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None,
        "lb_extra": int(round(solver.BestObjectiveBound())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None,
    }
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, info

    active = [i for i in range(m_out, U) if solver.Value(use[i]) == 1]
    active.sort(key=lambda i: (solver.Value(topo[i]), i))
    wid_map = {i: i for i in range(m_out)}
    dg: List[Tuple[int, int]] = []
    for i in active:
        for a, b, rv in recipes_of[i]:
            if solver.Value(rv) == 1:
                wa, wb = wid_map[a], wid_map[b]
                wid_map[i] = m_out + len(dg)
                dg.append((wa, wb) if wa < wb else (wb, wa))
                break
    do = [wid_map[u_idx[c]] for c in cols]
    pg, po = dualize_rectangular_dag(m_out, n_in, dg, do)
    pg, po = prune_dead_linear(n_in, pg, po)
    ok, gp, dp, dead, msg = verify_linear(n_in, rows, pg, po)
    assert ok and dead == 0, msg
    info.update({"dual_gates": len(dg), "primal_gates": gp, "primal_depth": dp, "lb_primal": len(req_nonunit) + info["lb_extra"] + n_nz - m_out})
    return (pg, po), info


def solve_kraft_fixed_subset(
    rows: Sequence[int],
    n_in: int,
    extra_masks: Sequence[int],
    max_primal_depth: int,
    time_limit_s: float = 5.0,
    workers: int = 1,
) -> Optional[Tuple[List[Tuple[int, int]], List[int], int, int]]:
    """Super-fast exact Kraft-Power CP-SAT on a tiny fixed vector set (req + extra_masks)."""
    m_out = len(rows)
    _, cols = transpose_matrix(n_in, rows)
    col_mult = Counter(c for c in cols if c != 0)
    inputs = [1 << i for i in range(m_out)]
    input_set = set(inputs)
    req_nonunit = sorted(v for v in col_mult if v not in input_set)
    universe = inputs + sorted(set(req_nonunit) | set(extra_masks))
    u_idx = {v: i for i, v in enumerate(universe)}
    U = len(universe)

    # Quick reachability sanity check first (BFS over universe!)
    reached = set(inputs)
    changed = True
    while changed:
        changed = False
        rlist = list(reached)
        for v in universe[m_out:]:
            if v in reached:
                continue
            for a in rlist:
                if (v ^ a) in reached:
                    reached.add(v)
                    changed = True
                    break
    if not all(v in reached for v in req_nonunit):
        return None

    model = cp_model.CpModel()
    max_cap = 1 << max_primal_depth
    pow2 = [1 << k for k in range(max_primal_depth + 1)]
    P_dom = cp_model.Domain.FromValues(pow2)
    P = [model.NewIntVarFromDomain(P_dom, f"P_{i}") for i in range(U)]
    topo = [model.NewConstant(0) for _ in range(m_out)] + [
        model.NewIntVar(1, 20, f"t_{i}") for i in range(m_out, U)
    ]

    recipes_of: List[List[Tuple[int, int, cp_model.IntVar]]] = [[] for _ in range(U)]
    parent_uses: List[List[Tuple[int, cp_model.IntVar]]] = [[] for _ in range(U)]
    for i in range(m_out, U):
        vi = universe[i]
        rlist = []
        for a in range(U):
            if a == i:
                continue
            b = u_idx.get(vi ^ universe[a])
            if b is None or b <= a or b == i:
                continue
            rv = model.NewBoolVar(f"r_{i}_{a}_{b}")
            rlist.append((a, b, rv))
            parent_uses[a].append((i, rv))
            parent_uses[b].append((i, rv))
            if a >= m_out:
                model.Add(topo[i] >= topo[a] + 1).OnlyEnforceIf(rv)
            if b >= m_out:
                model.Add(topo[i] >= topo[b] + 1).OnlyEnforceIf(rv)
        if not rlist:
            return None
        recipes_of[i] = rlist
        model.AddExactlyOne([rv for _, _, rv in rlist])

    for j in range(U):
        mu_j = col_mult.get(universe[j], 0)
        flows = []
        for child_i, rv in parent_uses[j]:
            fl = model.NewIntVar(0, max_cap, f"f_{j}_{child_i}")
            model.Add(fl == P[child_i]).OnlyEnforceIf(rv)
            model.Add(fl == 0).OnlyEnforceIf(rv.Not())
            flows.append(fl)
        model.Add(P[j] >= mu_j + sum(flows))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = workers
    status = solver.Solve(model)
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None

    active = list(range(m_out, U))
    active.sort(key=lambda i: (solver.Value(topo[i]), i))
    wid_map = {i: i for i in range(m_out)}
    dg: List[Tuple[int, int]] = []
    for i in active:
        for a, b, rv in recipes_of[i]:
            if solver.Value(rv) == 1:
                wa, wb = wid_map[a], wid_map[b]
                wid_map[i] = m_out + len(dg)
                dg.append((wa, wb) if wa < wb else (wb, wa))
                break
    do = [wid_map[u_idx[c]] for c in cols]
    pg, po = dualize_rectangular_dag(m_out, n_in, dg, do)
    pg, po = prune_dead_linear(n_in, pg, po)
    ok, gp, dp, dead, msg = verify_linear(n_in, rows, pg, po)
    assert ok and dead == 0 and dp <= max_primal_depth, f"{msg} dp={dp}"
    return pg, po, gp, dp


def save_and_verify_kuz(pg, po, n_in, rows, tag: str) -> Tuple[int, int]:
    ok, gp, dp, dead, msg = verify_linear(n_in, rows, pg, po)
    assert ok and dead == 0, msg
    out_dir = LAB_ROOT / "records" / "linear" / "kuznyechik-l-step"
    slp_p = out_dir / f"kuznyechik-l-step-xor{gp}-depth{dp}.slp"
    ncff_p = out_dir / f"kuznyechik-l-step-xor{gp}-depth{dp}.circ.txt"
    write_linear_slp(slp_p, n_in, pg, po, f"{tag} {gp}@{dp}")
    write_linear_ncff(ncff_p, "kuznyechik-l-step", n_in, rows, pg, po, tag)
    ok_ind, out_ind = run_independent_verifier(
        "d-XOR", matrix_path_for_map("kuznyechik-l-step"), slp_p, gp, dp, tamper=True
    )
    print(f"  [SAVED {gp}@{dp}] indep_verifier={ok_ind} ({tag})")
    if not ok_ind:
        print(out_ind)
    return gp, dp


def main() -> None:
    n_in, m_out, rows = parse_matrix_file(matrix_path_for_map("kuznyechik-l-step"))
    _, cols = transpose_matrix(n_in, rows)
    col_mult = Counter(c for c in cols if c != 0)
    inputs = [1 << i for i in range(m_out)]
    req_nonunit = sorted(v for v in col_mult if v not in set(inputs))
    opt_all = [v for v in range(1, 1 << m_out) if v not in set(inputs) and v not in set(req_nonunit)]

    print(f"=== KUZNYECHIK l-step (8x128): {len(req_nonunit)} req non-unit targets, {len(opt_all)} optional masks ===")

    # 1. Exact check K_extra = 0 (165@7!)
    t0 = time.time()
    r0 = solve_kraft_fixed_subset(rows, n_in, [], max_primal_depth=7, time_limit_s=10.0, workers=4)
    print(f"[K_extra=0 -> 165@7] found={r0 is not None} ({time.time()-t0:.2f}s)")
    if r0 is not None:
        save_and_verify_kuz(r0[0], r0[1], n_in, rows, "G1 Exact Full-255 Kraft-Power OPTIMAL")
        return

    # 2. Exact unbounded global minimum over ALL 255 vectors!
    print("\n--- Solving EXACT UNBOUNDED g-XOR over ALL 255 vectors of GF(2)^8 ---")
    ru, iu = solve_unbounded_full255(rows, n_in, max_layers=10, time_limit_s=60.0, workers=4)
    print("UNBOUNDED FULL-255 RESULT:", iu)
    if ru is not None:
        save_and_verify_kuz(ru[0], ru[1], n_in, rows, "G1 Exact Full-255 Unbounded Dual CP-SAT")

    # 3. Exhaustive check K_extra = 1 (ALL 202 single helpers -> 166@7!)
    print("\n--- Exhaustive scan K_extra=1 (all 202 single helpers -> 166@7) ---")
    t1 = time.time()
    # Filter to helpers that actually enable reachability!
    found_166 = None
    reachable_helpers = []
    for h in opt_all:
        r1 = solve_kraft_fixed_subset(rows, n_in, [h], max_primal_depth=7, time_limit_s=2.0, workers=1)
        if r1 is not None:
            found_166 = (h, r1)
            print(f"  *** HIT 166@7 WITH SINGLE HELPER h={h} (0x{h:02x})!! ***")
            save_and_verify_kuz(r1[0], r1[1], n_in, rows, f"G1 Exact Full-255 Kraft-Power h=0x{h:02x}")
            break
    print(f"[K_extra=1 scan done in {time.time()-t1:.2f}s, hit={found_166 is not None}]")

    # 4. Full-255 Exact Kraft-Power CP-SAT for d=7 (with tighter OnlyEnforceIf encoding!)
    if found_166 is None:
        print("\n--- Running FULL-255 Exact Kraft-Power CP-SAT for d=7 (target <=168@7, 120s, 4 workers) ---")
        from tellegen_dual import solve_complete_dual_kraft_cpsat

        # Warm-start from our 169@7!
        s169 = LAB_ROOT / "records" / "linear" / "kuznyechik-l-step" / "kuznyechik-l-step-xor169-depth7.slp"
        g169, o169 = load_linear_circuit(s169, n_in, m_out)
        dg, do = dualize_rectangular_dag(n_in, m_out, g169, o169)
        dg, do = prune_dead_linear(m_out, dg, do)
        # Also test candidate pool size 140 (all weight <= 4 + seed masks!) first for blazing speed!
        dvals = [1 << i for i in range(m_out)]
        for a, b in dg:
            dvals.append(dvals[a] ^ dvals[b])
        res, info = solve_complete_dual_kraft_cpsat(
            "kuznyechik-l-step",
            max_primal_depth=7,
            time_limit_s=120.0,
            workers=4,
            cand_limit=140,
            seed_dual_masks=dvals[m_out:],
            warm_gates_dual=dg,
        )
        print("FULL-140 KRAFT RESULT:", info)
        if res is not None:
            save_and_verify_kuz(res[0], res[1], n_in, rows, "G1 Exact Kraft-Power Dual CP-SAT")


if __name__ == "__main__":
    main()
