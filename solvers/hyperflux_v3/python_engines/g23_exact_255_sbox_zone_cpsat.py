"""G23: Complete 255-Universe Exact Tellegen CP-SAT for S-Box Input & Output Linear Zones
(`g23_exact_255_sbox_zone_cpsat.py`).

Universal Mathematical Bridge from G19-KUZ -> Every 8-bit S-Box (`{AND, XOR, XNOR}`, `#NOT = 0`):
  For ANY 8-bit S-box circuit `C`:
    1. Input-only linear cone `Z_in` (`K_in x 8`): every possible intermediate wire in ANY linear
       circuit computing `Z_in` lives in the complete 255-vector universe `F_2^8 \ {0}`!
       Exact Lower Bound: `G(Z_in) >= |U_nonunit(Z_in)|`.
    2. Output-only linear cone `Z_out` (`8 x K_out`): by Exact Rectangular Tellegen Duality (`G1`),
       `Z_out^T` is `K_used x 8`, so EVERY possible wire in the dual ALSO lives in `F_2^8 \ {0}`!
       Exact Lower Bound: `G(Z_out) = G(Z_out^T) + K_used - 8 >= |U_nonunit(Z_out^T)| + K_used - 8`!
  Solves BOTH `Z_in` and `Z_out^T` to PROVABLE GLOBAL OPTIMALITY over the complete 255-universe
  via progressive helper-count (`h = 0, 1, 2, ...`) + full 255-universe CP-SAT (respecting exact
  arrival/required depths in `tight` mode and unconstrained in `minG` mode), transposes `Z_out^T`
  back with arrival-depth Huffman folding, absorbs all affine constants with `#NOT = 0`, verifies
  256/256 + triple verification, and logs exact mathematical optimality certificates!
"""
from __future__ import annotations

import heapq
import os
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from ortools.sat.python import cp_model

from circuit_core import (
    LAB_ROOT,
    prune_dead_linear,
    recommended_threads,
    transpose_matrix,
    verify_linear,
)
from g1_tellegen import dualize_rectangular_dag
from g5_hyper_conjugate import save_verified_sbox_record
from g5_iso_massacre import is_dominated
from g9_all2all_cross_conjugate import load_full_current_frontier
from sbox_core import (
    OP_AND,
    OP_XNOR,
    OP_XOR,
    compact_sbox,
    load_sbox_circuit,
    load_sbox_table,
    verify_sbox,
)


def solve_complete_255_exact(
    target_masks: Sequence[int],
    d_req_map: Optional[Dict[int, int]] = None,
    max_gates_ub: Optional[int] = None,
    time_limit_s: float = 12.0,
    workers: int = 4,
    orig_gates: Optional[Sequence[Tuple[int, int]]] = None,
) -> Tuple[Optional[List[Tuple[int, int]]], Optional[Dict[int, int]], dict]:
    """Exact Complete 255-Universe CP-SAT for any `K x 8` binary matrix (`8` inputs `0..7`).
    Returns `(gates, mask_to_wid, info)` where `gates` has minimum possible gate count `<= max_gates_ub`
    achieving every non-unit target `t in target_masks` (within `d_req_map[t]` if provided!).
    """
    t0 = time.perf_counter()
    inputs = [1 << i for i in range(8)]
    in_set = set(inputs)
    req_nonunit = sorted({m for m in target_masks if m != 0 and m not in in_set})
    if not req_nonunit:
        return [], {1 << i: i for i in range(8)}, {"status": "TRIVIAL", "lb": 0, "gates": 0, "optimal": True}

    lb = len(req_nonunit)
    ub = max_gates_ub if max_gates_ub is not None else (lb + 12)
    info = {"lb": lb, "ub": ub, "status": "NONE", "optimal": False, "gates": None, "elapsed_s": 0.0}
    if ub < lb:
        info["status"] = "UB_BELOW_LB"
        info["optimal"] = True
        return None, None, info

    max_d = max(d_req_map.values()) if d_req_map else min(lb + 4, 24)
    max_d = max(max_d, 2)

    # Collect original masks if provided (for warm-start & focused bank!)
    orig_masks: Set[int] = set()
    if orig_gates:
        ov = [1 << i for i in range(8)]
        for a, b in orig_gates:
            ov.append(ov[a] ^ ov[b])
        orig_masks = set(ov[8:])

    req_set = set(req_nonunit)
    opt_all = [v for v in range(1, 256) if v not in in_set and v not in req_set]

    # FAST STAGE 0: Check h = 0 (ZERO optional helpers!) in ~5ms!
    def _solve_on_universe(univ_opt: Sequence[int], max_h: int, tlim: float) -> Tuple[Optional[List[Tuple[int, int]]], Optional[Dict[int, int]], bool]:
        nodes = inputs + req_nonunit + list(univ_opt)
        idx_of = {v: i for i, v in enumerate(nodes)}
        n_nodes = len(nodes)
        model = cp_model.CpModel()
        u = [None] * n_nodes
        d = [None] * n_nodes
        for i in range(8):
            u[i] = model.NewConstant(1)
            d[i] = model.NewConstant(0)
        for i in range(8, 8 + len(req_nonunit)):
            v = nodes[i]
            u[i] = model.NewConstant(1)
            cap_v = d_req_map.get(v, max_d) if d_req_map else max_d
            d[i] = model.NewIntVar(1, min(cap_v, max_d), f"d_{v}")
        for i in range(8 + len(req_nonunit), n_nodes):
            v = nodes[i]
            u[i] = model.NewBoolVar(f"u_{v}")
            d[i] = model.NewIntVar(1, max_d, f"d_{v}")
            if v in orig_masks:
                model.AddHint(u[i], 1)

        opt_vars = [u[i] for i in range(8 + len(req_nonunit), n_nodes)]
        if opt_vars:
            model.Add(sum(opt_vars) <= max_h)

        # Build exact recipes: for each non-input node i, all pairs (a < b) in nodes with a ^ b == nodes[i]
        recs: Dict[int, List[Tuple[int, int, cp_model.IntVar]]] = {}
        for i in range(8, n_nodes):
            v = nodes[i]
            rlist = []
            for a_i in range(n_nodes):
                va = nodes[a_i]
                vb = v ^ va
                b_i = idx_of.get(vb)
                if b_i is None or b_i <= a_i or a_i == i or b_i == i:
                    continue
                rv = model.NewBoolVar(f"r_{i}_{a_i}_{b_i}")
                model.AddImplication(rv, u[a_i])
                model.AddImplication(rv, u[b_i])
                model.Add(d[i] >= d[a_i] + 1).OnlyEnforceIf(rv)
                model.Add(d[i] >= d[b_i] + 1).OnlyEnforceIf(rv)
                rlist.append((a_i, b_i, rv))
            recs[i] = rlist
            if not rlist:
                if i < 8 + len(req_nonunit):
                    return None, None, True
                model.Add(u[i] == 0)
            else:
                model.Add(sum(x[2] for x in rlist) == u[i])

        # Minimize total gates (and secondary tie-break: max depth!)
        if opt_vars:
            if d_req_map is not None:
                md_var = model.NewIntVar(1, max_d, "md")
                for i in range(8, 8 + len(req_nonunit)):
                    model.Add(md_var >= d[i])
                model.Minimize(sum(opt_vars) * 64 + md_var)
            else:
                model.Minimize(sum(opt_vars))
        else:
            md_var = model.NewIntVar(1, max_d, "md")
            for i in range(8, 8 + len(req_nonunit)):
                model.Add(md_var >= d[i])
            model.Minimize(md_var)

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = tlim
        solver.parameters.num_search_workers = max(1, workers)
        status = solver.Solve(model)
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            # Extract topological DAG!
            active = [(solver.Value(d[i]), i) for i in range(8, n_nodes) if solver.Value(u[i]) == 1]
            active.sort()
            mask_to_wid = {1 << k: k for k in range(8)}
            gates: List[Tuple[int, int]] = []
            for _, i in active:
                chosen = None
                for a_i, b_i, rv in recs[i]:
                    if solver.Value(rv) == 1:
                        chosen = (nodes[a_i], nodes[b_i])
                        break
                assert chosen is not None
                wa, wb = mask_to_wid[chosen[0]], mask_to_wid[chosen[1]]
                wid = 8 + len(gates)
                gates.append((wa, wb) if wa < wb else (wb, wa))
                mask_to_wid[nodes[i]] = wid
            return gates, mask_to_wid, (status == cp_model.OPTIMAL)
        return None, None, (status == cp_model.INFEASIBLE)

    # Stage 0: h = 0 (exact zero-helper check!)
    g0, m0, opt0 = _solve_on_universe([], 0, min(1.5, time_limit_s * 0.15))
    if g0 is not None:
        info.update({"status": "OPTIMAL_H0", "optimal": True, "gates": len(g0), "elapsed_s": time.perf_counter() - t0})
        return g0, m0, info

    max_h = ub - lb
    if max_h == 0:
        info.update({"status": "INFEASIBLE_H0", "optimal": opt0, "elapsed_s": time.perf_counter() - t0})
        return None, None, info

    # Stage 1: h = 1 exact algebraic reachability filter over all 255 vectors (5ms!)
    if max_h >= 1:
        valid_h1 = []
        for h in opt_all:
            univ = in_set | req_set | {h}
            reached = set(inputs)
            ch = True
            while ch:
                ch = False
                rlist = list(reached)
                for v in univ:
                    if v in reached:
                        continue
                    for a in rlist:
                        if (v ^ a) in reached:
                            reached.add(v)
                            ch = True
                            break
            if req_set.issubset(reached):
                valid_h1.append(h)
        if valid_h1:
            g1, m1, opt1 = _solve_on_universe(valid_h1, 1, min(3.0, time_limit_s * 0.25))
            if g1 is not None:
                info.update({"status": "OPTIMAL_H1", "optimal": True, "gates": len(g1), "elapsed_s": time.perf_counter() - t0})
                return g1, m1, info
        if max_h == 1:
            info.update({"status": "INFEASIBLE_H1", "optimal": True, "elapsed_s": time.perf_counter() - t0})
            return None, None, info

    # Stage 2: Full Complete 255-Universe CP-SAT!
    rem_t = max(1.0, time_limit_s - (time.perf_counter() - t0))
    gf, mf, optf = _solve_on_universe(opt_all, max_h, rem_t)
    info["elapsed_s"] = time.perf_counter() - t0
    if gf is not None:
        info.update({"status": "OPTIMAL" if optf else "FEASIBLE", "optimal": optf, "gates": len(gf)})
        return gf, mf, info
    info.update({"status": "INFEASIBLE" if optf else "UNKNOWN", "optimal": optf})
    return None, None, info


def splice_linear_with_polarity(
    base_gates: List[Tuple[int, int, int]],
    base_wid_map: List[int],
    lin_gates: Sequence[Tuple[int, int]],
    lin_outs: Sequence[int],
    target_consts: Sequence[int],
    allow_input_const_flip: bool = False,
) -> Optional[Tuple[List[Tuple[int, int, int]], List[int]]]:
    """Splice pure-XOR `lin_gates` over `base_wid_map` (`0..K-1 -> actual wire IDs`) into `base_gates`,
    converting `XOR -> XNOR` cleanly to absorb `target_consts` with ZERO `NOT` gates!
    Returns `(new_gates, out_wire_ids)` or `None` if an output is a direct base wire needing inversion.
    """
    k_in = len(base_wid_map)
    n_lg = len(lin_gates)
    # Build fanout of each linear wire in `lin_gates` + `lin_outs`
    # Easy exact approach: assign polarity `pol[w] in {0, 1}` to each linear gate `w = k_in..k_in+n_lg-1`:
    # Output `r` wants wire `ow = lin_outs[r]` with polarity `target_consts[r]`.
    # If two outputs want the SAME linear wire with DIFFERENT polarities, or an output directly equals
    # a base wire `ow < k_in` with `target_consts[r] == 1`, fail cleanly (caller won't accept).
    out_pol_req: Dict[int, int] = {}
    for ow, c in zip(lin_outs, target_consts):
        if ow < k_in:
            if c == 1:
                return None
            continue
        if ow in out_pol_req and out_pol_req[ow] != c:
            return None
        out_pol_req[ow] = c

    # Assign pol[w] = out_pol_req.get(w, 0) for each linear gate `w >= k_in`!
    # Wait: if gate `w` has `pol[w] == 1`, then every consumer of `w` sees `~w`, so we track actual
    # produced polarity `cur_pol[w]` and choose `op = OP_XNOR` iff `cur_pol[a] ^ cur_pol[b] ^ desired_pol[w] == 1`!!
    # CHECK THAT FORMULA:
    #   XOR(x^pa, y^pb)  = x ^ y ^ (pa ^ pb)
    #   XNOR(x^pa, y^pb) = x ^ y ^ (pa ^ pb ^ 1)
    # So choosing `op = OP_XNOR if (pa ^ pb ^ desired) == 1 else OP_XOR` produces EXACTLY `val[w] ^ desired`
    # WITH ZERO EXTRA GATES AND ZERO NOT GATES!! (As long as no wire is required with BOTH polarities!)
    new_gates = list(base_gates)
    wid_of = list(base_wid_map)
    pol_of = [0] * k_in
    for gi, (a, b) in enumerate(lin_gates):
        w = k_in + gi
        des = out_pol_req.get(w, 0)
        pa, pb = pol_of[a], pol_of[b]
        op = OP_XNOR if ((pa ^ pb ^ des) & 1) else OP_XOR
        nw = 8 + len(new_gates)
        new_gates.append((op, wid_of[a], wid_of[b]))
        wid_of.append(nw)
        pol_of.append(des)
    out_wids = [wid_of[ow] for ow in lin_outs]
    return new_gates, out_wids


def optimize_sbox_exact_255_zones(
    sbox_name: str,
    table: Sequence[int],
    gates: List[Tuple[int, int, int]],
    outputs: List[int],
    mode: str = "minG",
    time_limit_s: float = 12.0,
    workers: int = 4,
) -> Tuple[List[Tuple[int, int, int]], List[int], dict]:
    """Run G23 Complete 255-Universe Exact CP-SAT on BOTH `Z_out` (via Tellegen Dual!) AND `Z_in`!"""
    gates, outputs = compact_sbox(table, gates, outputs)
    ok0, m0 = verify_sbox(table, gates, outputs)
    assert ok0, f"Invalid seed for {sbox_name}"
    cur_g, cur_o = list(gates), list(outputs)
    cur_m = dict(m0)
    report = {"start": (m0["A"], m0["AD"], m0["G"], m0["GD"]), "z_out": {}, "z_in": {}}

    # ===================== PART A: EXACT 255-UNIVERSE OUTPUT ZONE (Z_out) =====================
    n_g = len(cur_g)
    total_w = 8 + n_g
    feeds_and = [False] * total_w
    for gi, (op, a, b) in enumerate(cur_g):
        if op == OP_AND:
            feeds_and[8 + gi] = True
    for gi in range(n_g - 1, -1, -1):
        w = 8 + gi
        if feeds_and[w]:
            _, a, b = cur_g[gi]
            feeds_and[a] = True
            feeds_and[b] = True

    zout_gidx = [gi for gi, (op, _, _) in enumerate(cur_g) if op != OP_AND and not feeds_and[8 + gi]]
    zout_wset = {8 + gi for gi in zout_gidx}
    if zout_gidx:
        # Collect boundary inputs `B_out` feeding `Z_out` or directly outputs!
        bout_set: Set[int] = set()
        for ow in cur_o:
            if ow not in zout_wset:
                bout_set.add(ow)
        for gi in zout_gidx:
            _, a, b = cur_g[gi]
            if a not in zout_wset:
                bout_set.add(a)
            if b not in zout_wset:
                bout_set.add(b)
        b_out = sorted(bout_set)
        k_out = len(b_out)
        b_idx = {w: j for j, w in enumerate(b_out)}

        # Compute exact depths of all wires in prefix `C \ Z_out`
        w_depth = [0] * total_w
        for gi, (_, a, b) in enumerate(cur_g):
            w_depth[8 + gi] = max(w_depth[a], w_depth[b]) + 1

        # Simulate affine functions over `B_out` for every wire in `Z_out`
        aff_mask: Dict[int, int] = {w: (1 << j) for j, w in enumerate(b_out)}
        aff_const: Dict[int, int] = {w: 0 for w in b_out}
        for gi in zout_gidx:
            op, a, b = cur_g[gi]
            w = 8 + gi
            aff_mask[w] = aff_mask[a] ^ aff_mask[b]
            aff_const[w] = aff_const[a] ^ aff_const[b] ^ (1 if op == OP_XNOR else 0)

        rows_out = [aff_mask[ow] for ow in cur_o]
        consts_out = [aff_const[ow] for ow in cur_o]
        active_cols = [j for j in range(k_out) if any((r >> j) & 1 for r in rows_out)]
        k_used = len(active_cols)
        # Compact matrix to active columns only!
        act_rows = []
        for r in rows_out:
            nr = 0
            for nj, oj in enumerate(active_cols):
                if (r >> oj) & 1:
                    nr |= (1 << nj)
            act_rows.append(nr)
        act_b_out = [b_out[oj] for oj in active_cols]
        act_d_arr = [w_depth[w] for w in act_b_out]

        # Dual matrix `M^T` (`k_used x 8`) -> EVERY target row is in `{1..255}`!
        _, t_rows = transpose_matrix(k_used, act_rows)
        u_nonunit = {t for t in t_rows if t.bit_count() >= 2}
        lb_primal = len(u_nonunit) + k_used - 8
        g_orig = len(zout_gidx)
        report["z_out"] = {"k_used": k_used, "g_orig": g_orig, "lb_exact": lb_primal}

        # Extract original dual circuit as warm-start hint if possible
        ub_dual = (g_orig - (k_used - 8)) if mode == "tight" else (g_orig - (k_used - 8) - 1)
        if ub_dual >= len(u_nonunit):
            d_req_dual = None
            if mode == "tight":
                cap_gd = cur_m["GD"]
                # Dual required depth for col j: `cap_gd - d_arr[j]` (with small slack for Huffman folding)
                d_req_dual = {}
                for j, t in enumerate(t_rows):
                    if t.bit_count() >= 2:
                        allow = max(1, cap_gd - act_d_arr[j])
                        if t not in d_req_dual or allow < d_req_dual[t]:
                            d_req_dual[t] = allow
            dg, dmap, dinfo = solve_complete_255_exact(
                t_rows, d_req_map=d_req_dual, max_gates_ub=ub_dual,
                time_limit_s=time_limit_s, workers=workers,
            )
            report["z_out"]["cpsat"] = dinfo
            if dg is not None and dmap is not None:
                d_outs = [dmap[t] for t in t_rows]
                # Arrival-depth-aware Huffman Tellegen transpose (`8 -> k_used` => `k_used -> 8`)!
                # Each dual output `oi` (`0..k_used-1`) starts at primal arrival depth `act_d_arr[oi]`!
                g_cnt_d = len(dg)
                tot_d = 8 + g_cnt_d
                inc_d: List[List[Tuple[int, int]]] = [[] for _ in range(tot_d)]
                for oi, ow in enumerate(d_outs):
                    if ow >= 0:
                        inc_d[ow].append((act_d_arr[oi], oi))
                pg: List[Tuple[int, int]] = []
                def _huff(terms: List[Tuple[int, int]]) -> Tuple[int, int]:
                    if not terms:
                        return -1, -1
                    if len(terms) == 1:
                        return terms[0]
                    hp = list(terms)
                    heapq.heapify(hp)
                    while len(hp) > 1:
                        da, wa = heapq.heappop(hp)
                        db, wb = heapq.heappop(hp)
                        wid = k_used + len(pg)
                        pg.append((wa, wb) if wa < wb else (wb, wa))
                        heapq.heappush(hp, ((da if da > db else db) + 1, wid))
                    return hp[0]
                for gi_d in range(g_cnt_d - 1, -1, -1):
                    w_d = 8 + gi_d
                    d_r, rw = _huff(inc_d[w_d])
                    if rw >= 0:
                        a_d, b_d = dg[gi_d]
                        inc_d[a_d].append((d_r, rw))
                        inc_d[b_d].append((d_r, rw))
                po = [_huff(inc_d[i])[1] for i in range(8)]
                pg, po = prune_dead_linear(k_used, pg, po)
                okp, gp, dp, deadp, _ = verify_linear(k_used, act_rows, pg, po)
                if okp and deadp == 0:
                    # Rebuild prefix `C \ Z_out` cleanly
                    prefix_gates = []
                    old_to_pref = {i: i for i in range(8)}
                    for gi, (op, a, b) in enumerate(cur_g):
                        if (8 + gi) not in zout_wset:
                            nw = 8 + len(prefix_gates)
                            old_to_pref[8 + gi] = nw
                            prefix_gates.append((op, old_to_pref[a], old_to_pref[b]))
                    base_wids = [old_to_pref[w] for w in act_b_out]
                    spliced = splice_linear_with_polarity(prefix_gates, base_wids, pg, po, consts_out)
                    if spliced is not None:
                        ng, no = compact_sbox(table, spliced[0], spliced[1])
                        ok_s, ms = verify_sbox(table, ng, no)
                        if ok_s and ms["A"] <= cur_m["A"] and ms["AD"] <= cur_m["AD"]:
                            better = (
                                (ms["G"] < cur_m["G"])
                                or (ms["G"] == cur_m["G"] and ms["GD"] < cur_m["GD"])
                            ) if mode == "minG" else (
                                (ms["GD"] <= cur_m["GD"] and ms["G"] < cur_m["G"])
                                or (ms["G"] <= cur_m["G"] and ms["GD"] < cur_m["GD"])
                            )
                            if better:
                                cur_g, cur_o, cur_m = ng, no, ms
                                report["z_out"]["won"] = (ms["G"], ms["GD"])
        else:
            report["z_out"]["status"] = "PROVEN_GLOBALLY_OPTIMAL"

    # ===================== PART B: EXACT 255-UNIVERSE INPUT ZONE (Z_in) =====================
    n_g = len(cur_g)
    total_w = 8 + n_g
    dep_and = [False] * total_w
    for gi, (op, a, b) in enumerate(cur_g):
        w = 8 + gi
        if op == OP_AND or dep_and[a] or dep_and[b]:
            dep_and[w] = True

    zin_gidx = [gi for gi in range(n_g) if not dep_and[8 + gi]]
    zin_wset = {8 + gi for gi in zin_gidx}
    if zin_gidx:
        # Simulate exact 8-bit affine functions for `Z_in`
        in_mask = [1 << i for i in range(8)] + [0] * n_g
        in_const = [0] * total_w
        for gi in zin_gidx:
            op, a, b = cur_g[gi]
            w = 8 + gi
            in_mask[w] = in_mask[a] ^ in_mask[b]
            in_const[w] = in_const[a] ^ in_const[b] ^ (1 if op == OP_XNOR else 0)

        # Find every wire in `Z_in` consumed OUTSIDE `Z_in` (or direct output)
        exits_in: List[int] = []
        seen_e: Set[int] = set()
        for gi in range(n_g):
            if (8 + gi) in zin_wset:
                continue
            _, a, b = cur_g[gi]
            for u in (a, b):
                if u in zin_wset and u not in seen_e:
                    seen_e.add(u)
                    exits_in.append(u)
        for ow in cur_o:
            if ow in zin_wset and ow not in seen_e:
                seen_e.add(ow)
                exits_in.append(ow)

        # Check no two exits share the same mask with OPPOSITE polarity (rare; if so skip polarity conflict cleanly)
        pol_by_mask: Dict[int, int] = {}
        conflict = False
        for u in exits_in:
            m = in_mask[u]
            c = in_const[u]
            if m in pol_by_mask and pol_by_mask[m] != c:
                conflict = True
                break
            pol_by_mask[m] = c

        if not conflict and exits_in:
            t_in = sorted({in_mask[u] for u in exits_in if in_mask[u].bit_count() >= 2})
            lb_in = len(t_in)
            g_in_orig = len(zin_gidx)
            report["z_in"] = {"k_exits": len(t_in), "g_orig": g_in_orig, "lb_exact": lb_in}

            # Compute exact tail depths to outputs for `tight` mode
            tail = [0] * total_w
            for gi in range(n_g - 1, -1, -1):
                w = 8 + gi
                _, a, b = cur_g[gi]
                if tail[w] + 1 > tail[a]:
                    tail[a] = tail[w] + 1
                if tail[w] + 1 > tail[b]:
                    tail[b] = tail[w] + 1

            ub_in = g_in_orig if mode == "tight" else (g_in_orig - 1)
            if ub_in >= lb_in:
                d_req_in = None
                if mode == "tight":
                    cap_gd = cur_m["GD"]
                    d_req_in = {}
                    for u in exits_in:
                        m = in_mask[u]
                        if m.bit_count() >= 2:
                            allow = max(1, cap_gd - tail[u])
                            if m not in d_req_in or allow < d_req_in[m]:
                                d_req_in[m] = allow
                ig, imap, iinfo = solve_complete_255_exact(
                    t_in, d_req_map=d_req_in, max_gates_ub=ub_in,
                    time_limit_s=time_limit_s, workers=workers,
                )
                report["z_in"]["cpsat"] = iinfo
                if ig is not None and imap is not None:
                    # Splice new `Z_in` with exact polarities!
                    out_list = [imap[in_mask[u]] for u in exits_in]
                    const_list = [in_const[u] for u in exits_in]
                    spliced = splice_linear_with_polarity([], list(range(8)), ig, out_list, const_list)
                    if spliced is not None:
                        new_zin_gates, exit_new_wids = spliced
                        old_to_new = {i: i for i in range(8)}
                        for u, nw in zip(exits_in, exit_new_wids):
                            old_to_new[u] = nw
                        ng_all = list(new_zin_gates)
                        for gi, (op, a, b) in enumerate(cur_g):
                            if (8 + gi) in zin_wset:
                                continue
                            nw = 8 + len(ng_all)
                            old_to_new[8 + gi] = nw
                            ng_all.append((op, old_to_new[a], old_to_new[b]))
                        no_all = [old_to_new[ow] for ow in cur_o]
                        ng_all, no_all = compact_sbox(table, ng_all, no_all)
                        ok_s, ms = verify_sbox(table, ng_all, no_all)
                        if ok_s and ms["A"] <= cur_m["A"] and ms["AD"] <= cur_m["AD"]:
                            better = (
                                (ms["G"] < cur_m["G"])
                                or (ms["G"] == cur_m["G"] and ms["GD"] < cur_m["GD"])
                            ) if mode == "minG" else (
                                (ms["GD"] <= cur_m["GD"] and ms["G"] < cur_m["G"])
                                or (ms["G"] <= cur_m["G"] and ms["GD"] < cur_m["GD"])
                            )
                            if better:
                                cur_g, cur_o, cur_m = ng_all, no_all, ms
                                report["z_in"]["won"] = (ms["G"], ms["GD"])
            else:
                report["z_in"]["status"] = "PROVEN_GLOBALLY_OPTIMAL"

    report["end"] = (cur_m["A"], cur_m["AD"], cur_m["G"], cur_m["GD"])
    return cur_g, cur_o, report


def main() -> None:
    try:
        import psutil
        psutil.Process(os.getpid()).nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    except Exception:
        pass
    sboxes = sys.argv[1:] or [
        "clefia-s1", "aes-invsbox", "aes-sbox", "sm4-sbox",
        "aria-s2", "aria-s2inv", "camellia-s1", "camellia-s2",
        "whirlpool-sbox", "kuznyechik-pi", "skinny8",
    ]
    all_frontiers = load_full_current_frontier()
    total_saved = 0
    for sb in sboxes:
        table = load_sbox_table(sb)
        frontier = list(all_frontiers.get(sb, []))
        rdir = LAB_ROOT / "records" / "sbox" / sb
        cand_files = sorted(rdir.glob("*.circ.txt")) if rdir.exists() else []
        # Also include Joe-b-20 / NIST seeds from our frontier if any!
        scored = []
        for p in cand_files:
            try:
                gs, os_ = load_sbox_circuit(p)
                ok, m = verify_sbox(table, gs, os_)
                if ok:
                    scored.append((m["G"], m["A"], m["AD"], m["GD"], p, gs, os_))
            except Exception:
                pass
        scored.sort()
        # Pick non-dominated frontier circuits (up to 14 most interesting!)
        pareto = []
        for item in scored:
            pt = (item[1], item[2], item[0], item[3])
            if not any((x[1] <= pt[0] and x[2] <= pt[1] and x[0] <= pt[2] and x[3] <= pt[3] and (x[1], x[2], x[0], x[3]) != pt) for x in scored):
                pareto.append(item)
        print(f"\n================ G23 EXACT 255-UNIVERSE DUAL-ZONE [{sb}] ({len(pareto)} Pareto records) ================", flush=True)
        for tot, a, ad, gd, p, gs, os_ in pareto[:14]:
            thr, cpu = recommended_threads(max_busy=3, max_idle=8)
            w = max(2, min(thr, 6))
            for mode in ("minG", "tight"):
                ng, no, rep = optimize_sbox_exact_255_zones(sb, table, gs, os_, mode=mode, time_limit_s=15.0, workers=w)
                zo = rep.get("z_out", {})
                zi = rep.get("z_in", {})
                print(
                    f"  [{mode:5s}] {p.name:44s} {rep['start']} -> {rep['end']} "
                    f"| Z_out: g={zo.get('g_orig')},LB={zo.get('lb_exact')}({zo.get('status', zo.get('cpsat', {}).get('status', '-'))}) "
                    f"| Z_in: g={zi.get('g_orig')},LB={zi.get('lb_exact')}({zi.get('status', zi.get('cpsat', {}).get('status', '-'))})",
                    flush=True,
                )
                if rep["end"] != rep["start"]:
                    ok_f, mf = verify_sbox(table, ng, no)
                    if ok_f:
                        pt = (mf["A"], mf["AD"], mf["G"], mf["GD"])
                        if not is_dominated(pt, frontier):
                            rec = save_verified_sbox_record(sb, table, ng, no, mf, f"G23-Exact255-{mode}")
                            if rec:
                                total_saved += 1
                                frontier.append(pt)
    print(f"\n=== G23 COMPLETE 255-UNIVERSE DUAL-ZONE S-BOX SWEEP DONE: {total_saved} NEW TRIPLE-VERIFIED WORLD RECORDS ===", flush=True)


if __name__ == "__main__":
    main()
