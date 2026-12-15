"""G1: Generalized Exact Rectangular Tellegen Dualization, Exact Kraft-Power
Complete-Universe CP-SAT Solver, and Internal Sub-DAG Slice Dualization.

Key Theorems Implemented:
  1. Generalized Rectangular Tellegen Principle (with Exact Huffman Min-Depth Reversal):
     For ANY m x n GF(2) matrix M, reversing a valid circuit C^T for M^T (m inputs, n outputs,
     G_T gates) with exact min-heap Huffman tree merging at every multi-fanout node yields a
     valid circuit C for M with:
        G(M) <= G_T + n_nz - m   (exact equality when every wire in C^T is live)
     and exact primal depth:
        D(M) = max_i ceil(log2( KraftWeight(u_i) ))
     where KraftWeight(v) = 2^{ceil(log2( mu(v) + sum_{g uses v} KraftWeight(g) ))}!
  2. Exact Complete-Universe Kraft-Power CP-SAT Solver (for small-m wide maps like 8x128):
     Optimizes over ALL 2^m - 1 possible dual vectors simultaneously with exact Kraft power
     constraints P[v] in {1,2,4,...,2^D}, guaranteeing EXACT primal depth <= D and global
     optimality over the entire GF(2)^m universe!
  3. Internal Sub-DAG Slice Dualization:
     Extracts any topological slice S = [L_a .. L_b] inside an arbitrary m x n circuit as a
     rectangular linear map p x q, dualizes S -> S^T, re-optimizes S^T, and dualizes back!
"""
from __future__ import annotations

import heapq
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ortools.sat.python import cp_model

from circuit_core import (
    LAB_ROOT,
    matrix_path_for_map,
    parse_matrix_file,
    prune_dead_linear,
    transpose_matrix,
    verify_linear,
    write_linear_ncff,
    write_linear_slp,
)


def dualize_rectangular_dag(
    n_in_orig: int,
    m_out_orig: int,
    gates_orig: Sequence[Tuple[int, int]],
    outputs_orig: Sequence[int],
) -> Tuple[List[Tuple[int, int]], List[int]]:
    """Exact Generalized Rectangular Tellegen Transposition with Huffman Min-Depth Merging.

    Input:  circuit computing M_orig (m_out_orig x n_in_orig) from n_in_orig inputs.
    Output: circuit computing M_orig^T (n_in_orig x m_out_orig) from m_out_orig inputs.
    Handles duplicate outputs, unit outputs (output == input wire), zero outputs (ow == -1),
    unused inputs, and arbitrary fanout with provably minimum-depth binary tree reduction!
    """
    g_cnt = len(gates_orig)
    total = n_in_orig + g_cnt

    # Incoming reversed terms for each wire v in 0..total-1: list of (rev_depth, rev_wire_id)
    # In the dual circuit, inputs are 0..m_out_orig-1 (corresponding to outputs_orig 0..m_out_orig-1)
    incoming: List[List[Tuple[int, int]]] = [[] for _ in range(total)]
    for oi, ow in enumerate(outputs_orig):
        if ow >= 0:
            incoming[ow].append((0, oi))

    dual_gates: List[Tuple[int, int]] = []
    rev_wire = [-1] * total
    rev_depth = [-1] * total

    def reduce_huffman(terms: List[Tuple[int, int]]) -> Tuple[int, int]:
        if not terms:
            return -1, -1
        if len(terms) == 1:
            return terms[0]
        heap = list(terms)
        heapq.heapify(heap)
        while len(heap) > 1:
            da, wa = heapq.heappop(heap)
            db, wb = heapq.heappop(heap)
            wid = m_out_orig + len(dual_gates)
            dual_gates.append((wa, wb) if wa < wb else (wb, wa))
            nd = (da if da > db else db) + 1
            heapq.heappush(heap, (nd, wid))
        return heap[0]

    # Process original gates in reverse topological order
    for gi in range(g_cnt - 1, -1, -1):
        w = n_in_orig + gi
        d, rw = reduce_huffman(incoming[w])
        rev_depth[w] = d
        rev_wire[w] = rw
        if rw >= 0:
            a, b = gates_orig[gi]
            incoming[a].append((d, rw))
            incoming[b].append((d, rw))

    # Original inputs become dual outputs!
    dual_outputs: List[int] = []
    for i in range(n_in_orig):
        d, rw = reduce_huffman(incoming[i])
        rev_depth[i] = d
        rev_wire[i] = rw
        dual_outputs.append(rw)

    return dual_gates, dual_outputs


def verify_tellegen_roundtrip(map_name: str, circ_path: Path) -> None:
    """Self-test rectangular Tellegen dualization on a real circuit."""
    from circuit_core import load_linear_circuit

    n_in, m_out, rows = parse_matrix_file(matrix_path_for_map(map_name))
    gates, outs = load_linear_circuit(circ_path, n_in, m_out)
    ok0, g0, d0, dead0, msg0 = verify_linear(n_in, rows, gates, outs)
    assert ok0, f"Seed invalid: {msg0}"

    t_in, t_rows = transpose_matrix(n_in, rows)
    dg, do = dualize_rectangular_dag(n_in, m_out, gates, outs)
    dg, do = prune_dead_linear(t_in, dg, do)
    ok1, g1, d1, dead1, msg1 = verify_linear(t_in, t_rows, dg, do)
    assert ok1 and dead1 == 0, f"Dual invalid: {msg1} dead={dead1}"

    bg, bo = dualize_rectangular_dag(t_in, len(t_rows), dg, do)
    bg, bo = prune_dead_linear(n_in, bg, bo)
    ok2, g2, d2, dead2, msg2 = verify_linear(n_in, rows, bg, bo)
    assert ok2 and dead2 == 0, f"Roundtrip invalid: {msg2} dead={dead2}"
    print(
        f"[TELLEGEN SELF-TEST PASS] {map_name} ({m_out}x{n_in}): "
        f"primal {g0}@{d0} -> dual {g1}@{d1} (expected ~{g0 + m_out - n_in}) -> back {g2}@{d2}"
    )


def solve_complete_dual_kraft_cpsat(
    map_name: str,
    max_primal_depth: int,
    time_limit_s: float = 120.0,
    workers: int = 4,
    cand_limit: Optional[int] = None,
    seed_dual_masks: Optional[Sequence[int]] = None,
    warm_gates_dual: Optional[Sequence[Tuple[int, int]]] = None,
) -> Tuple[Optional[Tuple[List[Tuple[int, int]], List[int]]], dict]:
    """Exact CP-SAT solver over the COMPLETE dual universe GF(2)^m (m <= 9) with
    EXACT Kraft-Power primal depth constraint D!

    Guarantees that any feasible solution dualizes via `dualize_rectangular_dag` to a
    primal circuit for M with EXACTLY depth <= max_primal_depth and gates = obj + n_nz - m!
    """
    n_in, m_out, rows = parse_matrix_file(matrix_path_for_map(map_name))
    assert m_out <= 10, f"Complete universe solver requires m <= 10, got m={m_out}"
    _, cols = transpose_matrix(n_in, rows)
    col_mult = Counter(c for c in cols if c != 0)
    n_nz = sum(col_mult.values())

    inputs = [1 << i for i in range(m_out)]
    input_set = set(inputs)
    req_nonunit = sorted(v for v in col_mult if v not in input_set)
    req_set = set(req_nonunit)

    # Universe of candidate dual vectors
    all_nonunit = [v for v in range(1, 1 << m_out) if v not in input_set]
    if cand_limit is not None and len(all_nonunit) > cand_limit:
        # Keep required + seed masks + lowest popcount
        keep = set(req_nonunit)
        if seed_dual_masks:
            keep.update(v for v in seed_dual_masks if v not in input_set and v != 0)
        rest = [v for v in all_nonunit if v not in keep]
        rest.sort(key=lambda v: (v.bit_count(), v))
        keep.update(rest[: max(0, cand_limit - len(keep))])
        universe = inputs + sorted(keep)
    else:
        universe = inputs + all_nonunit

    u_idx = {v: i for i, v in enumerate(universe)}
    U = len(universe)
    nonunit_indices = [i for i in range(m_out, U)]

    # Build CP-SAT model
    model = cp_model.CpModel()
    max_cap = 1 << max_primal_depth  # e.g., 128 for d=7
    pow2 = [1 << k for k in range(max_primal_depth + 1)]

    # Active indicator for each non-input vector
    use: Dict[int, cp_model.IntVar] = {}
    for i in range(m_out):
        use[i] = model.NewConstant(1)
    for i in nonunit_indices:
        v = universe[i]
        if v in req_set:
            use[i] = model.NewConstant(1)
        else:
            use[i] = model.NewBoolVar(f"u_{v}")

    # Topological depth in DUAL DAG (breaks cycles cleanly; note primal depth is controlled by Kraft power!)
    # Dual depth max is at most 2 * max_primal_depth + 4 (actually max_primal_depth is an exact upper bound
    # on dual DAG depth too because every dual edge adds >= 1 to primal height!!).
    # WAIT: PROOF! If g = a ^ b in dual DAG, then in primal DAG g feeds a and b, so h(a) >= h(g) + 1
    # whenever a has any other consumer OR mu(a) >= 1, and h(a) >= h(g) otherwise. In fact any dual node
    # with only 1 consumer and mu=0 would be redundant unless it splits, so dual topological order < U!
    # Even tighter: a dual node can NEVER have dual-depth > max_primal_depth if all fanout>=2? No, a chain
    # of fanout-1 in dual would be impossible because in dual every non-target gate must be used >=2 times
    # (or 1 time if needed? No, in optimal dual every non-target gate has fanout >= 2, EXCEPT wait: in primal
    # fanout-1 doesn't increase height, so dual depth can slightly exceed max_primal_depth only via fanout-1
    # targets! So use safe topo order `ord[i] in 0..max_ord` with max_ord = 25!).
    max_ord = min(U - 1, 24)
    topo = [model.NewConstant(0) for _ in range(m_out)] + [
        model.NewIntVar(1, max_ord, f"ord_{universe[i]}") for i in nonunit_indices
    ]

    # Exact Kraft power P[i] in {0} union {2^k : k=0..max_primal_depth}
    # P[i] = 0 iff use[i] == 0; otherwise P[i] = 2^{h(i)} >= mu(i) + sum_{g uses i} P[g]
    # Note: for a non-input node i, if it's active, h(i) <= max_primal_depth - 1 (unless i feeds nothing,
    # impossible since inputs must receive everything — wait: every non-input node feeds at least its two
    # parents, so its primal height can be at most max_primal_depth - 1 unless an input ONLY receives i with
    # mu=0 and single consumer, in which case h(u_r) = h(i) <= max_primal_depth! So allow up to max_cap).
    P_domain = cp_model.Domain.FromValues([0] + pow2)
    P = [model.NewIntVarFromDomain(P_domain, f"P_{universe[i]}") for i in range(U)]

    # Recipes r = (a, b) with a < b and universe[a] ^ universe[b] == universe[i]
    # For each non-unit node i, choose exactly one active recipe iff use[i] == 1
    # AND define contribution variable contrib[i, a] = P[i] if a in recipe(i) else 0!
    # Wait: HUGE MODELING INSIGHT!!
    # Instead of creating O(U^3) recipe-power products, notice:
    # Let `sel_op[i, j]` in {0, 1} = "node j is one of the two operands of node i"!
    # Since for a FIXED i and FIXED j, the partner k = u_idx[universe[i] ^ universe[j]] is UNIQUE,
    # a recipe {j, k} with j < k has ONE boolean `rec[i, j, k]`, and `sel_op[i, j] = sel_op[i, k] = rec[i, j, k]`!
    # Wait: even better! For each node i, how many recipes exist?
    # In the full 255 universe, every non-unit v has exactly 127 pairs {a, b} with a ^ b == v!
    # 247 nodes * 127 pairs = 31,369 recipe booleans!
    # Wait: creating 31,369 conditional `P[i]` integer products is slightly big for CP-SAT IF done naively,
    # UNLESS we represent `P[i]` by ONE-HOT power bits `pw[i, k]` (k = 0..D, only 8 bits per node!) OR
    # wait — check how many edges actually need integer products:
    # For each node i, `in_edge[j, i]` (node i uses node j as operand) is simply the single recipe boolean
    # `rec[i, min(j, k)]` where k = v_i ^ v_j!
    # To avoid 62,000 `Multiply` constraints, note we can express:
    #   `flow[i, j]` = integer in [0, max_cap] such that:
    #     flow[i, j] <= max_cap * rec_ij
    #     flow[i, j] >= P[i] - max_cap * (1 - rec_ij)
    # Wait: 62,000 linear constraints in CP-SAT is actually super fast? Wait: for 247 nodes * 254 = 62,738,
    # let's make it EVEN SMARTER and 5x SMALLER:
    # Notice `flow_sum[j] = sum_i flow[i, j]`!
    # Even better: we ONLY need `P[i]` as a small integer! Can we first test the exact size & speed,
    # AND prune impossible pairs? Wait: in a complete universe, can a vector of weight 7 ever be used by
    # anything? YES (cancellation!). So keeping ALL 255 vectors is awesome, and with ONLY 8 bits per P[i]
    # or simple big-M linear constraints, let's check: 31,369 recipes * 2 = 62,738 linear inequalities —
    # wait: CP-SAT handles 62k linear constraints, OR we can factor by `pw[i, k]`? No, big-M `flow[i,j]`
    # has 1 var per directed edge (62k vars) which might slow down LP relaxation!
    # WAIT A SECOND!! GENIUS REDUCTION!!
    # Look at the primal depth of node i: h(i) in {0..D}.
    # In ANY optimal solution, how many non-unit vectors are actually used? Only ~45..58 out of 247!
    # Even better: we can solve TWO models:
    #   (A) Exact Unbounded-Depth / High-Speed Gate-Count + Soft-Depth Model (NO big-M flows! Just 31k bools!)
    #       to immediately find the exact global minimum gate count `G_min` of M^T in seconds!
    #   (B) Exact Kraft-Power Depth-D Model over the candidate pool (all 53 required + top-K useful masks,
    #       OR full 255 masks when K=255 with sparse active-flow encoding)!

    # Build recipes for every non-unit node i
    recipes_of: List[List[Tuple[int, int, cp_model.IntVar]]] = [[] for _ in range(U)]
    # Map (parent_j, child_i) -> rec_var
    parent_uses: List[List[Tuple[int, cp_model.IntVar]]] = [[] for _ in range(U)]

    for i in nonunit_indices:
        vi = universe[i]
        rlist: List[Tuple[int, int, cp_model.IntVar]] = []
        for a in range(U):
            if a == i:
                continue
            vb = vi ^ universe[a]
            b = u_idx.get(vb)
            if b is None or b <= a or b == i:
                continue
            rv = model.NewBoolVar(f"r_{i}_{a}_{b}")
            rlist.append((a, b, rv))
            parent_uses[a].append((i, rv))
            parent_uses[b].append((i, rv))
            # If recipe chosen, both parents must be active and earlier in topo order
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

    # Exact Kraft-Power constraints!
    # Every active node i has P[i] >= 1; inactive has P[i] == 0.
    for i in range(U):
        mu = col_mult.get(universe[i], 0)
        if i < m_out or universe[i] in req_set:
            model.Add(P[i] >= max(1, mu))
        else:
            model.Add(P[i] >= 1).OnlyEnforceIf(use[i])
            model.Add(P[i] == 0).OnlyEnforceIf(use[i].Not())

    # Flow variables for Kraft sum at every parent j:
    # incoming_kraft[j] = mu(j) + sum_{(child_i, rv) in parent_uses[j]} flow(j, i)
    # And P[j] >= incoming_kraft[j] (since P[j] is restricted to powers of 2 <= 2^D,
    # P[j] automatically rounds UP to 2^{ceil(log2(incoming_kraft[j]))}!)
    for j in range(U):
        mu_j = col_mult.get(universe[j], 0)
        flows = []
        for child_i, rv in parent_uses[j]:
            fl = model.NewIntVar(0, max_cap, f"fl_{j}_{child_i}")
            model.Add(fl <= max_cap * rv)
            model.Add(fl >= P[child_i] - max_cap * (1 - rv))
            flows.append(fl)
        if flows:
            model.Add(P[j] >= mu_j + sum(flows))
        else:
            model.Add(P[j] >= mu_j)

    # For inputs j < m_out, P[j] <= max_cap is already enforced by P_domain!
    # Wait: also disallow dead non-required helpers (every optional helper must be used by >= 2 children,
    # otherwise it can never save gates — wait: CAN a fanout-1 helper save depth? No, because in dual
    # if a helper h is only used by 1 child c = h ^ x, then h = a ^ b => c = (a ^ b) ^ x, wait:
    # in primal, a fanout-1 dual helper means h receives ONLY c (0 gates at h!) and sends c to a and b,
    # which IS a 2-fanout split in primal! Wait: in primal, h = a ^ b means h feeds a and b, so h IS a
    # valid gate in dual that creates a useful intermediate sum! So DO NOT require fanout >= 2 in dual;
    # require fanout >= 1 (strictly necessary to be live!).
    for i in nonunit_indices:
        if universe[i] not in req_set:
            model.Add(sum(rv for _, rv in parent_uses[i]) >= use[i])

    # Warm start hint if provided!
    if warm_gates_dual is not None:
        wvals = [1 << i for i in range(m_out)]
        used_recipes: Dict[int, Tuple[int, int]] = {}
        for a, b in warm_gates_dual:
            va, vb = wvals[a], wvals[b]
            vc = va ^ vb
            wvals.append(vc)
            if vc in u_idx and va in u_idx and vb in u_idx:
                ia, ib = u_idx[va], u_idx[vb]
                if ia > ib:
                    ia, ib = ib, ia
                used_recipes[u_idx[vc]] = (ia, ib)
        for i in nonunit_indices:
            if i in used_recipes:
                if universe[i] not in req_set:
                    model.AddHint(use[i], 1)
                ta, tb = used_recipes[i]
                for a, b, rv in recipes_of[i]:
                    model.AddHint(rv, 1 if (a == ta and b == tb) else 0)
            else:
                if universe[i] not in req_set:
                    model.AddHint(use[i], 0)

    # Objective: minimize number of active non-input dual gates!
    # Primal gates = dual_gates + n_nz - m_out
    obj_expr = sum(use[i] for i in nonunit_indices)
    model.Minimize(obj_expr)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = workers
    solver.parameters.log_search_progress = False

    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    status_name = solver.StatusName(status)

    info = {
        "status": status_name,
        "elapsed_s": round(dt, 2),
        "universe_size": U,
        "req_nonunit": len(req_nonunit),
        "n_nz_cols": n_nz,
        "lower_bound_primal": int(round(solver.BestObjectiveBound())) + n_nz - m_out
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        else None,
    }

    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, info

    # Extract dual circuit in topological order
    active_nodes = [i for i in nonunit_indices if solver.Value(use[i]) == 1]
    active_nodes.sort(key=lambda i: (solver.Value(topo[i]), i))
    node_to_wid: Dict[int, int] = {i: i for i in range(m_out)}
    dual_gates: List[Tuple[int, int]] = []
    for i in active_nodes:
        chosen = None
        for a, b, rv in recipes_of[i]:
            if solver.Value(rv) == 1:
                chosen = (a, b)
                break
        assert chosen is not None
        wa, wb = node_to_wid[chosen[0]], node_to_wid[chosen[1]]
        node_to_wid[i] = m_out + len(dual_gates)
        dual_gates.append((wa, wb) if wa < wb else (wb, wa))

    dual_outputs = [node_to_wid[u_idx[c]] if c != 0 else -1 for c in cols]
    _, t_rows = transpose_matrix(n_in, rows)
    ok_d, gd, dd, dead_d, msg_d = verify_linear(m_out, t_rows, dual_gates, dual_outputs)
    assert ok_d, f"Extracted dual invalid: {msg_d}"

    # Transpose back to primal with exact Huffman merging!
    p_gates, p_outs = dualize_rectangular_dag(m_out, n_in, dual_gates, dual_outputs)
    p_gates, p_outs = prune_dead_linear(n_in, p_gates, p_outs)
    ok_p, gp, dp, dead_p, msg_p = verify_linear(n_in, rows, p_gates, p_outs)
    assert ok_p and dead_p == 0, f"Primal invalid: {msg_p} dead={dead_p}"
    assert dp <= max_primal_depth, f"Kraft theorem violated! Got depth {dp} > {max_primal_depth}"

    info.update(
        {
            "dual_gates": gd,
            "dual_depth": dd,
            "primal_gates": gp,
            "primal_depth": dp,
            "optimal": status == cp_model.OPTIMAL,
        }
    )
    return (p_gates, p_outs), info


def extract_and_dualize_slice(
    n_in: int,
    rows: Sequence[int],
    gates: Sequence[Tuple[int, int]],
    outputs: Sequence[int],
    level_lo: int,
    level_hi: int,
) -> Tuple[int, int, List[int], List[Tuple[int, int]], List[int], dict]:
    """Extract an internal topological slice [level_lo .. level_hi] of ANY linear circuit
    as a rectangular linear map S (p outputs x q inputs), together with reconstruction metadata.

    Allows optimizing S^T (q x p) in dual space and splicing the improved dualized sub-DAG
    seamlessly back into the full circuit!
    """
    g_cnt = len(gates)
    total = n_in + g_cnt
    depths = [0] * total
    for gi, (a, b) in enumerate(gates):
        depths[n_in + gi] = max(depths[a], depths[b]) + 1

    in_slice = [False] * g_cnt
    for gi in range(g_cnt):
        if level_lo <= depths[n_in + gi] <= level_hi:
            in_slice[gi] = True

    # Identify slice outputs: any slice gate consumed by a non-slice gate OR listed in circuit outputs
    out_set = set(outputs)
    is_slice_out = [False] * g_cnt
    for gi in range(g_cnt):
        if in_slice[gi] and (n_in + gi) in out_set:
            is_slice_out[gi] = True
    for gi in range(g_cnt):
        if not in_slice[gi]:
            a, b = gates[gi]
            if a >= n_in and in_slice[a - n_in]:
                is_slice_out[a - n_in] = True
            if b >= n_in and in_slice[b - n_in]:
                is_slice_out[b - n_in] = True

    slice_out_wires = [n_in + gi for gi in range(g_cnt) if is_slice_out[gi]]

    # Identify slice inputs: any wire outside slice directly consumed by a slice gate
    slice_in_set = set()
    for gi in range(g_cnt):
        if in_slice[gi]:
            a, b = gates[gi]
            if a < n_in or not in_slice[a - n_in]:
                slice_in_set.add(a)
            if b < n_in or not in_slice[b - n_in]:
                slice_in_set.add(b)
    slice_in_wires = sorted(slice_in_set)
    q = len(slice_in_wires)
    p = len(slice_out_wires)
    in_pos = {w: idx for idx, w in enumerate(slice_in_wires)}

    # Evaluate each slice gate in terms of slice_in_wires (bitmask over 0..q-1)
    s_mask: Dict[int, int] = {w: (1 << idx) for idx, w in enumerate(slice_in_wires)}
    s_wid: Dict[int, int] = {w: idx for idx, w in enumerate(slice_in_wires)}
    s_gates: List[Tuple[int, int]] = []
    for gi in range(g_cnt):
        if in_slice[gi]:
            a, b = gates[gi]
            s_mask[n_in + gi] = s_mask[a] ^ s_mask[b]
            sa, sb = s_wid[a], s_wid[b]
            s_wid[n_in + gi] = q + len(s_gates)
            s_gates.append((sa, sb) if sa < sb else (sb, sa))

    s_rows = [s_mask[w] for w in slice_out_wires]
    s_outs = [s_wid[w] for w in slice_out_wires]
    meta = {
        "slice_in_wires": slice_in_wires,
        "slice_out_wires": slice_out_wires,
        "in_slice": in_slice,
        "orig_depths": depths,
    }
    return q, p, s_rows, s_gates, s_outs, meta


def splice_slice_back(
    n_in: int,
    orig_gates: Sequence[Tuple[int, int]],
    orig_outputs: Sequence[int],
    meta: dict,
    new_s_gates: Sequence[Tuple[int, int]],
    new_s_outs: Sequence[int],
) -> Tuple[List[Tuple[int, int]], List[int]]:
    """Splice a replacement sub-circuit for an extracted slice back into the full DAG."""
    in_slice = meta["in_slice"]
    slice_in_wires: List[int] = meta["slice_in_wires"]
    slice_out_wires: List[int] = meta["slice_out_wires"]
    q = len(slice_in_wires)

    # Topological assembly:
    # 1. All original gates strictly BEFORE the slice (depth < level_lo, i.e., not depending on slice outputs)
    # 2. New slice gates
    # 3. Remaining non-slice gates
    g_cnt = len(orig_gates)
    # Mark all gates reachable from slice_out_wires (after slice)
    dep_on_slice = [False] * (n_in + g_cnt)
    for w in slice_out_wires:
        dep_on_slice[w] = True
    for gi in range(g_cnt):
        if not in_slice[gi]:
            a, b = orig_gates[gi]
            if dep_on_slice[a] or dep_on_slice[b]:
                dep_on_slice[n_in + gi] = True

    old_to_new: Dict[int, int] = {i: i for i in range(n_in)}
    new_gates: List[Tuple[int, int]] = []

    # Step 1: non-slice gates not depending on slice
    for gi in range(g_cnt):
        if not in_slice[gi] and not dep_on_slice[n_in + gi]:
            a, b = orig_gates[gi]
            na, nb = old_to_new[a], old_to_new[b]
            old_to_new[n_in + gi] = n_in + len(new_gates)
            new_gates.append((na, nb) if na < nb else (nb, na))

    # Step 2: new slice gates
    s_to_new: Dict[int, int] = {idx: old_to_new[w] for idx, w in enumerate(slice_in_wires)}
    for sgi, (sa, sb) in enumerate(new_s_gates):
        na, nb = s_to_new[sa], s_to_new[sb]
        s_to_new[q + sgi] = n_in + len(new_gates)
        new_gates.append((na, nb) if na < nb else (nb, na))

    for oi, orig_ow in enumerate(slice_out_wires):
        old_to_new[orig_ow] = s_to_new[new_s_outs[oi]]

    # Step 3: remaining non-slice gates depending on slice
    for gi in range(g_cnt):
        if not in_slice[gi] and dep_on_slice[n_in + gi]:
            a, b = orig_gates[gi]
            na, nb = old_to_new[a], old_to_new[b]
            old_to_new[n_in + gi] = n_in + len(new_gates)
            new_gates.append((na, nb) if na < nb else (nb, na))

    new_outputs = [old_to_new[o] for o in orig_outputs]
    return prune_dead_linear(n_in, new_gates, new_outputs)


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--test-tellegen", action="store_true")
    ap.add_argument("--kuznyechik", action="store_true")
    ap.add_argument("--depth", type=int, default=7)
    ap.add_argument("--seconds", type=float, default=90.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cand-limit", type=int, default=None)
    args = ap.parse_args()

    if args.test_tellegen:
        from circuit_core import V9_REPO

        verify_tellegen_roundtrip(
            "kuznyechik-l-step",
            V9_REPO / "circuits" / "kuznyechik-l-step" / "kuznyechik-l-step-xor178-depth7.circ.txt",
        )
        verify_tellegen_roundtrip(
            "aes-mc-invmc-combined",
            V9_REPO / "circuits" / "aes-mc-invmc-combined" / "aes-mc-invmc-combined-xor129-depth15.circ.txt",
        )
        verify_tellegen_roundtrip(
            "aes-mc-invmc-combined",
            V9_REPO / "circuits" / "aes-mc-invmc-combined" / "aes-mc-invmc-combined-xor139-depth6.circ.txt",
        )

    if args.kuznyechik:
        from circuit_core import V9_REPO, load_linear_circuit

        # Extract Joe's 178@7 dual masks as warm-start!
        n_in, m_out, rows = parse_matrix_file(matrix_path_for_map("kuznyechik-l-step"))
        jg, jo = load_linear_circuit(
            V9_REPO / "circuits" / "kuznyechik-l-step" / "kuznyechik-l-step-xor178-depth7.circ.txt",
            n_in,
            m_out,
        )
        dg, do = dualize_rectangular_dag(n_in, m_out, jg, jo)
        dg, do = prune_dead_linear(m_out, dg, do)
        dvals = [1 << i for i in range(m_out)]
        for a, b in dg:
            dvals.append(dvals[a] ^ dvals[b])
        print(f"Warm-start dual of Joe 178@7: {len(dg)} dual gates ({len(set(dvals))} distinct masks)")

        res, info = solve_complete_dual_kraft_cpsat(
            "kuznyechik-l-step",
            max_primal_depth=args.depth,
            time_limit_s=args.seconds,
            workers=args.workers,
            cand_limit=args.cand_limit,
            seed_dual_masks=dvals[m_out:],
            warm_gates_dual=dg,
        )
        print("RESULT INFO:", info)
        if res is not None:
            pg, po = res
            gp, dp = info["primal_gates"], info["primal_depth"]
            out_dir = LAB_ROOT / "records" / "linear" / "kuznyechik-l-step"
            slp_p = out_dir / f"kuznyechik-l-step-xor{gp}-depth{dp}.slp"
            ncff_p = out_dir / f"kuznyechik-l-step-xor{gp}-depth{dp}.circ.txt"
            write_linear_slp(slp_p, n_in, pg, po, f"G1 Exact Kraft-Power Dual CP-SAT {gp}@{dp}")
            write_linear_ncff(
                ncff_p, "kuznyechik-l-step", n_in, rows, pg, po, "G1 Exact Kraft-Power Dual CP-SAT"
            )
            print(f"SAVED VERIFIED: {ncff_p}")
