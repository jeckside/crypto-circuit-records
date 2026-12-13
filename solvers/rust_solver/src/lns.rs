use crate::circuit::{save_slp, transpose_matrix, Circuit, FastMap, Matrix};
use crate::constructive::Rng;
use std::collections::{BTreeMap, HashSet};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone)]
struct DagInfo {
    vals: Vec<u128>,
    depths: Vec<u16>,
    max_allowed: Vec<u16>,
    consumers: Vec<Vec<u16>>, // for each wire w, list of gate indices g (0..G-1) reading w
    is_target_wire: Vec<bool>,
    val_map: FastMap,
}

fn analyze_dag(c: &Circuit, depth_cap: usize) -> DagInfo {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    let (vals, depths) = c.eval_values_and_depths();
    let mut val_map = FastMap::with_capacity(total + 32);
    for w in 0..total {
        if vals[w] != 0 {
            val_map.insert(vals[w], w as u32);
        }
    }
    let mut consumers: Vec<Vec<u16>> = vec![Vec::new(); total];
    for (g, &(a, b)) in c.gates.iter().enumerate() {
        consumers[a as usize].push(g as u16);
        consumers[b as usize].push(g as u16);
    }
    let mut is_target_wire = vec![false; total];
    let mut max_allowed = vec![depth_cap.min(60000) as u16; total];
    for &ow in &c.outputs {
        is_target_wire[ow as usize] = true;
        max_allowed[ow as usize] = depth_cap.min(60000) as u16;
    }
    // Backward propagate exact max allowed depth for every wire
    let mut used_max = vec![u16::MAX; total];
    for &ow in &c.outputs {
        used_max[ow as usize] = used_max[ow as usize].min(depth_cap.min(60000) as u16);
    }
    for g in (0..g_cnt).rev() {
        let wi = n + g;
        let lim = used_max[wi];
        if lim < u16::MAX {
            max_allowed[wi] = lim;
            let parent_lim = lim.saturating_sub(1);
            let (a, b) = c.gates[g];
            used_max[a as usize] = used_max[a as usize].min(parent_lim);
            used_max[b as usize] = used_max[b as usize].min(parent_lim);
        }
    }
    for i in 0..n {
        if used_max[i] < u16::MAX {
            max_allowed[i] = used_max[i];
        }
    }
    DagInfo {
        vals,
        depths,
        max_allowed,
        consumers,
        is_target_wire,
        val_map,
    }
}

/// Exhaustively try dropping any single non-target gate w by re-parenting all its consumers
/// using already-existing non-descendant wires within `depth_cap`.
/// Runs to fixed point; guaranteed exact gate reduction!
pub fn polish_single_drop(mut c: Circuit, mat: &Matrix, depth_cap: usize) -> Circuit {
    loop {
        let info = analyze_dag(&c, depth_cap);
        let n = c.n_in;
        let g_cnt = c.gates.len();
        let total = n + g_cnt;
        let mut dropped = false;

        for g_rem in 0..g_cnt {
            let w_rem = n + g_rem;
            if info.is_target_wire[w_rem] {
                continue;
            }
            let cons = &info.consumers[w_rem];
            if cons.is_empty() {
                continue;
            }

            // Compute transitive descendants of w_rem (forbidden as replacement parents)
            let mut forb = vec![false; total];
            forb[w_rem] = true;
            for g in (g_rem + 1)..g_cnt {
                let (a, b) = c.gates[g];
                if forb[a as usize] || forb[b as usize] {
                    forb[n + g] = true;
                }
            }

            // Try to re-parent EVERY direct consumer of w_rem using non-forbidden wires!
            // Note: we check consumers in topological order; once consumer c1 is re-parented from non-forb,
            // it's safe (even simpler: require all direct consumers to re-parent strictly from !forb wires).
            let mut replacements: Vec<(usize, (u16, u16))> = Vec::with_capacity(cons.len());
            let mut all_ok = true;
            for &cg_u16 in cons {
                let cg = cg_u16 as usize;
                let cw = n + cg;
                let target_val = info.vals[cw];
                let dlim = info.max_allowed[cw];
                let mut best_pair: Option<(u16, u16, u16)> = None;

                // Scan valid earlier wires a < cw with !forb[a] and depth[a] < dlim
                for a in 0..cw {
                    if forb[a] || info.depths[a] >= dlim {
                        continue;
                    }
                    let need = target_val ^ info.vals[a];
                    if let Some(b_u32) = info.val_map.get(need) {
                        let b = b_u32 as usize;
                        if b < cw && b != a && !forb[b] {
                            let nd = info.depths[a].max(info.depths[b]) + 1;
                            if nd <= dlim {
                                if best_pair.map_or(true, |bp| nd < bp.2) {
                                    best_pair = Some((a.min(b) as u16, a.max(b) as u16, nd));
                                    if nd <= info.depths[cw] {
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
                if let Some((u, v, _)) = best_pair {
                    replacements.push((cg, (u, v)));
                } else {
                    all_ok = false;
                    break;
                }
            }

            if all_ok {
                for (cg, (u, v)) in replacements {
                    c.gates[cg] = (u, v);
                }
                c = c.compact(mat);
                if c.max_output_depth() <= depth_cap {
                    dropped = true;
                    break;
                } else {
                    // Try reparenting min depth
                    let cr = c.reparent_min_depth(mat);
                    if cr.max_output_depth() <= depth_cap {
                        c = cr;
                        dropped = true;
                        break;
                    }
                }
            }
        }
        if !dropped {
            break;
        }
    }
    c
}

/// Depth-excess penalty relative to target depth `target_d` (for Depth-Pull mode).
fn depth_excess(c: &Circuit, target_d: usize) -> u64 {
    let (_, depths) = c.eval_values_and_depths();
    let mut out_exc = 0u64;
    let mut max_d = 0usize;
    for &ow in &c.outputs {
        let d = depths[ow as usize] as usize;
        max_d = max_d.max(d);
        if d > target_d {
            let e = (d - target_d) as u64;
            out_exc += e * e * 1000;
        }
    }
    let mut gate_exc = 0u64;
    for &d in &depths {
        let du = d as usize;
        if du > target_d {
            gate_exc += (du - target_d) as u64;
        }
    }
    ((max_d.saturating_sub(target_d)) as u64) * 100_000 + out_exc + gate_exc
}

/// Core Large-Neighborhood Destroy-and-Repair (LNS) step!
///
/// Excises a selected subset `rem_gates` (plus any transitively dependent gates up to `cut_gates` boundary,
/// OR a clean self-contained connected cluster + its direct consumers) leaving `Base` = all non-removed
/// non-descendant wires and `Req` = list of `(val, req_max_depth)` values needed to reconnect the DAG cleanly!
///
/// Solves `(Base, Req)` using:
///   1. Exact 0-gate & 1-gate hits (O(|Base|))
///   2. Exact O(|Base|) Common-Pivot MITM Finder (finds a single new wire `h` unlocking >=2 targets!)
///   3. Exact 2-gate single-target completion (r = a ^ b ^ c)
///   4. Randomized depth-aware Boyar-Peralta / cancellation repair up to `gate_budget`
///
/// Returns `Some(new_circuit)` if a valid replacement within `gate_budget` gates and `hard_depth_cap` is found!
fn lns_destroy_and_repair(
    c: &Circuit,
    mat: &Matrix,
    info: &DagInfo,
    rng: &mut Rng,
    kmax: usize,
    hard_depth_cap: usize,
    allow_equal: bool,
    allow_upshift: usize,
    pull_target_depth: Option<usize>,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    if g_cnt < 4 {
        return None;
    }

    // Choose excision strategy randomly:
    //  0: Single internal hub wire + its direct consumers (exact k -> <=k replacement / hub swap!)
    //  1: Two nearby / shared-parent internal wires + their direct consumers (exact pair collapse!)
    //  2: Backward cone from 1..4 outputs or critical-path gates (depth pull & global reshape!)
    //  3: Random connected sub-DAG of 2..kmax gates
    let strat = if pull_target_depth.is_some() && rng.usize(10) < 6 {
        2
    } else {
        rng.usize(4)
    };

    let mut removed = vec![false; g_cnt];
    let mut rem_count = 0usize;

    match strat {
        0 => {
            // Pick a non-target internal gate w with fanout <= kmax - 1, remove w and its direct consumers
            let start_g = rng.usize(g_cnt);
            let mut chosen = None;
            for off in 0..g_cnt {
                let g = (start_g + off) % g_cnt;
                let w = n + g;
                let f = info.consumers[w].len();
                if f >= 1 && f + 1 <= kmax {
                    chosen = Some(g);
                    break;
                }
            }
            let g0 = chosen?;
            removed[g0] = true;
            rem_count += 1;
            for &cg in &info.consumers[n + g0] {
                if !removed[cg as usize] {
                    removed[cg as usize] = true;
                    rem_count += 1;
                }
            }
        }
        1 => {
            // Pick 2 gates (either sharing a parent, or parent->child, or random) + their direct consumers
            let g0 = rng.usize(g_cnt);
            let mut g1 = rng.usize(g_cnt);
            if rng.usize(2) == 0 {
                let (pa, pb) = c.gates[g0];
                let p = if rng.usize(2) == 0 { pa } else { pb };
                let sibs = &info.consumers[p as usize];
                if sibs.len() >= 2 {
                    g1 = sibs[rng.usize(sibs.len())] as usize;
                }
            }
            removed[g0] = true;
            removed[g1] = true;
            // Include direct consumers up to kmax
            let mut frontier = vec![g0, g1];
            for g in frontier.drain(..) {
                for &cg in &info.consumers[n + g] {
                    if !removed[cg as usize] && rem_count < kmax {
                        removed[cg as usize] = true;
                    }
                }
            }
            rem_count = removed.iter().filter(|&&b| b).count();
            if rem_count > kmax + 4 {
                return None;
            }
        }
        2 => {
            // Backward cone from 1..3 outputs (prefer critical-path outputs when pulling depth!)
            let mut seeds: Vec<usize> = Vec::new();
            if let Some(td) = pull_target_depth {
                let deep_outs: Vec<usize> = c
                    .outputs
                    .iter()
                    .filter(|&&ow| (ow as usize) >= n && (info.depths[ow as usize] as usize) > td)
                    .map(|&ow| (ow as usize) - n)
                    .collect();
                if !deep_outs.is_empty() {
                    let cnt = 1 + rng.usize(3.min(deep_outs.len()));
                    for _ in 0..cnt {
                        seeds.push(deep_outs[rng.usize(deep_outs.len())]);
                    }
                }
            }
            if seeds.is_empty() {
                let cnt = 1 + rng.usize(3.min(c.outputs.len()));
                for _ in 0..cnt {
                    let ow = c.outputs[rng.usize(c.outputs.len())] as usize;
                    if ow >= n {
                        seeds.push(ow - n);
                    }
                }
            }
            let target_k = 2 + rng.usize(kmax.saturating_sub(1).max(1));
            let mut queue = seeds;
            while let Some(g) = queue.pop() {
                if removed[g] || rem_count >= target_k {
                    continue;
                }
                removed[g] = true;
                rem_count += 1;
                let (pa, pb) = c.gates[g];
                // Expand backward preferentially along low-fanout or deep parents
                for &p in &[pa, pb] {
                    if (p as usize) >= n {
                        let pg = (p as usize) - n;
                        if !removed[pg] {
                            let fanout = info.consumers[p as usize].len();
                            if fanout <= 2 || rng.usize(fanout + 1) == 0 {
                                queue.push(pg);
                            }
                        }
                    }
                }
            }
        }
        _ => {
            // Random connected cluster of size 2..kmax
            let target_k = 2 + rng.usize(kmax.saturating_sub(1).max(1));
            let g0 = rng.usize(g_cnt);
            removed[g0] = true;
            rem_count = 1;
            let mut active = vec![g0];
            let mut tries = 0;
            while rem_count < target_k && !active.is_empty() && tries < 32 {
                tries += 1;
                let cur = active[rng.usize(active.len())];
                let mut neigh: Vec<usize> = Vec::new();
                let (pa, pb) = c.gates[cur];
                if (pa as usize) >= n && !removed[(pa as usize) - n] {
                    neigh.push((pa as usize) - n);
                }
                if (pb as usize) >= n && !removed[(pb as usize) - n] {
                    neigh.push((pb as usize) - n);
                }
                for &cg in &info.consumers[n + cur] {
                    if !removed[cg as usize] {
                        neigh.push(cg as usize);
                    }
                }
                if neigh.is_empty() {
                    continue;
                }
                let nxt = neigh[rng.usize(neigh.len())];
                removed[nxt] = true;
                rem_count += 1;
                active.push(nxt);
            }
        }
    }

    if rem_count == 0 {
        return None;
    }

    // Now compute exact clean topological boundary!
    // Mark `down[w]` = true if wire w is removed OR transitively depends on a removed gate.
    // Wait: we want the suffix (gates with `down[w] && !removed[g]`) to remain intact!
    // That is valid iff every gate `g` in `removed` whose wire `n+g` is read by ANY non-removed gate
    // (OR is a circuit output) is included in `req` with `req_depth = max_allowed[n+g]`!
    // AND which wires are allowed in `Base`?
    // Every wire `w` that does NOT transitively depend on ANY removed gate (`!down[w]`)!
    // Because none of those wires depend on `removed`, re-synthesizing `Req` purely from `Base`
    // guarantees ZERO cycles when reattaching the downstream suffix!
    let mut down = vec![false; total];
    for g in 0..g_cnt {
        let wi = n + g;
        let (a, b) = c.gates[g];
        if removed[g] || down[a as usize] || down[b as usize] {
            down[wi] = true;
        }
    }

    // Identify required boundary values `Req`:
    // Any removed gate g where (is_target_wire[n+g] OR has a consumer cg with !removed[cg]).
    let mut req_vals: Vec<u128> = Vec::new();
    let mut req_depths: Vec<u16> = Vec::new();
    let mut req_wires: Vec<u16> = Vec::new(); // old wire indices that must be re-synthesized
    for g in 0..g_cnt {
        if !removed[g] {
            continue;
        }
        let wi = n + g;
        let needed_by_suffix = info.consumers[wi].iter().any(|&cg| !removed[cg as usize]);
        if info.is_target_wire[wi] || needed_by_suffix {
            req_vals.push(info.vals[wi]);
            let mut rd = info.max_allowed[wi];
            if let Some(td) = pull_target_depth {
                if (info.depths[wi] as usize) > td {
                    // Gently tighten required depth by 1 on deep nodes
                    let tight = (info.depths[wi] as usize).saturating_sub(1).max(1) as u16;
                    rd = rd.min(tight);
                }
            }
            req_depths.push(rd);
            req_wires.push(wi as u16);
        }
    }

    if req_vals.is_empty() || req_vals.len() > 24 {
        return None;
    }

    // Build `Base`: all surviving wires w with !down[w]
    let mut base_old_idx: Vec<u16> = Vec::with_capacity(total);
    let mut base_vals: Vec<u128> = Vec::with_capacity(total + 32);
    let mut base_depths: Vec<u16> = Vec::with_capacity(total + 32);
    let mut base_map = FastMap::with_capacity(total + 64);

    for w in 0..total {
        if !down[w] && info.vals[w] != 0 {
            let bidx = base_vals.len() as u32;
            base_old_idx.push(w as u16);
            base_vals.push(info.vals[w]);
            base_depths.push(info.depths[w]);
            base_map.insert(info.vals[w], bidx);
        }
    }
    let init_base_len = base_vals.len();

    // Gate budget for synthesizing `req_vals` from `Base`:
    let max_new_gates = if allow_upshift > 0 {
        rem_count + allow_upshift
    } else if allow_equal {
        rem_count
    } else {
        rem_count.saturating_sub(1)
    };

    // Solve residual synthesis of `req_vals` within `max_new_gates` gates and `req_depths`!
    let mut new_gates_local: Vec<(u16, u16)> = Vec::with_capacity(max_new_gates + 2);
    let mut req_solved: Vec<Option<u16>> = vec![None; req_vals.len()];
    let mut rem_req: Vec<usize> = Vec::with_capacity(req_vals.len());

    // Stage 0: Already in Base?
    for i in 0..req_vals.len() {
        if let Some(bidx) = base_map.get(req_vals[i]) {
            if base_depths[bidx as usize] <= req_depths[i] {
                req_solved[i] = Some(bidx as u16);
                continue;
            }
        }
        rem_req.push(i);
    }

    // Check if we want to avoid trivial identical re-synthesis during plateau walk
    let avoid_old_values = allow_equal && allow_upshift == 0 && pull_target_depth.is_none() && rng.usize(3) != 0;
    let mut old_removed_set: Vec<u128> = Vec::new();
    if avoid_old_values {
        for g in 0..g_cnt {
            if removed[g] && !req_wires.contains(&((n + g) as u16)) {
                old_removed_set.push(info.vals[n + g]);
            }
        }
    }

    // Iterative exact + pivot + heuristic synthesis loop
    while !rem_req.is_empty() {
        if new_gates_local.len() >= max_new_gates {
            return None;
        }
        let budget_left = max_new_gates - new_gates_local.len();
        if rem_req.len() > budget_left {
            // Note: each distinct unsolved target NOT yet in base needs at least 1 gate!
            return None;
        }

        // 1) Check ALL 1-gate exact matches!
        //    Wait: if a target r_i is 1-gate reachable AND (we only have 1 target left, OR we just greedily take it),
        //    taking a 1-gate target is ALWAYS optimal (costs 1 gate, which is the information-theoretic minimum for an unseen target!),
        //    AND immediately adds r_i to Base so other targets can reuse it!!
        let mut solved_any_1gate = false;
        // Shuffle scan order slightly for diversity
        let start_scan = rng.usize(rem_req.len());
        for off in 0..rem_req.len() {
            let pos = (start_scan + off) % rem_req.len();
            let ri = rem_req[pos];
            let target = req_vals[ri];
            let dlim = req_depths[ri];

            let mut best_p: Option<(u16, u16, u16)> = None;
            let blen = base_vals.len();
            for a in 0..blen {
                let da = base_depths[a];
                if da >= dlim {
                    continue;
                }
                let need = target ^ base_vals[a];
                if let Some(b_u32) = base_map.get(need) {
                    let b = b_u32 as usize;
                    if a != b {
                        let nd = da.max(base_depths[b]) + 1;
                        if nd <= dlim {
                            if best_p.map_or(true, |bp| nd < bp.2) {
                                best_p = Some((a.min(b) as u16, a.max(b) as u16, nd));
                                if nd <= 2 {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            if let Some((u, v, nd)) = best_p {
                let bidx = base_vals.len() as u16;
                new_gates_local.push((u, v));
                base_vals.push(target);
                base_depths.push(nd);
                base_map.insert(target, bidx as u32);
                req_solved[ri] = Some(bidx);
                rem_req.swap_remove(pos);
                solved_any_1gate = true;
                break;
            }
        }
        if solved_any_1gate {
            continue;
        }

        // Now NO remaining target is 1-gate reachable from Base!
        // Therefore, we need at least `rem_req.len() + 1` gates total!
        if rem_req.len() + 1 > budget_left {
            return None;
        }

        // 2) EXACT O(|Base|) COMMON-PIVOT MITM FINDER!
        //    Find a single new wire `h = a ^ b` (1 gate from Base) that simultaneously makes >= 2 targets 1-gate reachable!
        //    How: for every pair (ri, rj) in rem_req, delta = req[ri] ^ req[rj].
        //    For every u in Base: if (u ^ delta) in Base, then h = req[ri] ^ u unlocks BOTH ri and rj!
        let blen = base_vals.len();
        let mut best_pivot: Option<(u16, u16, u16, i32)> = None; // (a, b, depth_h, score)
        let mut pivot_cands: Vec<(u16, u16, u16, i32)> = Vec::new();
        let mut tried_h: HashSet<u128> = HashSet::new();

        if rem_req.len() >= 2 {
            let max_pairs = 28usize;
            let mut p_cnt = 0;
            'pair_loop: for ii in 0..rem_req.len() {
                let ri = rem_req[ii];
                let vi = req_vals[ri];
                let di = req_depths[ri];
                for jj in (ii + 1)..rem_req.len() {
                    p_cnt += 1;
                    if p_cnt > max_pairs {
                        break 'pair_loop;
                    }
                    let rj = rem_req[jj];
                    let vj = req_vals[rj];
                    let dj = req_depths[rj];
                    let delta = vi ^ vj;
                    let d_h_lim = di.min(dj).saturating_sub(1);
                    if d_h_lim == 0 {
                        continue;
                    }

                    for u in 0..blen {
                        if base_depths[u] >= di {
                            continue;
                        }
                        let v_need = base_vals[u] ^ delta;
                        if let Some(v_u32) = base_map.get(v_need) {
                            let v = v_u32 as usize;
                            if base_depths[v] >= dj {
                                continue;
                            }
                            let h = vi ^ base_vals[u];
                            if h == 0 || base_map.get(h).is_some() || !tried_h.insert(h) {
                                continue;
                            }
                            // Check if h is 1-gate reachable from Base at depth <= d_h_lim!
                            let mut h_pair: Option<(u16, u16, u16)> = None;
                            for a in 0..blen {
                                let da = base_depths[a];
                                if da >= d_h_lim {
                                    continue;
                                }
                                let need_b = h ^ base_vals[a];
                                if let Some(b_u32) = base_map.get(need_b) {
                                    let b = b_u32 as usize;
                                    if a != b {
                                        let dh = da.max(base_depths[b]) + 1;
                                        if dh <= d_h_lim {
                                            if h_pair.map_or(true, |hp| dh < hp.2) {
                                                h_pair = Some((a.min(b) as u16, a.max(b) as u16, dh));
                                            }
                                        }
                                    }
                                }
                            }
                            if let Some((a, b, dh)) = h_pair {
                                // Count total targets in rem_req unlocked by h!
                                let mut hits = 0i32;
                                for &rk in &rem_req {
                                    let dk = req_depths[rk];
                                    if dh < dk {
                                        if let Some(w_u32) = base_map.get(req_vals[rk] ^ h) {
                                            if base_depths[w_u32 as usize] < dk {
                                                hits += 1;
                                            }
                                        }
                                    }
                                }
                                if hits >= 2 {
                                    let mut sc = hits * 1000 - (dh as i32) * 15;
                                    if avoid_old_values && old_removed_set.contains(&h) {
                                        sc -= 250;
                                    }
                                    pivot_cands.push((a, b, dh, sc));
                                    if best_pivot.map_or(true, |bp| sc > bp.3) {
                                        best_pivot = Some((a, b, dh, sc));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        if let Some((_, _, _, top_sc)) = best_pivot {
            let near: Vec<(u16, u16, u16)> = pivot_cands
                .into_iter()
                .filter(|x| x.3 >= top_sc - 50)
                .map(|x| (x.0, x.1, x.2))
                .collect();
            let (a, b, dh) = near[rng.usize(near.len())];
            let h = base_vals[a as usize] ^ base_vals[b as usize];
            let bidx = base_vals.len() as u32;
            new_gates_local.push((a, b));
            base_vals.push(h);
            base_depths.push(dh);
            base_map.insert(h, bidx);
            continue;
        }

        // 3) Exact 2-gate single-target completion: pick a target ri and check if ri = a ^ b ^ c
        //    (meaning h = a ^ b makes ri 1-gate reachable via h ^ c).
        //    Score candidates (a, b) by minimum depth + popcount reduction on OTHER remaining targets!
        let mut two_gate_cands: Vec<(u16, u16, u16, i32)> = Vec::new();
        let mut best_2g = i32::MIN;
        let ri0 = rem_req[rng.usize(rem_req.len())];
        // Try up to 4 remaining targets
        let check_cnt = rem_req.len().min(4);
        for off in 0..check_cnt {
            let ri = rem_req[(off + ri0) % rem_req.len()];
            let vi = req_vals[ri];
            let di = req_depths[ri];
            if di < 2 {
                continue;
            }
            let d_h_lim = di - 1;
            // Scan c in Base (at depth < di): need h = vi ^ base[c] to be 1-gate reachable in Base at depth <= d_h_lim
            // Limit scan slightly for huge 128x128 bases to stay blazingly fast
            let step = if blen > 250 { 2 } else { 1 };
            let mut c_idx = rng.usize(step);
            while c_idx < blen {
                if base_depths[c_idx] < di {
                    let h = vi ^ base_vals[c_idx];
                    if h != 0 && base_map.get(h).is_none() {
                        // Is h = a ^ b?
                        for a in 0..blen {
                            let da = base_depths[a];
                            if da >= d_h_lim {
                                continue;
                            }
                            let need_b = h ^ base_vals[a];
                            if let Some(b_u32) = base_map.get(need_b) {
                                let b = b_u32 as usize;
                                if a != b && a < b {
                                    let dh = da.max(base_depths[b]) + 1;
                                    if dh <= d_h_lim {
                                        let mut sc = 500 - (dh as i32) * 20;
                                        // Bonus if h also reduces Hamming distance to another remaining target
                                        for &rk in &rem_req {
                                            if rk != ri {
                                                let w_old = req_vals[rk].count_ones() as i32;
                                                let w_new = (req_vals[rk] ^ h).count_ones() as i32;
                                                if w_new < w_old {
                                                    sc += (w_old - w_new) * 15;
                                                }
                                            }
                                        }
                                        if avoid_old_values && old_removed_set.contains(&h) {
                                            sc -= 200;
                                        }
                                        if sc > best_2g {
                                            best_2g = sc;
                                        }
                                        two_gate_cands.push((a as u16, b as u16, dh, sc));
                                        break; // one realization of h is enough
                                    }
                                }
                            }
                        }
                    }
                }
                c_idx += step;
            }
        }

        if !two_gate_cands.is_empty() {
            let near: Vec<(u16, u16, u16)> = two_gate_cands
                .into_iter()
                .filter(|x| x.3 >= best_2g - 60)
                .map(|x| (x.0, x.1, x.2))
                .collect();
            let (a, b, dh) = near[rng.usize(near.len())];
            let h = base_vals[a as usize] ^ base_vals[b as usize];
            let bidx = base_vals.len() as u32;
            new_gates_local.push((a, b));
            base_vals.push(h);
            base_depths.push(dh);
            base_map.insert(h, bidx);
            continue;
        }

        // 4) Distance-3+ fallback: pick a pair (a, b) from Base that maximizes Hamming-weight reduction
        //    against remaining targets (or random XOR of two wires in minimal representation of a target).
        if rem_req.len() + 2 > budget_left {
            return None;
        }
        let ri = rem_req[rng.usize(rem_req.len())];
        let vi = req_vals[ri];
        let di = req_depths[ri];
        if di < 2 {
            return None;
        }
        let d_h_lim = di - 1;
        // Pick best pair among a sample of base wires that have high bit overlap with vi
        let mut best_a = 0u16;
        let mut best_b = 0u16;
        let mut best_dh = 0u16;
        let mut best_drop = i32::MIN;
        let base_wt = vi.count_ones() as i32;

        // Collect wires in Base with depth < d_h_lim that reduce weight of vi (or overlap >=1 bit)
        let mut good_w: Vec<usize> = Vec::new();
        for w in 0..blen {
            if base_depths[w] < d_h_lim && (base_vals[w] & vi) != 0 {
                good_w.push(w);
            }
        }
        if good_w.len() < 2 {
            return None;
        }
        let sample_lim = good_w.len().min(48);
        for ii in 0..sample_lim {
            let a = good_w[rng.usize(good_w.len())];
            for jj in 0..sample_lim.min(24) {
                let b = good_w[(ii + jj + 1) % good_w.len()];
                if a == b {
                    continue;
                }
                let h = base_vals[a] ^ base_vals[b];
                if h == 0 || base_map.get(h).is_some() {
                    continue;
                }
                let dh = base_depths[a].max(base_depths[b]) + 1;
                if dh > d_h_lim {
                    continue;
                }
                let drop = base_wt - (vi ^ h).count_ones() as i32;
                let mut sc = drop * 100 - (dh as i32) * 15;
                for &rk in &rem_req {
                    if rk != ri {
                        let d2 = req_vals[rk].count_ones() as i32 - (req_vals[rk] ^ h).count_ones() as i32;
                        if d2 > 0 {
                            sc += d2 * 30;
                        }
                    }
                }
                if sc > best_drop {
                    best_drop = sc;
                    best_a = a.min(b) as u16;
                    best_b = a.max(b) as u16;
                    best_dh = dh;
                }
            }
        }
        if best_drop == i32::MIN {
            return None;
        }
        let h = base_vals[best_a as usize] ^ base_vals[best_b as usize];
        let bidx = base_vals.len() as u32;
        new_gates_local.push((best_a, best_b));
        base_vals.push(h);
        base_depths.push(best_dh);
        base_map.insert(h, bidx);
    }

    // Reconstruct the full Circuit cleanly!
    // Order:
    //   1. All surviving non-down gates (in original topological order)
    //   2. All `new_gates_local` (synthesizing `req_wires` from `Base`)
    //   3. All surviving downstream suffix gates (`down[wi] && !removed[g]`)
    let mut old_to_new = vec![u16::MAX; total];
    for i in 0..n {
        old_to_new[i] = i as u16;
    }
    let mut out_gates: Vec<(u16, u16)> = Vec::with_capacity(g_cnt + new_gates_local.len());

    // 1. Surviving pre-cut gates
    for g in 0..g_cnt {
        let wi = n + g;
        if !down[wi] {
            let (a, b) = c.gates[g];
            let na = old_to_new[a as usize];
            let nb = old_to_new[b as usize];
            let nw = (n + out_gates.len()) as u16;
            out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
            old_to_new[wi] = nw;
        }
    }

    // Map base indices (0..base_vals.len()) -> new wire IDs
    let mut base_to_new = vec![u16::MAX; base_vals.len()];
    for bi in 0..init_base_len {
        base_to_new[bi] = old_to_new[base_old_idx[bi] as usize];
    }

    // 2. Newly synthesized gates
    for (idx_loc, &(la, lb)) in new_gates_local.iter().enumerate() {
        let na = base_to_new[la as usize];
        let nb = base_to_new[lb as usize];
        let nw = (n + out_gates.len()) as u16;
        out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
        base_to_new[init_base_len + idx_loc] = nw;
    }

    // Bind every required boundary old wire to its newly synthesized wire!
    for (i, &old_w) in req_wires.iter().enumerate() {
        let bidx = req_solved[i].unwrap() as usize;
        old_to_new[old_w as usize] = base_to_new[bidx];
    }

    // 3. Surviving downstream suffix gates
    for g in 0..g_cnt {
        let wi = n + g;
        if down[wi] && !removed[g] {
            let (a, b) = c.gates[g];
            let na = old_to_new[a as usize];
            let nb = old_to_new[b as usize];
            if na == u16::MAX || nb == u16::MAX || na == nb {
                return None;
            }
            let nw = (n + out_gates.len()) as u16;
            out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
            old_to_new[wi] = nw;
        }
    }

    let mut new_outputs = Vec::with_capacity(mat.rows);
    for &ow in &c.outputs {
        let nw = old_to_new[ow as usize];
        if nw == u16::MAX {
            return None;
        }
        new_outputs.push(nw);
    }

    let cand = Circuit {
        n_in: n,
        gates: out_gates,
        outputs: new_outputs,
    }
    .compact(mat);

    let (_cg, cd) = cand.verify(mat).ok()?;
    if cd <= hard_depth_cap {
        Some(cand)
    } else {
        // Try exact min-depth reparenting on the same value set!
        let cr = cand.reparent_min_depth(mat);
        let (_, cd2) = cr.verify(mat).ok()?;
        if cd2 <= hard_depth_cap {
            Some(cr)
        } else {
            None
        }
    }
}

struct SharedState {
    // Best circuit per depth D -> (gates, circuit)
    pareto: BTreeMap<usize, Circuit>,
    best_overall: (usize, usize, Circuit), // (gates, depth, circuit)
    best_under_cap: Option<(usize, usize, Circuit)>,
    // Diverse recent archive of elite circuits for worker adoption
    elite_pool: Vec<Circuit>,
}

impl SharedState {
    fn register(&mut self, c: Circuit, mat: &Matrix, depth_cap: usize, out_path: &Path, t0: Instant, moves: u64) -> bool {
        let (g, d) = match c.verify(mat) {
            Ok(v) => v,
            Err(_) => return false,
        };
        let mut improved = false;

        // Check Pareto frontier: is (g, d) strictly better than every existing circuit at depth <= d?
        let dominated = self
            .pareto
            .iter()
            .any(|(&pd, pc)| pd <= d && pc.gates.len() <= g);
        if !dominated {
            // Remove any circuits at depth >= d with gates >= g
            let to_rm: Vec<usize> = self
                .pareto
                .iter()
                .filter(|(&pd, pc)| pd >= d && pc.gates.len() >= g)
                .map(|(&pd, _)| pd)
                .collect();
            for pd in to_rm {
                self.pareto.remove(&pd);
            }
            self.pareto.insert(d, c.clone());
            improved = true;
            println!(
                "[PARETO t={:.2}s moves={}] NEW {}@{} (cap={})",
                t0.elapsed().as_secs_f64(),
                moves,
                g,
                d,
                depth_cap
            );
            // Save Pareto snapshot right next to out_path!
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("best");
            let pareto_file = out_path.with_file_name(format!("{}_xor{}_d{}.slp", stem, g, d));
            let _ = save_slp(&c, &pareto_file, &format!("Pareto {}@{}", g, d));
        }

        if (g, d) < (self.best_overall.0, self.best_overall.1) {
            self.best_overall = (g, d, c.clone());
        }

        if d <= depth_cap {
            let better_cap = match &self.best_under_cap {
                None => true,
                Some((bg, bd, _)) => (g, d) < (*bg, *bd),
            };
            if better_cap {
                self.best_under_cap = Some((g, d, c.clone()));
                let _ = save_slp(&c, out_path, &format!("Best under cap={} -> {}@{}", depth_cap, g, d));
                improved = true;
            }
        }

        // Maintain small diverse elite pool
        if improved || self.elite_pool.len() < 16 {
            self.elite_pool.push(c);
            if self.elite_pool.len() > 24 {
                self.elite_pool.remove(0);
            }
        }
        improved
    }
}

pub fn run_parallel_optimize(
    mat: Arc<Matrix>,
    initial_pool: Vec<Circuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    max_depth: usize,
    mode: &str,
    kmax: usize,
    allow_dual: bool,
    target_gates: usize,
) {
    let t0 = Instant::now();
    let total_moves = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let mat_t = if allow_dual && mat.rows == mat.cols {
        Some(Arc::new(transpose_matrix(&mat)))
    } else {
        None
    };

    let first = initial_pool[0].clone();
    let (fg, fd) = first.verify(&mat).expect("first seed valid");
    let shared = Arc::new(Mutex::new(SharedState {
        pareto: BTreeMap::new(),
        best_overall: (fg, fd, first.clone()),
        best_under_cap: None,
        elite_pool: Vec::new(),
    }));

    {
        let mut s = shared.lock().unwrap();
        for c in &initial_pool {
            let cp = polish_single_drop(c.clone(), &mat, max_depth);
            s.register(cp, &mat, max_depth, out_path, t0, 0);
            // Also register min-depth reparented version
            let cr = c.reparent_min_depth(&mat);
            s.register(cr, &mat, max_depth, out_path, t0, 0);
            // Also try immediate dualize-and-back!
            if let Some(mt) = &mat_t {
                let cd1 = c.dualize_square(&mat).compact(mt).reparent_min_depth(mt);
                if cd1.verify(mt).is_ok() {
                    let cd2 = cd1.dualize_square(mt).compact(&mat).reparent_min_depth(&mat);
                    if cd2.verify(&mat).is_ok() {
                        s.register(cd2, &mat, max_depth, out_path, t0, 0);
                    }
                }
            }
        }
    }

    let out_path_arc = Arc::new(out_path.to_path_buf());
    let mode_arc = Arc::new(mode.to_string());

    let mut handles = Vec::new();
    for tid in 0..threads {
        let mat_c = Arc::clone(&mat);
        let mat_tc = mat_t.clone();
        let shared_c = Arc::clone(&shared);
        let stop_c = Arc::clone(&stop);
        let moves_c = Arc::clone(&total_moves);
        let out_c = Arc::clone(&out_path_arc);
        let mode_c = Arc::clone(&mode_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0x1337_C0DE_CAFE_BABEu64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            // Dual-space workers: ~25% of threads work directly in M^T space if square & allow_dual!
            let is_dual_worker = mat_tc.is_some() && (tid % 4 == 3);
            let work_mat: &Matrix = if is_dual_worker {
                mat_tc.as_ref().unwrap()
            } else {
                &mat_c
            };

            // Worker starts from shared best
            let mut cur = {
                let s = shared_c.lock().unwrap();
                let base_c = s
                    .best_under_cap
                    .as_ref()
                    .map(|x| x.2.clone())
                    .unwrap_or_else(|| s.best_overall.2.clone());
                if is_dual_worker {
                    base_c.dualize_square(&mat_c).compact(work_mat).reparent_min_depth(work_mat)
                } else {
                    base_c
                }
            };

            let mut cur_best_g = cur.gates.len();
            let mut cur_best_d = cur.max_output_depth();
            let mut stale_iters = 0usize;
            let mut local_moves = 0u64;

            // Worker depth cap policy:
            // In "squeeze": strictly enforce max_depth (with occasional +1 cap-oscillation for 1/4 workers).
            // In "pull": try lowering depth from cur_d to cur_d - 1 while keeping gates <= best_g (or best_g+1 then squeeze!).
            // In "pareto": different threads specialize on different depth caps!
            let worker_cap = if mode_c.as_str() == "pareto" {
                // Spread workers across depths around max_depth
                let min_d = cur_best_d.min(max_depth).saturating_sub(4).max(3);
                let span = (max_depth.min(cur_best_d + 2)).saturating_sub(min_d) + 1;
                min_d + (tid % span.max(1))
            } else {
                max_depth
            };

            while !stop_c.load(Ordering::Relaxed) {
                local_moves += 1;
                if local_moves % 256 == 0 {
                    let tot = moves_c.fetch_add(256, Ordering::Relaxed) + 256;
                    if target_gates > 0 {
                        let s = shared_c.lock().unwrap();
                        if let Some((bg, bd, _)) = &s.best_under_cap {
                            if *bg <= target_gates && *bd <= max_depth {
                                stop_c.store(true, Ordering::Relaxed);
                                break;
                            }
                        }
                    }
                    let _ = tot;
                }

                // Cap-oscillation & upshift schedule when stuck on plateau:
                let in_kick = stale_iters > 180 && (stale_iters % 240) < 35;
                let hard_cap = if mode_c.as_str() == "pull" {
                    cur.max_output_depth().max(worker_cap)
                } else if in_kick && tid % 3 == 0 {
                    worker_cap + 1
                } else {
                    worker_cap
                };
                let allow_upshift = if in_kick && cur.gates.len() <= cur_best_g + 1 {
                    1
                } else {
                    0
                };
                let pull_td = if mode_c.as_str() == "pull" {
                    Some(worker_cap.min(cur_best_d.saturating_sub(1).max(3)))
                } else {
                    None
                };

                let info = analyze_dag(&cur, hard_cap);
                let k_dyn = if stale_iters > 100 { kmax } else { (kmax / 2).max(5) };

                if let Some(mut next_c) = lns_destroy_and_repair(
                    &cur,
                    work_mat,
                    &info,
                    &mut rng,
                    k_dyn,
                    hard_cap,
                    true,
                    allow_upshift,
                    pull_td,
                ) {
                    let ng = next_c.gates.len();
                    let _nd = next_c.max_output_depth();

                    // Always try cheap single-drop polish & min-depth reparent when we drop or tie!
                    if ng <= cur.gates.len() {
                        let p1 = polish_single_drop(next_c.clone(), work_mat, hard_cap);
                        if p1.gates.len() < next_c.gates.len() && p1.max_output_depth() <= hard_cap {
                            next_c = p1;
                        }
                        if next_c.max_output_depth() > worker_cap || rng.usize(4) == 0 {
                            let r1 = next_c.reparent_min_depth(work_mat);
                            if r1.gates.len() <= next_c.gates.len() && r1.max_output_depth() <= next_c.max_output_depth() {
                                next_c = r1;
                            }
                        }
                    }

                    let ng2 = next_c.gates.len();
                    let nd2 = next_c.max_output_depth();

                    let accept = if let Some(td) = pull_td {
                        // In Depth-Pull mode: accept if gates <= cur_best_g and depth_excess does not worsen badly,
                        // or strict gate drop, or strict depth drop!
                        let e_old = depth_excess(&cur, td);
                        let e_new = depth_excess(&next_c, td);
                        (ng2 < cur.gates.len() && nd2 <= cur.max_output_depth())
                            || (ng2 <= cur_best_g && e_new <= e_old)
                            || (allow_upshift > 0 && ng2 <= cur_best_g + 1 && e_new < e_old)
                            || (ng2 <= cur.gates.len() && e_new <= e_old + 50 && rng.usize(4) == 0)
                    } else {
                        ng2 < cur.gates.len()
                            || (ng2 == cur.gates.len() && nd2 <= cur.max_output_depth())
                            || (ng2 == cur.gates.len() && nd2 <= hard_cap && rng.usize(2) == 0)
                            || (allow_upshift > 0 && ng2 <= cur_best_g + 1 && nd2 <= hard_cap)
                    };

                    if accept {
                        cur = next_c;
                        let is_strict = (ng2, nd2) < (cur_best_g, cur_best_d);
                        if is_strict || (nd2 <= worker_cap && ng2 < cur_best_g) {
                            if nd2 <= worker_cap {
                                cur_best_g = ng2;
                                cur_best_d = nd2;
                            }
                            stale_iters = 0;

                            // Map back to primal space if dual worker, then register in global shared archive!
                            let primal_cand = if is_dual_worker {
                                let p0 = cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c);
                                polish_single_drop(p0, &mat_c, max_depth)
                            } else {
                                cur.clone()
                            };
                            let tot_m = moves_c.load(Ordering::Relaxed) + (local_moves % 256);
                            let mut s = shared_c.lock().unwrap();
                            s.register(primal_cand, &mat_c, max_depth, &out_c, t0, tot_m);
                        } else {
                            stale_iters += 1;
                        }
                    } else {
                        stale_iters += 1;
                    }
                } else {
                    stale_iters += 1;
                }

                // Periodic adopt-on-improve / restart from global elite archive when stale
                if stale_iters >= 450 {
                    stale_iters = 0;
                    let adopted = {
                        let s = shared_c.lock().unwrap();
                        if !s.elite_pool.is_empty() && rng.usize(3) == 0 {
                            s.elite_pool[rng.usize(s.elite_pool.len())].clone()
                        } else if let Some((_, _, bc)) = &s.best_under_cap {
                            bc.clone()
                        } else {
                            s.best_overall.2.clone()
                        }
                    };
                    cur = if is_dual_worker {
                        adopted.dualize_square(&mat_c).compact(work_mat).reparent_min_depth(work_mat)
                    } else {
                        adopted
                    };
                    cur_best_g = cur.gates.len();
                    cur_best_d = cur.max_output_depth();
                }
            }
            moves_c.fetch_add(local_moves % 256, Ordering::Relaxed);
        }));
    }

    // Sleep in 250ms ticks so early target stop works immediately
    let deadline = Instant::now() + dur;
    while Instant::now() < deadline && !stop.load(Ordering::Relaxed) {
        thread::sleep(Duration::from_millis(250));
    }
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let s = shared.lock().unwrap();
    println!(
        "=== OPTIMIZE DONE ({:.2}s, {} LNS moves) ===",
        t0.elapsed().as_secs_f64(),
        total_moves.load(Ordering::Relaxed)
    );
    println!("Pareto frontier:");
    for (&d, pc) in &s.pareto {
        println!("  {}@{}", pc.gates.len(), d);
    }
    if let Some((bg, bd, _)) = &s.best_under_cap {
        println!("Best under cap={}: {}@{} -> {}", max_depth, bg, bd, out_path.display());
    }
}
