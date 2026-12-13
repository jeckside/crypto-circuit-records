use crate::circuit::{save_slp, transpose_matrix, Circuit, FastMap, Matrix};
use crate::constructive::Rng;
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

/// Fast open-addressing hash map for u128 -> u64 (packs depth:16 | a:16 | b:16).
#[derive(Clone)]
pub struct FastMap64 {
    keys: Vec<u128>,
    vals: Vec<u64>,
    mask: usize,
}

impl FastMap64 {
    #[inline]
    pub fn with_capacity(cap: usize) -> Self {
        let sz = (cap * 2 + 32).next_power_of_two();
        Self {
            keys: vec![0u128; sz],
            vals: vec![0u64; sz],
            mask: sz - 1,
        }
    }

    #[inline]
    fn hash(k: u128) -> usize {
        let lo = k as u64;
        let hi = (k >> 64) as u64;
        let mut x = lo ^ hi.wrapping_mul(0x9E3779B97F4A7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
        (x ^ (x >> 31)) as usize
    }

    #[inline]
    pub fn insert_min_depth(&mut self, k: u128, depth: u16, a: u16, b: u16) {
        if k == 0 {
            return;
        }
        let packed = ((depth as u64) << 32) | ((a as u64) << 16) | (b as u64);
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == 0 {
                unsafe {
                    *self.keys.get_unchecked_mut(idx) = k;
                    *self.vals.get_unchecked_mut(idx) = packed;
                }
                return;
            }
            if cur == k {
                let old = unsafe { *self.vals.get_unchecked(idx) };
                if packed < old {
                    unsafe {
                        *self.vals.get_unchecked_mut(idx) = packed;
                    }
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn get(&self, k: u128) -> Option<(u16, u16, u16)> {
        if k == 0 {
            return None;
        }
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == k {
                let p = unsafe { *self.vals.get_unchecked(idx) };
                return Some(((p >> 32) as u16, ((p >> 16) & 0xFFFF) as u16, (p & 0xFFFF) as u16));
            }
            if cur == 0 {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

struct DagState {
    vals: Vec<u128>,
    depths: Vec<u16>,
    max_allowed: Vec<u16>,
    consumers: Vec<Vec<u16>>,
    is_target: Vec<bool>,
    val_map: FastMap,
}

fn build_dag_state(c: &Circuit, depth_cap: usize) -> DagState {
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
    let mut is_target = vec![false; total];
    let cap16 = depth_cap.min(60000) as u16;
    let mut max_allowed = vec![cap16; total];
    let mut used = vec![u16::MAX; total];
    for &ow in &c.outputs {
        is_target[ow as usize] = true;
        used[ow as usize] = used[ow as usize].min(cap16);
    }
    for g in (0..g_cnt).rev() {
        let wi = n + g;
        let lim = used[wi];
        if lim < u16::MAX {
            max_allowed[wi] = lim;
            let pl = lim.saturating_sub(1);
            let (a, b) = c.gates[g];
            used[a as usize] = used[a as usize].min(pl);
            used[b as usize] = used[b as usize].min(pl);
        }
    }
    for i in 0..n {
        if used[i] < u16::MAX {
            max_allowed[i] = used[i];
        }
    }
    DagState {
        vals,
        depths,
        max_allowed,
        consumers,
        is_target,
        val_map,
    }
}

/// MECHANISM 1: Exact Multi-Fanout Algebraic Gauge Shift (`w -> w ^ u`) & Associative Rotation!
///
/// For any non-target internal wire `w = a ^ b` with consumers `c_i = w ^ d_i` (i = 1..f):
///   Tests shifting `w` to `w' = w ^ u` for EVERY non-descendant wire `u in Base`!
///   - If `w' in Base` (0 gates) and every `u ^ d_i` is in `Base` (or `u == d_i`, 0 gates!): **INSTANT -1 OR -2 GATE COLLAPSE!**
///   - If `w' = p ^ q` in `Base` (1 gate) and `u == d_i` for some consumer: **INSTANT -1 GATE COLLAPSE!**
///   - If `w' = p ^ q` in `Base` (1 gate) and all `u ^ d_i` in `Base`: **EXACT 0-COST HUB GAUGE SHIFT** (reshapes ALL `f` consumers simultaneously AND can drop depth!)
///   - Also checks exact associative rotations `(a ^ b) ^ d_i -> (a ^ d_i) ^ b` and `(b ^ d_i) ^ a`!
fn try_gauge_shift_or_assoc(
    c: &Circuit,
    mat: &Matrix,
    dag: &DagState,
    rng: &mut Rng,
    depth_cap: usize,
    allow_equal: bool,
    allow_plus1: bool,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    if g_cnt < 3 {
        return None;
    }

    // Pick a random non-target internal gate (try up to 6 candidates to find rich gauge shifts)
    let mut best_cand: Option<(i32, usize, Circuit)> = None; // (delta_gates, depth, circuit)

    for _attempt in 0..6 {
        let g_w = rng.usize(g_cnt);
        let w = n + g_w;
        if dag.is_target[w] {
            continue;
        }
        let cons = &dag.consumers[w];
        let f = cons.len();
        if f == 0 || f > 8 {
            continue;
        }

        // Compute transitive descendants of w
        let mut desc = vec![false; total];
        desc[w] = true;
        for g in (g_w + 1)..g_cnt {
            let (pa, pb) = c.gates[g];
            if desc[pa as usize] || desc[pb as usize] {
                desc[n + g] = true;
            }
        }

        // Collect (consumer_gate_idx, other_parent_wire, other_parent_val, consumer_max_allowed_depth)
        let mut c_info: Vec<(usize, u16, u128, u16)> = Vec::with_capacity(f);
        let mut min_c_lim = u16::MAX;
        for &cg_u16 in cons {
            let cg = cg_u16 as usize;
            let (pa, pb) = c.gates[cg];
            let d_wire = if pa as usize == w { pb } else { pa };
            let lim = dag.max_allowed[n + cg];
            min_c_lim = min_c_lim.min(lim);
            c_info.push((cg, d_wire, dag.vals[d_wire as usize], lim));
        }

        // Build clean list of non-descendant Base wires (valid before w's consumers!)
        let mut base_wires: Vec<u16> = Vec::with_capacity(total);
        let mut base_map = FastMap::with_capacity(total + 16);
        for bw in 0..total {
            if !desc[bw] && dag.vals[bw] != 0 {
                base_wires.push(bw as u16);
                base_map.insert(dag.vals[bw], bw as u32);
            }
        }

        let w_val = dag.vals[w];
        let mut hits: Vec<(i32, u16, Option<(u16, u16)>, Vec<(usize, Option<u16>, Option<(u16, u16)>)>)> = Vec::new();

        // Candidate shift vectors `u`:
        //  (1) All `d_i` (gives w' = w ^ d_i == c_i!! Zero gates for c_i!)
        //  (2) All `a`, `b` (parents of w: gives w' = b or w' = a -> direct drop!)
        //  (3) Sample of Base wires `u` (or ALL Base wires when total <= 160!)
        let mut u_list: Vec<u16> = Vec::with_capacity(base_wires.len());
        for &(_, dw, _, _) in &c_info {
            if !desc[dw as usize] {
                u_list.push(dw);
            }
        }
        let (wa, wb) = c.gates[g_w];
        u_list.push(wa);
        u_list.push(wb);

        // Also add any base wire `u` such that `u ^ d_0` is in `base_map`!
        // WAIT A SECOND!! For `c_0 = w ^ d_0 = w' ^ (u ^ d_0)` to cost 1 gate without extra helpers,
        // `e_0 = u ^ d_0` MUST be in `Base` -> meaning `u = e_0 ^ d_0`!!
        // So scanning `e_0 in Base` and testing `u = d_0 ^ e_0` finds EVERY SINGLE ZERO-EXTRA-GATE SHIFT!
        let d0_val = c_info[0].2;
        for &bw in &base_wires {
            u_list.push(bw);
            // Also check shift by `e0 ^ d0` (even when u itself is NOT in Base!!)!
            let u_val = dag.vals[bw as usize] ^ d0_val;
            if u_val == 0 {
                continue;
            }
            // Check w' = w ^ u_val!
            let wp_val = w_val ^ u_val;
            if wp_val == 0 || wp_val == w_val {
                continue;
            }
            // Check how many consumers are satisfied with 0 or 1 gate using wp_val!
            let mut wp_in_base = base_map.get(wp_val).map(|x| x as u16);
            let mut wp_pair: Option<(u16, u16)> = None;
            let mut wp_depth: u16 = 0;

            if let Some(ex) = wp_in_base {
                wp_depth = dag.depths[ex as usize];
            } else {
                // Check if wp_val is 1-gate reachable in Base at depth < min_c_lim!
                let mut best_p: Option<(u16, u16, u16)> = None;
                for &ba in &base_wires {
                    let da = dag.depths[ba as usize];
                    if da + 1 >= min_c_lim {
                        continue;
                    }
                    if let Some(bb_u32) = base_map.get(wp_val ^ dag.vals[ba as usize]) {
                        let bb = bb_u32 as u16;
                        if ba < bb {
                            let nd = da.max(dag.depths[bb as usize]) + 1;
                            if nd < min_c_lim && best_p.map_or(true, |p| nd < p.2) {
                                best_p = Some((ba, bb, nd));
                            }
                        }
                    }
                }
                if let Some((ba, bb, nd)) = best_p {
                    wp_pair = Some((ba, bb));
                    wp_depth = nd;
                } else {
                    continue;
                }
            }

            // Now check EVERY consumer c_i = w ^ d_i = wp ^ (u_val ^ d_i)!
            let mut ok_all = true;
            let mut new_cost: i32 = if wp_in_base.is_some() { 0 } else { 1 };
            let mut cons_plan: Vec<(usize, Option<u16>, Option<(u16, u16)>)> = Vec::with_capacity(f);

            for &(cg, _, di_val, clim) in &c_info {
                let ei_val = u_val ^ di_val;
                if ei_val == 0 {
                    // c_i == wp!! 0 extra gates!
                    if wp_depth <= clim {
                        cons_plan.push((cg, None, None)); // directly mapped to wp!
                    } else {
                        ok_all = false;
                        break;
                    }
                } else if let Some(ei_w) = base_map.get(ei_val) {
                    let ew = ei_w as u16;
                    if wp_depth.max(dag.depths[ew as usize]) + 1 <= clim {
                        new_cost += 1;
                        cons_plan.push((cg, Some(ew), None)); // c_i = wp ^ ew!
                    } else {
                        ok_all = false;
                        break;
                    }
                } else {
                    // Can c_i bypass wp completely via existing Base pair?
                    let ci_val = dag.vals[n + cg];
                    let mut bypass: Option<(u16, u16)> = None;
                    for &ba in &base_wires {
                        let da = dag.depths[ba as usize];
                        if da >= clim {
                            continue;
                        }
                        if let Some(bb_u32) = base_map.get(ci_val ^ dag.vals[ba as usize]) {
                            let bb = bb_u32 as u16;
                            if ba < bb && da.max(dag.depths[bb as usize]) + 1 <= clim {
                                bypass = Some((ba, bb));
                                break;
                            }
                        }
                    }
                    if let Some((ba, bb)) = bypass {
                        new_cost += 1;
                        cons_plan.push((cg, None, Some((ba, bb))));
                    } else {
                        ok_all = false;
                        break;
                    }
                }
            }

            if ok_all {
                let old_cost = (1 + f) as i32;
                let delta = new_cost - old_cost;
                if delta < 0 || (delta == 0 && allow_equal) || (delta == 1 && allow_plus1) {
                    hits.push((delta, wp_in_base.unwrap_or(u16::MAX), wp_pair, cons_plan));
                    if delta < 0 {
                        break;
                    }
                }
            }
        }

        if !hits.is_empty() {
            hits.sort_by_key(|x| x.0);
            let best_d = hits[0].0;
            let top: Vec<_> = hits.into_iter().filter(|x| x.0 == best_d).collect();
            let chosen = &top[rng.usize(top.len())];

            // Materialize the gauge-shifted circuit cleanly!
            // Order: all !desc gates, then wp (if new), then re-parented consumers, then remaining desc gates!
            let mut old_to_new = vec![u16::MAX; total];
            for i in 0..n {
                old_to_new[i] = i as u16;
            }
            let mut new_gates: Vec<(u16, u16)> = Vec::with_capacity(g_cnt + 2);
            for g in 0..g_cnt {
                let wi = n + g;
                if !desc[wi] {
                    let (pa, pb) = c.gates[g];
                    let na = old_to_new[pa as usize];
                    let nb = old_to_new[pb as usize];
                    let nw = (n + new_gates.len()) as u16;
                    new_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                    old_to_new[wi] = nw;
                }
            }

            let wp_new_wire: u16 = if chosen.1 != u16::MAX {
                old_to_new[chosen.1 as usize]
            } else {
                let (pa, pb) = chosen.2.unwrap();
                let na = old_to_new[pa as usize];
                let nb = old_to_new[pb as usize];
                let nw = (n + new_gates.len()) as u16;
                new_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                nw
            };

            let mut is_cons_gate = vec![false; g_cnt];
            for &(cg, opt_ew, opt_byp) in &chosen.3 {
                is_cons_gate[cg] = true;
                let wi = n + cg;
                if let Some(ew) = opt_ew {
                    let ne = old_to_new[ew as usize];
                    let nw = (n + new_gates.len()) as u16;
                    new_gates.push(if wp_new_wire < ne { (wp_new_wire, ne) } else { (ne, wp_new_wire) });
                    old_to_new[wi] = nw;
                } else if let Some((ba, bb)) = opt_byp {
                    let na = old_to_new[ba as usize];
                    let nb = old_to_new[bb as usize];
                    let nw = (n + new_gates.len()) as u16;
                    new_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                    old_to_new[wi] = nw;
                } else {
                    // c_i == wp directly!
                    old_to_new[wi] = wp_new_wire;
                }
            }

            // Re-attach remaining strict descendants of w
            let mut valid_build = true;
            for g in (g_w + 1)..g_cnt {
                let wi = n + g;
                if desc[wi] && !is_cons_gate[g] {
                    let (pa, pb) = c.gates[g];
                    let na = old_to_new[pa as usize];
                    let nb = old_to_new[pb as usize];
                    if na == u16::MAX || nb == u16::MAX || na == nb {
                        valid_build = false;
                        break;
                    }
                    let nw = (n + new_gates.len()) as u16;
                    new_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                    old_to_new[wi] = nw;
                }
            }
            if !valid_build {
                continue;
            }
            let mut new_outs = Vec::with_capacity(mat.rows);
            for &ow in &c.outputs {
                let nw = old_to_new[ow as usize];
                if nw == u16::MAX {
                    valid_build = false;
                    break;
                }
                new_outs.push(nw);
            }
            if !valid_build {
                continue;
            }

            let cand = Circuit {
                n_in: n,
                gates: new_gates,
                outputs: new_outs,
            }
            .compact(mat)
            .reparent_min_depth(mat);

            if let Ok((cg, cd)) = cand.verify(mat) {
                if cd <= depth_cap {
                    let dlt = (cg as i32) - (g_cnt as i32);
                    if best_cand.as_ref().map_or(true, |b| (dlt, cd) < (b.0, b.1)) {
                        best_cand = Some((dlt, cd, cand));
                        if dlt < 0 {
                            return best_cand.map(|x| x.2);
                        }
                    }
                }
            }
        }
    }
    best_cand.map(|x| x.2)
}

/// MECHANISM 2: Exact `PairMap` Branch-and-Bound Window Resynthesis (`K -> <= K-1` or Depth Pull!)
///
/// Rips out a connected sub-DAG of `K = 3..9` gates, builds exact `PairMap64` of ALL 2-sums in `Base`,
/// and runs exact iterative-deepening branch-and-bound with admissible lower bounds!
fn bnb_solve(
    base_vals: &mut Vec<u128>,
    base_depths: &mut Vec<u16>,
    base_map: &mut FastMap,
    pair_map: &mut FastMap64,
    added_gates: &mut Vec<(u16, u16)>,
    req_vals: &[u128],
    req_depths: &[u16],
    solved: &mut [Option<u16>],
    rem_idx: &[usize],
    budget: usize,
    nodes_left: &mut usize,
    rng: &mut Rng,
) -> bool {
    if rem_idx.is_empty() {
        return true;
    }
    if *nodes_left == 0 || rem_idx.len() > budget {
        return false;
    }
    *nodes_left -= 1;

    // 1. Check if any remaining target is already in base_map (0 gates!) or 1-gate reachable in pair_map!
    let mut forced_1gate: Option<(usize, u16, u16, u16)> = None;
    let mut all_1gate = true;
    let mut any_needs_3plus = false;

    for (pos, &ri) in rem_idx.iter().enumerate() {
        let tv = req_vals[ri];
        let td = req_depths[ri];
        if let Some(bw) = base_map.get(tv) {
            if base_depths[bw as usize] <= td {
                solved[ri] = Some(bw as u16);
                let mut next_rem = rem_idx.to_vec();
                next_rem.swap_remove(pos);
                let ok = bnb_solve(
                    base_vals,
                    base_depths,
                    base_map,
                    pair_map,
                    added_gates,
                    req_vals,
                    req_depths,
                    solved,
                    &next_rem,
                    budget,
                    nodes_left,
                    rng,
                );
                if ok {
                    return true;
                }
                solved[ri] = None;
                return false;
            }
        }
        if let Some((pd, a, b)) = pair_map.get(tv) {
            if pd <= td {
                if forced_1gate.is_none() {
                    forced_1gate = Some((pos, pd, a, b));
                }
                continue;
            }
        }
        all_1gate = false;
        // Quick check if 2-gate reachable: tv ^ b in pair_map with depth < td
        if td >= 2 && rem_idx.len() + 2 > budget {
            let mut is_2g = false;
            for b in 0..base_vals.len() {
                if base_depths[b] < td {
                    if let Some((pd, _, _)) = pair_map.get(tv ^ unsafe { *base_vals.get_unchecked(b) }) {
                        if pd < td {
                            is_2g = true;
                            break;
                        }
                    }
                }
            }
            if !is_2g {
                any_needs_3plus = true;
            }
        }
    }

    // Admissible Lower-Bound Pruning!
    if !all_1gate && rem_idx.len() + 1 > budget {
        return false;
    }
    if any_needs_3plus && rem_idx.len() + 2 > budget {
        return false;
    }

    // Forced optimal 1-gate step: take it immediately (strictly dominates deferring when all others can reuse it!)
    if let Some((pos, pd, a, b)) = forced_1gate {
        let ri = rem_idx[pos];
        let tv = req_vals[ri];
        let new_id = base_vals.len() as u16;
        let old_base_len = base_vals.len();
        base_vals.push(tv);
        base_depths.push(pd);
        let mut next_bmap = base_map.clone();
        next_bmap.insert(tv, new_id as u32);
        let mut next_pmap = pair_map.clone();
        let max_req_d = req_depths.iter().copied().max().unwrap_or(16);
        for u in 0..old_base_len {
            let nd = pd.max(base_depths[u]) + 1;
            if nd <= max_req_d {
                let s = tv ^ base_vals[u];
                if s != 0 && next_bmap.get(s).is_none() {
                    next_pmap.insert_min_depth(s, nd, u as u16, new_id);
                }
            }
        }
        added_gates.push((a, b));
        solved[ri] = Some(new_id);
        let mut next_rem = rem_idx.to_vec();
        next_rem.swap_remove(pos);

        let ok = bnb_solve(
            base_vals,
            base_depths,
            &mut next_bmap,
            &mut next_pmap,
            added_gates,
            req_vals,
            req_depths,
            solved,
            &next_rem,
            budget - 1,
            nodes_left,
            rng,
        );
        if ok {
            return true;
        }
        solved[ri] = None;
        added_gates.pop();
        base_vals.pop();
        base_depths.pop();
        return false;
    }

    // Now ALL remaining targets need >= 2 gates!
    // Enumerate productive candidate helpers `h` from `pair_map` that unlock >= 1 target directly (`h = tv ^ u`)!
    let blen = base_vals.len();
    let max_req_d = req_depths.iter().copied().max().unwrap_or(16);
    let mut seen_h = FastMap::with_capacity(512);
    let mut cands: Vec<(i32, u128, u16, u16, u16)> = Vec::new(); // (score, h, dh, a, b)

    for &ri in rem_idx {
        let tv = req_vals[ri];
        let td = req_depths[ri];
        if td < 2 {
            continue;
        }
        for u in 0..blen {
            if base_depths[u] >= td {
                continue;
            }
            let h = tv ^ unsafe { *base_vals.get_unchecked(u) };
            if h == 0 || base_map.get(h).is_some() || seen_h.get(h).is_some() {
                continue;
            }
            if let Some((dh, a, b)) = pair_map.get(h) {
                if dh < td {
                    seen_h.insert(h, 1);
                    // Score h: how many targets does h unlock directly (1-gate) AND how many drop to 2-gate?
                    let mut direct = 0i32;
                    let mut near2 = 0i32;
                    for &rk in rem_idx {
                        let tk = req_vals[rk];
                        let dk = req_depths[rk];
                        if dh < dk {
                            if let Some(w_u32) = base_map.get(tk ^ h) {
                                if base_depths[w_u32 as usize] < dk {
                                    direct += 1;
                                    continue;
                                }
                            }
                            if let Some((pd2, _, _)) = pair_map.get(tk ^ h) {
                                if pd2 < dk {
                                    near2 += 1;
                                }
                            }
                        }
                    }
                    let sc = direct * 1000 + near2 * 120 - (dh as i32) * 15;
                    cands.push((sc, h, dh, a, b));
                }
            }
        }
    }

    if cands.is_empty() {
        return false;
    }
    // Sort descending by score; add slight jitter on ties
    cands.sort_by(|x, y| y.0.cmp(&x.0));
    let branch_width = if budget <= rem_idx.len() + 1 {
        // Only helpers unlocking >= 2 targets directly (or 1 target when only 1 target left!) can possibly work!
        let min_dir = if rem_idx.len() >= 2 { 2000 } else { 900 };
        cands.retain(|x| x.0 >= min_dir - 200);
        cands.len().min(12)
    } else {
        cands.len().min(6)
    };
    if branch_width == 0 {
        return false;
    }

    // Small shuffle inside top tie group for diversity
    if branch_width > 2 && rng.usize(2) == 0 {
        let j = rng.usize(branch_width.min(3));
        cands.swap(0, j);
    }

    for idx_c in 0..branch_width {
        let (_, h, dh, a, b) = cands[idx_c];
        let new_id = base_vals.len() as u16;
        let old_base_len = base_vals.len();
        base_vals.push(h);
        base_depths.push(dh);
        let mut next_bmap = base_map.clone();
        next_bmap.insert(h, new_id as u32);
        let mut next_pmap = pair_map.clone();
        for u in 0..old_base_len {
            let nd = dh.max(base_depths[u]) + 1;
            if nd <= max_req_d {
                let s = h ^ base_vals[u];
                if s != 0 && next_bmap.get(s).is_none() {
                    next_pmap.insert_min_depth(s, nd, u as u16, new_id);
                }
            }
        }
        added_gates.push((a, b));

        let ok = bnb_solve(
            base_vals,
            base_depths,
            &mut next_bmap,
            &mut next_pmap,
            added_gates,
            req_vals,
            req_depths,
            solved,
            rem_idx,
            budget - 1,
            nodes_left,
            rng,
        );
        if ok {
            return true;
        }
        added_gates.pop();
        base_vals.pop();
        base_depths.pop();
    }
    false
}

/// Run Exact `PairMap` Branch-and-Bound Window Resynthesis on a connected `K`-gate window (`K = 3..9`)!
fn try_exact_window_resynth(
    c: &Circuit,
    mat: &Matrix,
    dag: &DagState,
    rng: &mut Rng,
    depth_cap: usize,
    k_target: usize,
    allow_equal: bool,
    pull_depth: bool,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    if g_cnt < 5 {
        return None;
    }

    // Pick a connected window of `k_target` gates (preferring critical-path gates when pull_depth is true!)
    let mut removed = vec![false; g_cnt];
    let g0 = if pull_depth {
        let deep: Vec<usize> = (0..g_cnt)
            .filter(|&g| (dag.depths[n + g] as usize) >= depth_cap.saturating_sub(1))
            .collect();
        if !deep.is_empty() {
            deep[rng.usize(deep.len())]
        } else {
            rng.usize(g_cnt)
        }
    } else {
        rng.usize(g_cnt)
    };

    removed[g0] = true;
    let mut rem_count = 1usize;
    let mut frontier = vec![g0];
    let mut tries = 0;
    while rem_count < k_target && !frontier.is_empty() && tries < 40 {
        tries += 1;
        let cur = frontier[rng.usize(frontier.len())];
        let mut neigh = Vec::new();
        let (pa, pb) = c.gates[cur];
        if (pa as usize) >= n && !removed[(pa as usize) - n] {
            neigh.push((pa as usize) - n);
        }
        if (pb as usize) >= n && !removed[(pb as usize) - n] {
            neigh.push((pb as usize) - n);
        }
        for &cg in &dag.consumers[n + cur] {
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
        frontier.push(nxt);
    }

    // Mark transitive descendants of `removed`
    let mut down = vec![false; total];
    for g in 0..g_cnt {
        let wi = n + g;
        let (a, b) = c.gates[g];
        if removed[g] || down[a as usize] || down[b as usize] {
            down[wi] = true;
        }
    }

    // Boundary required values
    let mut req_vals = Vec::new();
    let mut req_depths = Vec::new();
    let mut req_wires = Vec::new();
    for g in 0..g_cnt {
        if !removed[g] {
            continue;
        }
        let wi = n + g;
        let needed = dag.is_target[wi] || dag.consumers[wi].iter().any(|&cg| !removed[cg as usize]);
        if needed {
            req_vals.push(dag.vals[wi]);
            let mut rd = dag.max_allowed[wi];
            if pull_depth && (dag.depths[wi] as usize) >= depth_cap {
                rd = rd.min((depth_cap.saturating_sub(1).max(1)) as u16);
            }
            req_depths.push(rd);
            req_wires.push(wi as u16);
        }
    }

    if req_vals.is_empty() || req_vals.len() > 8 {
        return None;
    }

    let budget = if allow_equal { rem_count } else { rem_count.saturating_sub(1) };
    if req_vals.len() > budget {
        return None;
    }

    // Collect Base wires (`!down[w]`). If huge (64x64 / 128x128 with > 220 wires), keep inputs + all wires
    // sharing bits with req_vals up to 200 wires so PairMap stays < 20,000 entries (< 60 us!).
    let mut base_old: Vec<u16> = Vec::with_capacity(total);
    let mut base_vals: Vec<u128> = Vec::with_capacity(total + 16);
    let mut base_depths: Vec<u16> = Vec::with_capacity(total + 16);
    let mut base_map = FastMap::with_capacity(total + 32);

    let max_req_d = req_depths.iter().copied().max().unwrap_or(16);
    let mut all_surv: Vec<usize> = (0..total)
        .filter(|&w| !down[w] && dag.vals[w] != 0 && dag.depths[w] <= max_req_d)
        .collect();

    if all_surv.len() > 190 {
        // Keep all wires appearing as parents of removed gates + highest bit-overlap with req_vals!
        let mut union_mask = 0u128;
        for &rv in &req_vals {
            union_mask |= rv;
        }
        let mut must = vec![false; total];
        for g in 0..g_cnt {
            if removed[g] {
                let (pa, pb) = c.gates[g];
                if !down[pa as usize] {
                    must[pa as usize] = true;
                }
                if !down[pb as usize] {
                    must[pb as usize] = true;
                }
            }
        }
        all_surv.sort_by_key(|&w| {
            let m = if must[w] { 0 } else { 1 };
            let ov = (dag.vals[w] & union_mask).count_ones();
            (m, std::cmp::Reverse(ov), dag.depths[w])
        });
        all_surv.truncate(190);
        all_surv.sort_unstable();
    }

    for w in all_surv {
        let idx = base_vals.len() as u32;
        base_old.push(w as u16);
        base_vals.push(dag.vals[w]);
        base_depths.push(dag.depths[w]);
        base_map.insert(dag.vals[w], idx);
    }
    let init_blen = base_vals.len();

    // Build exact PairMap64 of all 2-sums in Base!
    let est_pairs = (init_blen * init_blen) / 2;
    let mut pair_map = FastMap64::with_capacity(est_pairs.min(32768));
    for a in 0..init_blen {
        let da = unsafe { *base_depths.get_unchecked(a) };
        if da >= max_req_d {
            continue;
        }
        let va = unsafe { *base_vals.get_unchecked(a) };
        for b in (a + 1)..init_blen {
            let db = unsafe { *base_depths.get_unchecked(b) };
            let nd = da.max(db) + 1;
            if nd <= max_req_d {
                let s = va ^ unsafe { *base_vals.get_unchecked(b) };
                if s != 0 && base_map.get(s).is_none() {
                    pair_map.insert_min_depth(s, nd, a as u16, b as u16);
                }
            }
        }
    }

    // Run exact Branch-and-Bound!
    // First try STRICT reduction (`rem_count - 1`); if `allow_equal`, fallback to `rem_count`.
    let try_budgets: Vec<usize> = if allow_equal && rem_count > 1 {
        vec![rem_count - 1, rem_count]
    } else {
        vec![budget]
    };

    for b_lim in try_budgets {
        if req_vals.len() > b_lim {
            continue;
        }
        let mut bv = base_vals.clone();
        let mut bd = base_depths.clone();
        let mut bm = base_map.clone();
        let mut pm = pair_map.clone();
        let mut added_gates: Vec<(u16, u16)> = Vec::with_capacity(b_lim);
        let mut solved: Vec<Option<u16>> = vec![None; req_vals.len()];
        let rem_idx: Vec<usize> = (0..req_vals.len()).collect();
        let mut nodes_left = 120usize;

        if bnb_solve(
            &mut bv,
            &mut bd,
            &mut bm,
            &mut pm,
            &mut added_gates,
            &req_vals,
            &req_depths,
            &mut solved,
            &rem_idx,
            b_lim,
            &mut nodes_left,
            rng,
        ) {
            // Reconstruct full circuit!
            let mut old_to_new = vec![u16::MAX; total];
            for i in 0..n {
                old_to_new[i] = i as u16;
            }
            let mut out_gates: Vec<(u16, u16)> = Vec::with_capacity(g_cnt + 2);
            for g in 0..g_cnt {
                let wi = n + g;
                if !down[wi] {
                    let (pa, pb) = c.gates[g];
                    let na = old_to_new[pa as usize];
                    let nb = old_to_new[pb as usize];
                    let nw = (n + out_gates.len()) as u16;
                    out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                    old_to_new[wi] = nw;
                }
            }
            let mut base_to_new = vec![u16::MAX; bv.len()];
            for bi in 0..init_blen {
                base_to_new[bi] = old_to_new[base_old[bi] as usize];
            }
            for (li, &(la, lb)) in added_gates.iter().enumerate() {
                let na = base_to_new[la as usize];
                let nb = base_to_new[lb as usize];
                let nw = (n + out_gates.len()) as u16;
                out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                base_to_new[init_blen + li] = nw;
            }
            for (i, &ow) in req_wires.iter().enumerate() {
                let bidx = solved[i].unwrap() as usize;
                old_to_new[ow as usize] = base_to_new[bidx];
            }
            let mut ok_re = true;
            for g in 0..g_cnt {
                let wi = n + g;
                if down[wi] && !removed[g] {
                    let (pa, pb) = c.gates[g];
                    let na = old_to_new[pa as usize];
                    let nb = old_to_new[pb as usize];
                    if na == u16::MAX || nb == u16::MAX || na == nb {
                        ok_re = false;
                        break;
                    }
                    let nw = (n + out_gates.len()) as u16;
                    out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
                    old_to_new[wi] = nw;
                }
            }
            if !ok_re {
                continue;
            }
            let mut new_outs = Vec::with_capacity(mat.rows);
            for &ow in &c.outputs {
                let nw = old_to_new[ow as usize];
                if nw == u16::MAX {
                    ok_re = false;
                    break;
                }
                new_outs.push(nw);
            }
            if !ok_re {
                continue;
            }
            let cand = Circuit {
                n_in: n,
                gates: out_gates,
                outputs: new_outs,
            }
            .compact(mat)
            .reparent_min_depth(mat);
            if let Ok((_, cd)) = cand.verify(mat) {
                if cd <= depth_cap {
                    return Some(cand);
                }
            }
        }
    }
    None
}

struct SharedHyper {
    pareto: BTreeMap<usize, Circuit>,
    best_under_cap: Option<(usize, usize, Circuit)>,
    buckets: BTreeMap<usize, Vec<Circuit>>,
}

impl SharedHyper {
    fn register(&mut self, c: Circuit, mat: &Matrix, depth_cap: usize, out_path: &Path, t0: Instant, moves: u64, tag: &str) -> bool {
        let (g, d) = match c.verify(mat) {
            Ok(v) => v,
            Err(_) => return false,
        };
        let mut improved = false;
        let dominated = self.pareto.iter().any(|(&pd, pc)| pd <= d && pc.gates.len() <= g);
        if !dominated {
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
                "[HYPER-PARETO t={:.2}s moves={} {}] NEW {}@{} (cap={})",
                t0.elapsed().as_secs_f64(),
                moves,
                tag,
                g,
                d,
                depth_cap
            );
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("best");
            let pf = out_path.with_file_name(format!("{}_xor{}_d{}.slp", stem, g, d));
            let _ = save_slp(&c, &pf, &format!("Hyper Pareto {}@{} via {}", g, d, tag));
        }

        let b = self.buckets.entry(d).or_default();
        if b.is_empty() || g < b[0].gates.len() {
            b.clear();
            b.push(c.clone());
        } else if g == b[0].gates.len() && b.len() < 16 {
            b.push(c.clone());
        }

        if d <= depth_cap {
            let better = match &self.best_under_cap {
                None => true,
                Some((bg, bd, _)) => (g, d) < (*bg, *bd),
            };
            if better {
                self.best_under_cap = Some((g, d, c.clone()));
                let _ = save_slp(&c, out_path, &format!("Hyper best cap={} -> {}@{}", depth_cap, g, d));
                improved = true;
            }
        }
        improved
    }

    fn best_for_cap(&self, cap: usize) -> Option<Circuit> {
        let mut best: Option<(usize, usize, &Circuit)> = None;
        for (&d, pc) in &self.pareto {
            if d <= cap {
                let g = pc.gates.len();
                if best.map_or(true, |(bg, bd, _)| (g, d) < (bg, bd)) {
                    best = Some((g, d, pc));
                }
            }
        }
        best.map(|x| x.2.clone())
    }
}

pub fn run_parallel_hyper(
    mat: Arc<Matrix>,
    initial_pool: Vec<Circuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    min_depth: usize,
    max_depth: usize,
    kmax: usize,
    allow_dual: bool,
) {
    let t0 = Instant::now();
    let total_moves = Arc::new(AtomicU64::new(0));
    let gauge_hits = Arc::new(AtomicU64::new(0));
    let bnb_hits = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let mat_t = if allow_dual && mat.rows == mat.cols {
        Some(Arc::new(transpose_matrix(&mat)))
    } else {
        None
    };

    let shared = Arc::new(Mutex::new(SharedHyper {
        pareto: BTreeMap::new(),
        best_under_cap: None,
        buckets: BTreeMap::new(),
    }));

    {
        let mut s = shared.lock().unwrap();
        for c in &initial_pool {
            let cr = c.compact(&mat).reparent_min_depth(&mat);
            s.register(cr.clone(), &mat, max_depth, out_path, t0, 0, "seed");
            if let Some(mt) = &mat_t {
                let cd1 = cr.dualize_square(&mat).compact(mt).reparent_min_depth(mt);
                if cd1.verify(mt).is_ok() {
                    let cd2 = cd1.dualize_square(mt).compact(&mat).reparent_min_depth(&mat);
                    if cd2.verify(&mat).is_ok() {
                        s.register(cd2, &mat, max_depth, out_path, t0, 0, "dual-seed");
                    }
                }
            }
        }
    }

    let out_arc = Arc::new(out_path.to_path_buf());
    let mut handles = Vec::new();

    for tid in 0..threads {
        let mat_c = Arc::clone(&mat);
        let mat_tc = mat_t.clone();
        let shared_c = Arc::clone(&shared);
        let stop_c = Arc::clone(&stop);
        let moves_c = Arc::clone(&total_moves);
        let gh_c = Arc::clone(&gauge_hits);
        let bh_c = Arc::clone(&bnb_hits);
        let out_c = Arc::clone(&out_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0xFACE_B00C_9988_7766u64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let span = max_depth.saturating_sub(min_depth) + 1;
            let my_cap = min_depth + (tid % span);
            let is_dual = mat_tc.is_some() && (tid % 4 == 3);
            let is_pull = !is_dual && (tid % 4 == 2);
            let work_mat: &Matrix = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };

            let adopt = |rng: &mut Rng| -> Circuit {
                let s = shared_c.lock().unwrap();
                let mut picked = None;
                if is_pull {
                    // Pick best circuit at depth my_cap + 1 or my_cap + 2 to pull depth down!
                    for d_try in (my_cap + 1)..=(my_cap + 3) {
                        if let Some(pc) = s.pareto.get(&d_try) {
                            picked = Some(pc.clone());
                            break;
                        }
                    }
                } else if rng.usize(3) == 0 {
                    if let Some(b) = s.buckets.get(&my_cap) {
                        if !b.is_empty() {
                            picked = Some(b[rng.usize(b.len())].clone());
                        }
                    }
                }
                let c0 = picked
                    .or_else(|| s.best_for_cap(my_cap))
                    .or_else(|| s.pareto.values().next().cloned())
                    .expect("non-empty pareto");
                if is_dual {
                    c0.dualize_square(&mat_c).compact(work_mat).reparent_min_depth(work_mat)
                } else {
                    c0
                }
            };

            let mut cur = adopt(&mut rng);
            let mut cur_g = cur.gates.len();
            let mut cur_d = cur.max_output_depth();
            let mut best_g_here = cur_g;
            let mut stale = 0usize;
            let mut local_moves = 0u64;

            while !stop_c.load(Ordering::Relaxed) {
                local_moves += 1;
                if local_moves % 64 == 0 {
                    moves_c.fetch_add(64, Ordering::Relaxed);
                }

                let hard_cap = if is_pull { cur_d.max(my_cap) } else { my_cap.max(cur_d) };
                let dag = build_dag_state(&cur, hard_cap);
                let mv = rng.usize(10);

                // Portfolio:
                //  0..4 (50%): Exact Multi-Fanout Gauge Shift (`w -> w ^ u`) -> instant -1/-2 collapse OR zero-cost hub reshape!
                //  5..8 (40%): Exact PairMap Branch-and-Bound Window Resynthesis (`K = 3..kmax`) -> SAT-equivalent optimal sub-circuit!
                //  9    (10%): Dual Bounce (`C -> C^T -> C`) to teleport across basins!
                if mv <= 4 {
                    let allow_plus1 = stale > 150 && (stale % 180) < 25 && cur_g <= best_g_here;
                    if let Some(cand) = try_gauge_shift_or_assoc(&cur, work_mat, &dag, &mut rng, hard_cap, true, allow_plus1) {
                        let ng = cand.gates.len();
                        let nd = cand.max_output_depth();
                        gh_c.fetch_add(1, Ordering::Relaxed);
                        let better = (ng < cur_g) || (ng == cur_g && nd < cur_d);
                        cur = cand;
                        cur_g = ng;
                        cur_d = nd;
                        if better {
                            if nd <= my_cap {
                                best_g_here = best_g_here.min(ng);
                            }
                            stale = 0;
                            let primal = if is_dual {
                                cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                            } else {
                                cur.clone()
                            };
                            let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 64);
                            shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot, "gauge");
                        } else {
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                } else if mv <= 8 {
                    let k = 3 + rng.usize(kmax.saturating_sub(2).max(1));
                    let allow_eq = rng.usize(2) == 0;
                    if let Some(cand) = try_exact_window_resynth(&cur, work_mat, &dag, &mut rng, hard_cap, k, allow_eq, is_pull) {
                        let ng = cand.gates.len();
                        let nd = cand.max_output_depth();
                        bh_c.fetch_add(1, Ordering::Relaxed);
                        let better = (ng < cur_g) || (ng == cur_g && nd < cur_d);
                        cur = cand;
                        cur_g = ng;
                        cur_d = nd;
                        if better {
                            if nd <= my_cap {
                                best_g_here = best_g_here.min(ng);
                            }
                            stale = 0;
                            let primal = if is_dual {
                                cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                            } else {
                                cur.clone()
                            };
                            let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 64);
                            shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot, "bnb-win");
                        } else {
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                } else if mat_tc.is_some() {
                    // Dual bounce!
                    let other_mat: &Matrix = if is_dual { &mat_c } else { mat_tc.as_ref().unwrap() };
                    let cd1 = cur.dualize_square(work_mat).compact(other_mat).reparent_min_depth(other_mat);
                    if cd1.verify(other_mat).is_ok() {
                        let cd2 = cd1.dualize_square(other_mat).compact(work_mat).reparent_min_depth(work_mat);
                        if let Ok((ng, nd)) = cd2.verify(work_mat) {
                            if ng <= cur_g && nd <= hard_cap {
                                let better = (ng < cur_g) || (ng == cur_g && nd < cur_d);
                                cur = cd2;
                                cur_g = ng;
                                cur_d = nd;
                                if better {
                                    stale = 0;
                                    let primal = if is_dual {
                                        cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                    } else {
                                        cur.clone()
                                    };
                                    let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 64);
                                    shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot, "dual-bounce");
                                }
                            }
                        }
                    }
                }

                if stale >= 350 {
                    stale = 0;
                    cur = adopt(&mut rng);
                    cur_g = cur.gates.len();
                    cur_d = cur.max_output_depth();
                    best_g_here = cur_g;
                }
            }
            moves_c.fetch_add(local_moves % 64, Ordering::Relaxed);
        }));
    }

    thread::sleep(dur);
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let s = shared.lock().unwrap();
    println!(
        "=== HYPER DONE ({:.2}s, {} moves, gauge_hits={}, bnb_hits={}) ===",
        t0.elapsed().as_secs_f64(),
        total_moves.load(Ordering::Relaxed),
        gauge_hits.load(Ordering::Relaxed),
        bnb_hits.load(Ordering::Relaxed)
    );
    println!("Pareto frontier:");
    for (&d, pc) in &s.pareto {
        println!("  {}@{}", pc.gates.len(), d);
    }
    if let Some((bg, bd, _)) = &s.best_under_cap {
        println!("Best under cap={}: {}@{} -> {}", max_depth, bg, bd, out_path.display());
    }
}
