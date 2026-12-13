use crate::circuit::{save_slp, transpose_matrix, Circuit, FastMap, Matrix};
use crate::constructive::Rng;
use crate::hyper_opt::FastMap64;
use std::collections::{BTreeMap, HashSet};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub struct Potential {
    pub gates: usize,
    pub max_d: usize,
    pub outs_above: usize,
    pub sum_sq_exc: u64,
    pub gates_above: usize,
    pub sum_out_d: usize,
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

/// Order-independent algebraic signature hash of a circuit's wire value set (exact isomorphism fingerprint!).
fn circuit_sig(c: &Circuit) -> u64 {
    let (vals, _) = c.eval_values_and_depths();
    let mut h1 = 0u64;
    let mut h2 = 0u64;
    for &v in &vals[c.n_in..] {
        let m = mix64((v as u64) ^ mix64((v >> 64) as u64));
        h1 = h1.wrapping_add(m);
        h2 ^= m.rotate_left(17);
    }
    h1 ^ h2.wrapping_mul(0x9E3779B97F4A7C15)
}

fn eval_potential(c: &Circuit, target_d: usize) -> Potential {
    let (_, depths) = c.eval_values_and_depths();
    let mut max_d = 0usize;
    let mut outs_above = 0usize;
    let mut sum_sq_exc = 0u64;
    let mut sum_out_d = 0usize;
    for &ow in &c.outputs {
        let d = depths[ow as usize] as usize;
        max_d = max_d.max(d);
        sum_out_d += d;
        if d > target_d {
            outs_above += 1;
            let e = (d - target_d) as u64;
            sum_sq_exc += e * e;
        }
    }
    let mut gates_above = 0usize;
    for &d in &depths[c.n_in..] {
        if (d as usize) > target_d {
            gates_above += 1;
        }
    }
    Potential {
        gates: c.gates.len(),
        max_d,
        outs_above,
        sum_sq_exc,
        gates_above,
        sum_out_d,
    }
}

struct RichDag {
    vals: Vec<u128>,
    depths: Vec<u16>,
    dist_to_out: Vec<u16>, // longest path from w to any output
    max_allowed: Vec<u16>,
    consumers: Vec<Vec<u16>>,
    is_target: Vec<bool>,
    crit_gates: Vec<usize>, // gate indices g on critical paths (depth[w] + dist_to_out[w] > target_d)
}

fn build_rich_dag(c: &Circuit, hard_cap: usize, target_d: usize) -> RichDag {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    let (vals, depths) = c.eval_values_and_depths();

    let mut consumers: Vec<Vec<u16>> = vec![Vec::new(); total];
    for (g, &(a, b)) in c.gates.iter().enumerate() {
        consumers[a as usize].push(g as u16);
        consumers[b as usize].push(g as u16);
    }

    let mut is_target = vec![false; total];
    let mut dist_to_out = vec![0u16; total];
    let mut live_out = vec![false; total];
    for &ow in &c.outputs {
        is_target[ow as usize] = true;
        live_out[ow as usize] = true;
    }
    for g in (0..g_cnt).rev() {
        let wi = n + g;
        if live_out[wi] {
            let (a, b) = c.gates[g];
            let nd = dist_to_out[wi] + 1;
            dist_to_out[a as usize] = dist_to_out[a as usize].max(nd);
            dist_to_out[b as usize] = dist_to_out[b as usize].max(nd);
            live_out[a as usize] = true;
            live_out[b as usize] = true;
        }
    }

    let cap16 = hard_cap.min(60000) as u16;
    let mut max_allowed = vec![cap16; total];
    let mut used = vec![u16::MAX; total];
    for &ow in &c.outputs {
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

    let mut crit_gates = Vec::new();
    for g in 0..g_cnt {
        let wi = n + g;
        if (depths[wi] as usize) + (dist_to_out[wi] as usize) > target_d {
            crit_gates.push(g);
        }
    }

    RichDag {
        vals,
        depths,
        dist_to_out,
        max_allowed,
        consumers,
        is_target,
        crit_gates,
    }
}

/// Direct Associative Depth-Rebalancing Rotation on Critical Path!
/// Finds any unbalanced gate `w = a ^ b` where `d[a] > d[b]` and `a = p ^ q` is an internal gate:
/// tries `w = (p ^ b) ^ q` and `w = (q ^ b) ^ p`!
/// - If `fanout(a) == 1` OR `p ^ b` already exists in Base: ZERO extra gates (or -1 gate if both!) and often -1 depth!
fn try_assoc_rebalance(
    c: &Circuit,
    mat: &Matrix,
    dag: &RichDag,
    rng: &mut Rng,
    hard_cap: usize,
    target_d: usize,
    tabu: &HashSet<u64>,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    let mut val_map = FastMap::with_capacity(total + 16);
    for w in 0..total {
        if dag.vals[w] != 0 {
            val_map.insert(dag.vals[w], w as u32);
        }
    }

    let cur_pot = eval_potential(c, target_d);
    let mut cands: Vec<(Potential, Circuit)> = Vec::new();

    // Scan critical gates first, then a random sample
    let scan_list: Vec<usize> = if !dag.crit_gates.is_empty() {
        dag.crit_gates.clone()
    } else {
        (0..g_cnt).collect()
    };

    for &g in &scan_list {
        let (pa, pb) = c.gates[g];
        for &(deep_w, shallow_w) in &[(pa, pb), (pb, pa)] {
            if (deep_w as usize) < n {
                continue;
            }
            let d_deep = dag.depths[deep_w as usize];
            let d_shal = dag.depths[shallow_w as usize];
            if d_deep <= d_shal {
                continue;
            }
            let dg = (deep_w as usize) - n;
            let (p, q) = c.gates[dg];
            let fanout_deep = dag.consumers[deep_w as usize].len();
            let deep_is_target = dag.is_target[deep_w as usize];

            for &(u, v) in &[(p, q), (q, p)] {
                // New pair: nw_val = u ^ shallow_w, then w = nw_val ^ v
                // Only valid if shallow_w does NOT depend on deep_w (we verify full circuit cleanly!)
                let nw_val = dag.vals[u as usize] ^ dag.vals[shallow_w as usize];
                if nw_val == 0 {
                    continue;
                }
                let exists_w = val_map.get(nw_val).map(|x| x as u16);
                let free_replace = exists_w.is_some() || (fanout_deep == 1 && !deep_is_target);
                if !free_replace {
                    continue;
                }

                // Construct candidate value set:
                // Remove `deep_w` if it's single-fanout non-target, add `nw_val` if new!
                let mut pool: Vec<u128> = Vec::with_capacity(g_cnt + 1);
                for gg in 0..g_cnt {
                    let wi = n + gg;
                    if gg == dg && fanout_deep == 1 && !deep_is_target {
                        continue;
                    }
                    pool.push(dag.vals[wi]);
                }
                if exists_w.is_none() {
                    pool.push(nw_val);
                }

                // Exact min-depth reconstruction on the rotated value set!
                let cand = reconstruct_min_depth_from_pool(n, &pool, mat, hard_cap);
                if let Some(cc) = cand {
                    let pot = eval_potential(&cc, target_d);
                    if pot.gates <= cur_pot.gates && pot.max_d <= hard_cap {
                        let sig = circuit_sig(&cc);
                        if pot < cur_pot || !tabu.contains(&sig) {
                            cands.push((pot, cc));
                            if pot.gates < cur_pot.gates || pot.max_d < cur_pot.max_d {
                                return Some(cands.pop().unwrap().1);
                            }
                        }
                    }
                }
            }
        }
    }

    if cands.is_empty() {
        return None;
    }
    cands.sort_by_key(|x| x.0);
    let best_p = cands[0].0;
    if best_p < cur_pot {
        Some(cands.swap_remove(0).1)
    } else {
        let top_n = cands.len().min(6);
        Some(cands.swap_remove(rng.usize(top_n)).1)
    }
}

/// Reconstruct exact minimum-depth circuit from an unordered pool of distinct wire values.
fn reconstruct_min_depth_from_pool(n_in: usize, pool: &[u128], mat: &Matrix, max_d: usize) -> Option<Circuit> {
    let cap = n_in + pool.len() + 32;
    let mut vals = Vec::with_capacity(cap);
    let mut parents = Vec::with_capacity(pool.len() + 4);
    let mut map = FastMap::with_capacity(cap);
    for i in 0..n_in {
        let v = 1u128 << i;
        vals.push(v);
        map.insert(v, i as u32);
    }
    let mut rem: Vec<u128> = Vec::with_capacity(pool.len());
    for &v in pool {
        if v != 0 && map.get(v).is_none() {
            rem.push(v);
        }
    }
    let mut ls = 0usize;
    let mut le = n_in;
    let mut depth = 0usize;
    while !rem.is_empty() && depth < max_d {
        depth += 1;
        let mut placed: Vec<(u128, u16, u16)> = Vec::new();
        let mut next_rem: Vec<u128> = Vec::with_capacity(rem.len());
        for &v in &rem {
            let mut found = None;
            for a in ls..le {
                let need = v ^ unsafe { *vals.get_unchecked(a) };
                if let Some(b_u32) = map.get(need) {
                    let b = b_u32 as usize;
                    if a != b {
                        found = Some(if a < b { (a as u16, b as u16) } else { (b as u16, a as u16) });
                        break;
                    }
                }
            }
            if let Some((a, b)) = found {
                placed.push((v, a, b));
            } else {
                next_rem.push(v);
            }
        }
        if placed.is_empty() {
            break;
        }
        ls = vals.len();
        for (v, a, b) in placed {
            if map.get(v).is_none() {
                let wid = vals.len() as u32;
                vals.push(v);
                parents.push((a, b));
                map.insert(v, wid);
            }
        }
        le = vals.len();
        rem = next_rem;
    }
    let mut outputs = Vec::with_capacity(mat.rows);
    for &t in &mat.rows_bits {
        outputs.push(map.get(t)? as u16);
    }
    let c = Circuit {
        n_in,
        gates: parents,
        outputs,
    }
    .compact(mat);
    let (_, cd) = c.verify(mat).ok()?;
    if cd <= max_d { Some(c) } else { None }
}

/// Multi-Fanout Gauge Shift (`w -> w ^ u`) targeting critical wires & strictly rejecting tabu duplicates!
fn try_critical_gauge_shift(
    c: &Circuit,
    mat: &Matrix,
    dag: &RichDag,
    rng: &mut Rng,
    hard_cap: usize,
    target_d: usize,
    tabu: &HashSet<u64>,
    allow_plus1: bool,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    let cur_pot = eval_potential(c, target_d);
    let mut best: Option<(Potential, Circuit)> = None;

    for attempt in 0..8 {
        let g_w = if !dag.crit_gates.is_empty() && attempt < 5 {
            dag.crit_gates[rng.usize(dag.crit_gates.len())]
        } else {
            rng.usize(g_cnt)
        };
        let w = n + g_w;
        if dag.is_target[w] {
            continue;
        }
        let cons = &dag.consumers[w];
        let f = cons.len();
        if f == 0 || f > 8 {
            continue;
        }

        let mut desc = vec![false; total];
        desc[w] = true;
        for g in (g_w + 1)..g_cnt {
            let (pa, pb) = c.gates[g];
            if desc[pa as usize] || desc[pb as usize] {
                desc[n + g] = true;
            }
        }

        let mut c_info: Vec<(usize, u128, u16)> = Vec::with_capacity(f);
        let mut min_lim = u16::MAX;
        for &cg_u16 in cons {
            let cg = cg_u16 as usize;
            let (pa, pb) = c.gates[cg];
            let dw = if pa as usize == w { pb } else { pa };
            let lim = dag.max_allowed[n + cg];
            min_lim = min_lim.min(lim);
            c_info.push((cg, dag.vals[dw as usize], lim));
        }

        let mut base_wires: Vec<u16> = Vec::with_capacity(total);
        let mut base_map = FastMap::with_capacity(total + 16);
        for bw in 0..total {
            if !desc[bw] && dag.vals[bw] != 0 {
                base_wires.push(bw as u16);
                base_map.insert(dag.vals[bw], bw as u32);
            }
        }

        let w_val = dag.vals[w];
        let d0_val = c_info[0].1;

        // Scan shifted wire candidates via e0 in Base -> u = e0 ^ d0 -> w' = w ^ u
        for &bw in &base_wires {
            let u_val = dag.vals[bw as usize] ^ d0_val;
            if u_val == 0 {
                continue;
            }
            let wp_val = w_val ^ u_val;
            if wp_val == 0 || wp_val == w_val {
                continue;
            }

            let wp_in_base = base_map.get(wp_val).map(|x| x as u16);
            let mut wp_ok = wp_in_base.is_some();
            if !wp_ok {
                for &ba in &base_wires {
                    if dag.depths[ba as usize] + 1 >= min_lim {
                        continue;
                    }
                    if let Some(bb_u32) = base_map.get(wp_val ^ dag.vals[ba as usize]) {
                        let bb = bb_u32 as u16;
                        if ba < bb && dag.depths[ba as usize].max(dag.depths[bb as usize]) + 1 < min_lim {
                            wp_ok = true;
                            break;
                        }
                    }
                }
            }
            if !wp_ok {
                continue;
            }

            // Quick feasibility check on remaining consumers
            let mut extra = if wp_in_base.is_some() { -1i32 } else { 0i32 };
            let mut feas = true;
            for &(cg, di_val, _) in &c_info {
                let ei = u_val ^ di_val;
                if ei == 0 {
                    extra -= 1;
                } else if base_map.get(ei).is_some() {
                    // 0 net change for this consumer
                } else {
                    // Check if bypassable in Base
                    let ci_val = dag.vals[n + cg];
                    let mut byp = false;
                    for &ba in &base_wires {
                        if base_map.get(ci_val ^ dag.vals[ba as usize]).is_some() {
                            byp = true;
                            break;
                        }
                    }
                    if !byp {
                        feas = false;
                        break;
                    }
                }
            }
            if !feas || (extra > 0 && !allow_plus1) {
                continue;
            }

            // Construct exact new value pool: swap w -> wp_val!
            let mut pool: Vec<u128> = Vec::with_capacity(g_cnt + 1);
            for gg in 0..g_cnt {
                if gg != g_w {
                    pool.push(dag.vals[n + gg]);
                }
            }
            if wp_in_base.is_none() {
                pool.push(wp_val);
            }

            if let Some(cand) = reconstruct_min_depth_from_pool(n, &pool, mat, hard_cap) {
                let pot = eval_potential(&cand, target_d);
                let g_ok = pot.gates < cur_pot.gates
                    || (pot.gates == cur_pot.gates)
                    || (allow_plus1 && pot.gates == cur_pot.gates + 1 && pot.outs_above < cur_pot.outs_above);
                if g_ok && pot.max_d <= hard_cap {
                    let sig = circuit_sig(&cand);
                    if pot < cur_pot {
                        if best.as_ref().map_or(true, |b| pot < b.0) {
                            best = Some((pot, cand));
                            if pot.gates < cur_pot.gates || pot.max_d < cur_pot.max_d {
                                return best.map(|x| x.1);
                            }
                        }
                    } else if !tabu.contains(&sig) && best.is_none() && rng.usize(2) == 0 {
                        best = Some((pot, cand));
                    }
                }
            }
        }
    }
    best.map(|x| x.1)
}

/// Anti-Repeat Exact PairMap64 Branch-and-Bound Window Resynthesis!
/// Penalizes old helper values so plateau moves ALWAYS discover genuinely NEW non-isomorphic circuits,
/// AND explicitly tightens critical-path depths when pulling depth down!
fn bnb_solve_novel(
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
    old_helpers: &FastMap,
    require_novel: bool,
    used_novel_yet: bool,
    nodes_left: &mut usize,
    rng: &mut Rng,
) -> bool {
    if rem_idx.is_empty() {
        return !require_novel || used_novel_yet;
    }
    if *nodes_left == 0 || rem_idx.len() > budget {
        return false;
    }
    *nodes_left -= 1;

    let mut forced_1gate: Option<(usize, u16, u16, u16)> = None;
    let mut all_1gate = true;
    let mut any_3plus = false;

    for (pos, &ri) in rem_idx.iter().enumerate() {
        let tv = req_vals[ri];
        let td = req_depths[ri];
        if let Some(bw) = base_map.get(tv) {
            if base_depths[bw as usize] <= td {
                solved[ri] = Some(bw as u16);
                let mut nr = rem_idx.to_vec();
                nr.swap_remove(pos);
                let ok = bnb_solve_novel(
                    base_vals,
                    base_depths,
                    base_map,
                    pair_map,
                    added_gates,
                    req_vals,
                    req_depths,
                    solved,
                    &nr,
                    budget,
                    old_helpers,
                    require_novel,
                    used_novel_yet,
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
                any_3plus = true;
            }
        }
    }

    if !all_1gate && rem_idx.len() + 1 > budget {
        return false;
    }
    if any_3plus && rem_idx.len() + 2 > budget {
        return false;
    }

    if let Some((pos, pd, a, b)) = forced_1gate {
        let ri = rem_idx[pos];
        let tv = req_vals[ri];
        let new_id = base_vals.len() as u16;
        let old_len = base_vals.len();
        base_vals.push(tv);
        base_depths.push(pd);
        let mut nbm = base_map.clone();
        nbm.insert(tv, new_id as u32);
        let mut npm = pair_map.clone();
        let max_req_d = req_depths.iter().copied().max().unwrap_or(16);
        for u in 0..old_len {
            let nd = pd.max(base_depths[u]) + 1;
            if nd <= max_req_d {
                let s = tv ^ base_vals[u];
                if s != 0 && nbm.get(s).is_none() {
                    npm.insert_min_depth(s, nd, u as u16, new_id);
                }
            }
        }
        added_gates.push((a, b));
        solved[ri] = Some(new_id);
        let mut nr = rem_idx.to_vec();
        nr.swap_remove(pos);

        let ok = bnb_solve_novel(
            base_vals,
            base_depths,
            &mut nbm,
            &mut npm,
            added_gates,
            req_vals,
            req_depths,
            solved,
            &nr,
            budget - 1,
            old_helpers,
            require_novel,
            used_novel_yet,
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

    let blen = base_vals.len();
    let max_req_d = req_depths.iter().copied().max().unwrap_or(16);
    let mut seen_h = FastMap::with_capacity(512);
    let mut cands: Vec<(i32, bool, u128, u16, u16, u16)> = Vec::new();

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
                    let is_novel = old_helpers.get(h).is_none();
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
                    let novel_bonus = if is_novel { 400 } else { -300 };
                    let sc = direct * 1000 + near2 * 120 - (dh as i32) * 20 + novel_bonus;
                    cands.push((sc, is_novel, h, dh, a, b));
                }
            }
        }
    }

    if cands.is_empty() {
        return false;
    }
    cands.sort_by(|x, y| y.0.cmp(&x.0));
    let bw = if budget <= rem_idx.len() + 1 {
        cands.len().min(14)
    } else {
        cands.len().min(7)
    };
    if bw > 2 && rng.usize(2) == 0 {
        let j = rng.usize(bw.min(4));
        cands.swap(0, j);
    }

    for idx_c in 0..bw {
        let (_, is_novel, h, dh, a, b) = cands[idx_c];
        let new_id = base_vals.len() as u16;
        let old_len = base_vals.len();
        base_vals.push(h);
        base_depths.push(dh);
        let mut nbm = base_map.clone();
        nbm.insert(h, new_id as u32);
        let mut npm = pair_map.clone();
        for u in 0..old_len {
            let nd = dh.max(base_depths[u]) + 1;
            if nd <= max_req_d {
                let s = h ^ base_vals[u];
                if s != 0 && nbm.get(s).is_none() {
                    npm.insert_min_depth(s, nd, u as u16, new_id);
                }
            }
        }
        added_gates.push((a, b));
        let ok = bnb_solve_novel(
            base_vals,
            base_depths,
            &mut nbm,
            &mut npm,
            added_gates,
            req_vals,
            req_depths,
            solved,
            rem_idx,
            budget - 1,
            old_helpers,
            require_novel,
            used_novel_yet || is_novel,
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

fn try_pincer_bnb_window(
    c: &Circuit,
    mat: &Matrix,
    dag: &RichDag,
    rng: &mut Rng,
    hard_cap: usize,
    target_d: usize,
    k_target: usize,
    focus_critical: bool,
    allow_equal: bool,
    allow_plus1: bool,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    if g_cnt < 5 {
        return None;
    }

    let mut removed = vec![false; g_cnt];
    let g0 = if focus_critical && !dag.crit_gates.is_empty() {
        dag.crit_gates[rng.usize(dag.crit_gates.len())]
    } else {
        rng.usize(g_cnt)
    };
    removed[g0] = true;
    let mut rem_count = 1usize;

    // 65% of the time: MFFC + Shared-Hub Cone Excision!
    // Pulling in parents whose consumers are ALL inside `removed` adds 0 boundary outputs and exposes
    // 2..7 internal helper wires, unlocking genuine G -> G-1 collapses!
    if rng.usize(100) < 65 {
        // Optional 2nd root sharing a parent with g0
        if rng.usize(2) == 0 && rem_count < k_target {
            let (pa, pb) = c.gates[g0];
            let mut sibs = Vec::new();
            for &p in &[pa as usize, pb as usize] {
                if p >= n {
                    for &cg in &dag.consumers[p] {
                        if !removed[cg as usize] {
                            sibs.push(cg as usize);
                        }
                    }
                }
            }
            if !sibs.is_empty() {
                let g1 = sibs[rng.usize(sibs.len())];
                removed[g1] = true;
                rem_count += 1;
            }
        }
        let mut tries = 0;
        while rem_count < k_target && tries < 36 {
            tries += 1;
            let mut cands: Vec<(i32, usize)> = Vec::new();
            for g in 0..g_cnt {
                if !removed[g] {
                    continue;
                }
                let (pa, pb) = c.gates[g];
                for &pw in &[pa as usize, pb as usize] {
                    if pw < n {
                        continue;
                    }
                    let pg = pw - n;
                    if removed[pg] {
                        continue;
                    }
                    let in_rem = dag.consumers[pw].iter().filter(|&&cg| removed[cg as usize]).count();
                    let out_rem = dag.consumers[pw].len() - in_rem + if dag.is_target[pw] { 1 } else { 0 };
                    let sc = if out_rem == 0 {
                        1000 + (in_rem as i32) * 100
                    } else if in_rem >= 2 {
                        420 + (in_rem as i32) * 60 - (out_rem as i32) * 80
                    } else {
                        100 - (out_rem as i32) * 50
                    } + if focus_critical && ((dag.depths[pw] as usize) + (dag.dist_to_out[pw] as usize)) > target_d {
                        150
                    } else {
                        0
                    };
                    cands.push((sc, pg));
                }
            }
            if cands.is_empty() {
                for g in 0..g_cnt {
                    if !removed[g] {
                        continue;
                    }
                    for &cg in &dag.consumers[n + g] {
                        if !removed[cg as usize] {
                            cands.push((50, cg as usize));
                        }
                    }
                }
            }
            if cands.is_empty() {
                break;
            }
            cands.sort_by(|a, b| b.0.cmp(&a.0));
            let pick_n = cands.len().min(3);
            let nxt = cands[rng.usize(pick_n)].1;
            if !removed[nxt] {
                removed[nxt] = true;
                rem_count += 1;
            }
        }
    } else {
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
            let nxt = if focus_critical && rng.usize(3) != 0 {
                let mut best_n = neigh[0];
                let mut best_s = 0usize;
                for &nn in &neigh {
                    let s = (dag.depths[n + nn] as usize) + (dag.dist_to_out[n + nn] as usize);
                    if s > best_s {
                        best_s = s;
                        best_n = nn;
                    }
                }
                best_n
            } else {
                neigh[rng.usize(neigh.len())]
            };
            removed[nxt] = true;
            rem_count += 1;
            frontier.push(nxt);
        }
    }

    let mut down = vec![false; total];
    for g in 0..g_cnt {
        let wi = n + g;
        let (a, b) = c.gates[g];
        if removed[g] || down[a as usize] || down[b as usize] {
            down[wi] = true;
        }
    }

    let mut req_vals = Vec::new();
    let mut req_depths = Vec::new();
    let mut req_wires = Vec::new();
    let mut old_helpers = FastMap::with_capacity(rem_count * 2 + 8);
    let mut tightened_any = false;

    for g in 0..g_cnt {
        if !removed[g] {
            continue;
        }
        let wi = n + g;
        let needed = dag.is_target[wi] || dag.consumers[wi].iter().any(|&cg| !removed[cg as usize]);
        if needed {
            req_vals.push(dag.vals[wi]);
            let mut rd = dag.max_allowed[wi];
            let path_len = (dag.depths[wi] as usize) + (dag.dist_to_out[wi] as usize);
            if focus_critical && path_len > target_d {
                let want = (dag.depths[wi] as usize).saturating_sub(1).max(1) as u16;
                if want < rd {
                    rd = want;
                    tightened_any = true;
                }
            }
            req_depths.push(rd);
            req_wires.push(wi as u16);
        } else {
            old_helpers.insert(dag.vals[wi], 1);
        }
    }

    if req_vals.is_empty() || req_vals.len() > 8 {
        return None;
    }

    let mut base_old: Vec<u16> = Vec::with_capacity(total);
    let mut base_vals: Vec<u128> = Vec::with_capacity(total + 16);
    let mut base_depths: Vec<u16> = Vec::with_capacity(total + 16);
    let mut base_map = FastMap::with_capacity(total + 32);

    let max_req_d = req_depths.iter().copied().max().unwrap_or(16);
    let mut all_surv: Vec<usize> = (0..total)
        .filter(|&w| !down[w] && dag.vals[w] != 0 && dag.depths[w] <= max_req_d)
        .collect();

    if all_surv.len() > 190 {
        let mut umask = 0u128;
        for &rv in &req_vals {
            umask |= rv;
        }
        let mut must = vec![false; total];
        for g in 0..g_cnt {
            if removed[g] {
                let (pa, pb) = c.gates[g];
                if !down[pa as usize] { must[pa as usize] = true; }
                if !down[pb as usize] { must[pb as usize] = true; }
            }
        }
        all_surv.sort_by_key(|&w| {
            (if must[w] { 0 } else { 1 }, std::cmp::Reverse((dag.vals[w] & umask).count_ones()), dag.depths[w])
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

    // Try budgets in priority order: (rem_count - 1, no novelty req) -> (rem_count, novelty req unless tightened) -> (rem_count + 1 if allow_plus1 & tightened)
    let mut plans: Vec<(usize, bool)> = Vec::new();
    if rem_count > 1 && req_vals.len() <= rem_count - 1 {
        plans.push((rem_count - 1, false));
    }
    if allow_equal && req_vals.len() <= rem_count {
        plans.push((rem_count, !tightened_any));
    }
    if allow_plus1 && req_vals.len() <= rem_count + 1 {
        plans.push((rem_count + 1, !tightened_any));
    }

    for (b_lim, req_nov) in plans {
        let mut bv = base_vals.clone();
        let mut bd = base_depths.clone();
        let mut bm = base_map.clone();
        let mut pm = pair_map.clone();
        let mut added: Vec<(u16, u16)> = Vec::with_capacity(b_lim);
        let mut solved: Vec<Option<u16>> = vec![None; req_vals.len()];
        let rem_idx: Vec<usize> = (0..req_vals.len()).collect();
        let mut nodes_left = 140usize;

        if bnb_solve_novel(
            &mut bv,
            &mut bd,
            &mut bm,
            &mut pm,
            &mut added,
            &req_vals,
            &req_depths,
            &mut solved,
            &rem_idx,
            b_lim,
            &old_helpers,
            req_nov,
            false,
            &mut nodes_left,
            rng,
        ) {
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
            for (li, &(la, lb)) in added.iter().enumerate() {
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
                if cd <= hard_cap {
                    return Some(cand);
                }
            }
        }
    }
    None
}

/// Comparison key for Pincer:
///   - `pull_mode = true`: prioritize lowering `max_d` (and `outs_above`, `sum_sq_exc`) BEFORE `gates`!
///   - `pull_mode = false` (squeeze): strictly enforce `max_d <= hard_cap`, prioritize lowering `gates` FIRST, then `max_d` / `sum_out_d`!
fn pot_key(p: Potential, pull_mode: bool) -> (usize, usize, usize, u64, usize, usize) {
    if pull_mode {
        (p.max_d, p.outs_above, p.gates, p.sum_sq_exc, p.gates_above, p.sum_out_d)
    } else {
        (p.gates, p.max_d, p.outs_above, p.sum_sq_exc, p.gates_above, p.sum_out_d)
    }
}

struct SharedPincer {
    pareto: BTreeMap<usize, Circuit>,
    best_pot: Potential,
    best_pot_circ: Circuit,
    elite: Vec<Circuit>,
    pull_mode: bool,
    hard_cap: usize,
}

impl SharedPincer {
    fn register(
        &mut self,
        c: Circuit,
        mat: &Matrix,
        target_d: usize,
        out_path: &Path,
        t0: Instant,
        moves: u64,
        tag: &str,
    ) -> bool {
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
                "[PINCER-RECORD t={:.2}s moves={} {}] NEW {}@{}",
                t0.elapsed().as_secs_f64(),
                moves,
                tag,
                g,
                d
            );
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("best");
            let pf = out_path.with_file_name(format!("{}_xor{}_d{}.slp", stem, g, d));
            let _ = save_slp(&c, &pf, &format!("Pincer {}@{} via {}", g, d, tag));
        }

        // Only update `best_pot` if circuit respects `hard_cap`!
        if d <= self.hard_cap {
            let pot = eval_potential(&c, target_d);
            if pot_key(pot, self.pull_mode) < pot_key(self.best_pot, self.pull_mode) {
                let old = self.best_pot;
                self.best_pot = pot;
                self.best_pot_circ = c.clone();
                if pot.outs_above < old.outs_above || pot.max_d < old.max_d || pot.gates < old.gates {
                    println!(
                        "[PINCER-GRAD t={:.2}s moves={} {}] {}@{} outs>{}={} gates>{}={} sumD={}",
                        t0.elapsed().as_secs_f64(),
                        moves,
                        tag,
                        pot.gates,
                        pot.max_d,
                        target_d,
                        pot.outs_above,
                        target_d,
                        pot.gates_above,
                        pot.sum_out_d
                    );
                }
                let _ = save_slp(&c, out_path, &format!("Pincer best {}@{} td={}", g, d, target_d));
                improved = true;
            }
        }
        if improved && d <= self.hard_cap {
            self.elite.push(c);
            if self.elite.len() > 24 {
                self.elite.remove(0);
            }
        }
        improved
    }
}

pub fn run_parallel_pincer(
    mat: Arc<Matrix>,
    initial_pool: Vec<Circuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    target_d: usize,
    hard_cap: usize,
    kmax: usize,
    allow_dual: bool,
    pull_mode: bool,
) {
    let t0 = Instant::now();
    let total_moves = Arc::new(AtomicU64::new(0));
    let novel_accepts = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let mat_t = if allow_dual && mat.rows == mat.cols {
        Some(Arc::new(transpose_matrix(&mat)))
    } else {
        None
    };

    let first = initial_pool[0].compact(&mat).reparent_min_depth(&mat);
    let first_pot = eval_potential(&first, target_d);
    let shared = Arc::new(Mutex::new(SharedPincer {
        pareto: BTreeMap::new(),
        best_pot: first_pot,
        best_pot_circ: first.clone(),
        elite: vec![first],
        pull_mode,
        hard_cap,
    }));

    {
        let mut s = shared.lock().unwrap();
        for c in &initial_pool {
            let cr = c.compact(&mat).reparent_min_depth(&mat);
            s.register(cr.clone(), &mat, target_d, out_path, t0, 0, "seed");
            if let Some(mt) = &mat_t {
                let cd1 = cr.dualize_square(&mat).compact(mt).reparent_min_depth(mt);
                if cd1.verify(mt).is_ok() {
                    let cd2 = cd1.dualize_square(mt).compact(&mat).reparent_min_depth(&mat);
                    if cd2.verify(&mat).is_ok() {
                        s.register(cd2, &mat, target_d, out_path, t0, 0, "dual-seed");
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
        let acc_c = Arc::clone(&novel_accepts);
        let out_c = Arc::clone(&out_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0x55AA_33CC_77EE_1199u64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            // 25% of threads run in dual space M^T
            let is_dual = mat_tc.is_some() && (tid % 4 == 3);
            let work_mat: &Matrix = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };
            // Half of threads focus tightly on Depth Pull (critical subgraph), half on Gate Squeeze (+1/-1 tunneling)!
            let pull_role = tid % 2 == 0;

            let adopt = |rng: &mut Rng| -> Circuit {
                let s = shared_c.lock().unwrap();
                let c0 = if !s.elite.is_empty() && rng.usize(3) == 0 {
                    s.elite[rng.usize(s.elite.len())].clone()
                } else {
                    s.best_pot_circ.clone()
                };
                if is_dual {
                    c0.dualize_square(&mat_c).compact(work_mat).reparent_min_depth(work_mat)
                } else {
                    c0
                }
            };

            let mut cur = adopt(&mut rng);
            let mut cur_pot = eval_potential(&cur, target_d);
            let mut best_local = cur_pot;
            let mut tabu: HashSet<u64> = HashSet::with_capacity(1024);
            tabu.insert(circuit_sig(&cur));
            let mut stale = 0usize;
            let mut local_moves = 0u64;

            while !stop_c.load(Ordering::Relaxed) {
                local_moves += 1;
                if local_moves % 64 == 0 {
                    moves_c.fetch_add(64, Ordering::Relaxed);
                }

                let eff_cap = hard_cap;
                let dag = build_rich_dag(&cur, eff_cap, target_d);
                let in_kick = stale > 100 && (stale % 140) < 35 && cur_pot.gates <= best_local.gates + 1;
                let mv = rng.usize(12);

                let cand_opt: Option<(&str, Circuit)> = if mv <= 2 {
                    // Direct Associative Depth Rebalancing on Critical Path!
                    try_assoc_rebalance(&cur, work_mat, &dag, &mut rng, eff_cap, target_d, &tabu)
                        .map(|c| ("assoc", c))
                } else if mv <= 6 {
                    // Critical Multi-Fanout Gauge Shift!
                    try_critical_gauge_shift(&cur, work_mat, &dag, &mut rng, eff_cap, target_d, &tabu, in_kick)
                        .map(|c| ("gauge", c))
                } else if mv <= 10 {
                    // Anti-Repeat Exact PairMap64 BnB Window Resynthesis!
                    let k = 3 + rng.usize(kmax.saturating_sub(2).max(1));
                    let foc = pull_role || rng.usize(2) == 0;
                    try_pincer_bnb_window(
                        &cur,
                        work_mat,
                        &dag,
                        &mut rng,
                        eff_cap,
                        target_d,
                        k,
                        foc,
                        true,
                        in_kick,
                    )
                    .map(|c| ("bnb", c))
                } else if mat_tc.is_some() {
                    // Dual Bounce!
                    let other: &Matrix = if is_dual { &mat_c } else { mat_tc.as_ref().unwrap() };
                    let cd1 = cur.dualize_square(work_mat).compact(other).reparent_min_depth(other);
                    if cd1.verify(other).is_ok() {
                        let cd2 = cd1.dualize_square(other).compact(work_mat).reparent_min_depth(work_mat);
                        if cd2.verify(work_mat).is_ok() {
                            Some(("dual", cd2))
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                };

                if let Some((tag, cand)) = cand_opt {
                    let pot = eval_potential(&cand, target_d);
                    let sig = circuit_sig(&cand);
                    let is_new_sig = !tabu.contains(&sig);

                    let accept = if pull_mode {
                        pot.max_d <= hard_cap
                            && (pot_key(pot, true) < pot_key(cur_pot, true)
                                || (is_new_sig
                                    && pot.gates <= best_local.gates
                                    && pot.max_d <= cur_pot.max_d
                                    && pot.outs_above <= cur_pot.outs_above + 1)
                                || (in_kick
                                    && is_new_sig
                                    && pot.gates <= best_local.gates + 1
                                    && (pot.max_d < cur_pot.max_d || pot.outs_above < cur_pot.outs_above)))
                    } else {
                        // SQUEEZE MODE: strictly enforce `max_d <= hard_cap`, allow +1 gate tunnel during kick!
                        pot.max_d <= hard_cap
                            && (pot_key(pot, false) < pot_key(cur_pot, false)
                                || (is_new_sig && pot.gates <= cur_pot.gates)
                                || (in_kick && is_new_sig && pot.gates <= best_local.gates + 1))
                    };

                    if accept {
                        if is_new_sig {
                            tabu.insert(sig);
                            if tabu.len() > 4096 {
                                tabu.clear();
                                tabu.insert(sig);
                            }
                            acc_c.fetch_add(1, Ordering::Relaxed);
                        }
                        let improved_best = pot_key(pot, pull_mode) < pot_key(best_local, pull_mode);
                        cur = cand;
                        cur_pot = pot;
                        if improved_best || pot.gates < best_local.gates || pot.max_d < best_local.max_d {
                            if improved_best {
                                best_local = pot;
                                stale = 0;
                            }
                            let primal = if is_dual {
                                cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                            } else {
                                cur.clone()
                            };
                            let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 64);
                            shared_c
                                .lock()
                                .unwrap()
                                .register(primal, &mat_c, target_d, &out_c, t0, tot, tag);
                        } else {
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                } else {
                    stale += 1;
                }

                if stale >= 400 {
                    stale = 0;
                    cur = adopt(&mut rng);
                    cur_pot = eval_potential(&cur, target_d);
                    best_local = cur_pot;
                    tabu.clear();
                    tabu.insert(circuit_sig(&cur));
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
        "=== PINCER DONE ({:.2}s, {} moves, {} novel_accepts) ===",
        t0.elapsed().as_secs_f64(),
        total_moves.load(Ordering::Relaxed),
        novel_accepts.load(Ordering::Relaxed)
    );
    println!("Best potential: {:?}", s.best_pot);
    println!("Pareto frontier:");
    for (&d, pc) in &s.pareto {
        println!("  {}@{}", pc.gates.len(), d);
    }
}
