use crate::circuit::{save_slp, transpose_matrix, Circuit, FastMap, Matrix};
use crate::constructive::Rng;
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

/// Fast exact level-by-level closure over a set of distinct nonzero wire values `pool`.
/// Returns `(reached_vals, reached_depths, reached_parents, stranded_vals)` where:
///   - `reached_vals[0..n_in]` are standard inputs `1<<i` at depth 0
///   - `reached_vals[n_in..]` are values from `pool` placed at their EXACT GLOBAL MINIMUM DEPTH!
///   - `stranded_vals` are values from `pool` NOT reachable within `max_depth`.
#[derive(Clone)]
struct ClosureResult {
    vals: Vec<u128>,
    depths: Vec<u16>,
    parents: Vec<(u16, u16)>, // length = vals.len() - n_in
    map: FastMap,
    stranded: Vec<u128>,
    max_target_depth: usize,
    all_targets_reached: bool,
    sum_target_depth: usize,
    excess_depth: u64,
}

fn run_closure(
    n_in: usize,
    pool: &[u128],
    targets: &[u128],
    max_depth: usize,
    pull_target_d: usize,
) -> ClosureResult {
    let cap = n_in + pool.len() + 32;
    let mut vals = Vec::with_capacity(cap);
    let mut depths = Vec::with_capacity(cap);
    let mut parents = Vec::with_capacity(pool.len() + 8);
    let mut map = FastMap::with_capacity(cap);

    for i in 0..n_in {
        let v = 1u128 << i;
        vals.push(v);
        depths.push(0);
        map.insert(v, i as u32);
    }

    let mut rem: Vec<u128> = Vec::with_capacity(pool.len());
    for &v in pool {
        if v != 0 && map.get(v).is_none() {
            rem.push(v);
        }
    }

    let mut level_start = 0usize;
    let mut level_end = n_in;
    let mut cur_level = 0usize;

    while !rem.is_empty() && cur_level < max_depth {
        cur_level += 1;
        let mut placed: Vec<(u128, u16, u16)> = Vec::new();
        let mut next_rem: Vec<u128> = Vec::with_capacity(rem.len());

        for &v in &rem {
            let mut found = None;
            // At least one parent must be in [level_start..level_end) to achieve depth == cur_level
            for idx_a in level_start..level_end {
                let need = v ^ unsafe { *vals.get_unchecked(idx_a) };
                if let Some(idx_b) = map.get(need) {
                    let a = idx_a as u16;
                    let b = idx_b as u16;
                    if a != b {
                        found = Some(if a < b { (a, b) } else { (b, a) });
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
        level_start = vals.len();
        for (v, a, b) in placed {
            if map.get(v).is_none() {
                let wid = vals.len() as u32;
                vals.push(v);
                depths.push(cur_level as u16);
                parents.push((a, b));
                map.insert(v, wid);
            }
        }
        level_end = vals.len();
        rem = next_rem;
    }

    let mut max_td = 0usize;
    let mut sum_td = 0usize;
    let mut exc = 0u64;
    let mut all_ok = true;
    for &t in targets {
        if let Some(wid) = map.get(t) {
            let d = depths[wid as usize] as usize;
            max_td = max_td.max(d);
            sum_td += d;
            if d > pull_target_d {
                let e = (d - pull_target_d) as u64;
                exc += e * e * 1000;
            }
        } else {
            all_ok = false;
            exc += 1_000_000;
        }
    }

    ClosureResult {
        vals,
        depths,
        parents,
        map,
        stranded: rem,
        max_target_depth: max_td,
        all_targets_reached: all_ok,
        sum_target_depth: sum_td,
        excess_depth: exc,
    }
}

/// Incremental closure after adding ONE new wire `h = a ^ b` (at depth `dh`) to an existing `ClosureResult`!
/// Blazingly fast: only scans stranded values `base.stranded`!
/// Returns `Some(Circuit)` if all targets are reached within `max_depth`!
fn try_extend_one_bridge(
    n_in: usize,
    base: &ClosureResult,
    h: u128,
    ha: u16,
    hb: u16,
    dh: u16,
    mat: &Matrix,
    max_depth: usize,
) -> Option<(Circuit, usize, usize, usize)> {
    if (dh as usize) > max_depth || h == 0 || base.map.get(h).is_some() {
        return None;
    }

    // Quick pre-filter: does `h` immediately unlock at least ONE stranded value at depth <= max_depth?
    let mut unlocks_any = false;
    for &sv in &base.stranded {
        if let Some(w) = base.map.get(sv ^ h) {
            if (base.depths[w as usize].max(dh) as usize) + 1 <= max_depth {
                unlocks_any = true;
                break;
            }
        }
    }
    if !unlocks_any {
        // Unless `h` itself is a stranded target!
        if !base.stranded.contains(&h) {
            return None;
        }
    }

    // Build augmented value pool = reached_internal_vals + h + stranded
    // Wait: we can do a super-fast direct cascade on `base.stranded` without rebuilding from level 0!
    // Every wire in `base.vals` is ALREADY at its minimum depth; adding `h` at depth `dh` can only
    // newly reach stranded values (or lower depths — we do a full exact reparent ONLY if all targets succeed!).
    let mut vals = base.vals.clone();
    let mut depths = base.depths.clone();
    let mut parents = base.parents.clone();
    let mut map = base.map.clone();

    let h_wid = vals.len() as u32;
    vals.push(h);
    depths.push(dh);
    parents.push((ha, hb));
    map.insert(h, h_wid);

    let mut rem: Vec<u128> = base.stranded.iter().copied().filter(|&v| v != h).collect();
    let mut frontier_start = h_wid as usize;

    while !rem.is_empty() {
        let frontier_end = vals.len();
        if frontier_start >= frontier_end {
            break;
        }
        let mut placed: Vec<(u128, u16, u16, u16)> = Vec::new();
        let mut next_rem: Vec<u128> = Vec::with_capacity(rem.len());

        for &sv in &rem {
            let mut best: Option<(u16, u16, u16)> = None;
            for idx_a in frontier_start..frontier_end {
                let da = depths[idx_a];
                if (da as usize) >= max_depth {
                    continue;
                }
                let need = sv ^ vals[idx_a];
                if let Some(idx_b) = map.get(need) {
                    let b = idx_b as usize;
                    if b != idx_a {
                        let nd = da.max(depths[b]) + 1;
                        if (nd as usize) <= max_depth {
                            if best.map_or(true, |bp| nd < bp.2) {
                                let a = idx_a as u16;
                                let b16 = b as u16;
                                best = Some((a.min(b16), a.max(b16), nd));
                            }
                        }
                    }
                }
            }
            if let Some((a, b, nd)) = best {
                placed.push((sv, a, b, nd));
            } else {
                next_rem.push(sv);
            }
        }
        if placed.is_empty() {
            break;
        }
        frontier_start = vals.len();
        for (sv, a, b, nd) in placed {
            if map.get(sv).is_none() {
                let wid = vals.len() as u32;
                vals.push(sv);
                depths.push(nd);
                parents.push((a, b));
                map.insert(sv, wid);
            }
        }
        rem = next_rem;
    }

    // Check if ALL targets are now present in `map`!
    let mut outputs = Vec::with_capacity(mat.rows);
    for &t in &mat.rows_bits {
        if let Some(w) = map.get(t) {
            outputs.push(w as u16);
        } else {
            return None;
        }
    }

    let c = Circuit {
        n_in,
        gates: parents,
        outputs,
    }
    .compact(mat)
    .reparent_min_depth(mat);

    let (g, d) = c.verify(mat).ok()?;
    if d > max_depth {
        return None;
    }
    let (_, ds) = c.eval_values_and_depths();
    let sum_d: usize = c.outputs.iter().map(|&o| ds[o as usize] as usize).sum();
    Some((c, g, d, sum_d))
}

/// Find ALL 1-gate reachable bridges `h = a ^ b` (from `base`) that unlock at least one stranded value `sv in base.stranded`!
/// Uses exact reverse meet-in-the-middle: `h = sv ^ w` (`w in base`) and check if `h = a ^ b` in `base`!
/// Wait: we ALSO prioritize bridges `h` that unlock >= 2 stranded values simultaneously!
fn find_candidate_bridges(
    base: &ClosureResult,
    max_depth: usize,
    forbidden_h: &[u128],
    rng: &mut Rng,
    max_bridges: usize,
) -> Vec<(u128, u16, u16, u16, usize)> {
    // Returns Vec<(h, a, b, dh, hit_count)>
    let blen = base.vals.len();
    if base.stranded.is_empty() || blen < 2 {
        return Vec::new();
    }

    // Preserve topological ROOTS at the front of `base.stranded`! (Roots unlock entire downstream cones!)
    let mut sv_list: Vec<u128> = Vec::with_capacity(8);
    let take_roots = base.stranded.len().min(6);
    sv_list.extend_from_slice(&base.stranded[..take_roots]);
    if base.stranded.len() > 6 {
        let extra = base.stranded.len() - 6;
        sv_list.push(base.stranded[6 + rng.usize(extra)]);
        if extra > 1 {
            sv_list.push(base.stranded[6 + rng.usize(extra)]);
        }
    }

    let mut seen_h = FastMap::with_capacity(2048);
    let mut out: Vec<(u128, u16, u16, u16, usize)> = Vec::new();

    // Strategy A: Exact common-pivot bridges unlocking >= 2 stranded nodes!
    if sv_list.len() >= 2 {
        for ii in 0..sv_list.len() {
            for jj in (ii + 1)..sv_list.len() {
                let delta = sv_list[ii] ^ sv_list[jj];
                for u in 0..blen {
                    if (base.depths[u] as usize) >= max_depth {
                        continue;
                    }
                    let vu = unsafe { *base.vals.get_unchecked(u) };
                    if let Some(v_u32) = base.map.get(vu ^ delta) {
                        let v = v_u32 as usize;
                        if (base.depths[v] as usize) >= max_depth {
                            continue;
                        }
                        let h = sv_list[ii] ^ vu;
                        if h == 0 || base.map.get(h).is_some() || seen_h.get(h).is_some() {
                            continue;
                        }
                        if forbidden_h.contains(&h) {
                            continue;
                        }
                        seen_h.insert(h, 1);
                        // Check if h = a ^ b in base with dh < max_depth!
                        if let Some((a, b, dh)) = find_1gate_rep(base, h, max_depth.saturating_sub(1)) {
                            let mut hits = 0usize;
                            for &sv in &base.stranded {
                                if let Some(w_u32) = base.map.get(sv ^ h) {
                                    if (base.depths[w_u32 as usize].max(dh) as usize) + 1 <= max_depth {
                                        hits += 1;
                                    }
                                }
                            }
                            if hits >= 2 {
                                out.push((h, a, b, dh, hits));
                                if out.len() >= max_bridges * 2 {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Strategy B: Single-stranded-node bridges `h = sv ^ w` (can STILL cascade to unlock ALL of stranded!)
    if out.len() < max_bridges {
        // Pick 1..2 stranded values and scan w in base
        let pick_n = sv_list.len().min(2);
        let step = if blen > 250 { 3 } else if blen > 140 { 2 } else { 1 };
        for s_idx in 0..pick_n {
            let sv = sv_list[s_idx];
            // Also check if sv itself is 2-gate reachable? That's literally h = sv ^ w where h = a ^ b!
            let mut w = rng.usize(step);
            while w < blen {
                if (base.depths[w] as usize) < max_depth {
                    let h = sv ^ unsafe { *base.vals.get_unchecked(w) };
                    if h != 0 && base.map.get(h).is_none() && seen_h.get(h).is_none() && !forbidden_h.contains(&h) {
                        seen_h.insert(h, 1);
                        if let Some((a, b, dh)) = find_1gate_rep(base, h, max_depth.saturating_sub(1)) {
                            out.push((h, a, b, dh, 1));
                            if out.len() >= max_bridges * 2 {
                                break;
                            }
                        }
                    }
                }
                w += step;
            }
        }
    }

    // Sort by (hit_count DESC, depth ASC)
    out.sort_by(|x, y| y.4.cmp(&x.4).then_with(|| x.3.cmp(&y.3)));
    out.truncate(max_bridges);
    out
}

#[inline]
fn find_1gate_rep(base: &ClosureResult, h: u128, max_d: usize) -> Option<(u16, u16, u16)> {
    let blen = base.vals.len();
    let mut best: Option<(u16, u16, u16)> = None;
    for a in 0..blen {
        let da = unsafe { *base.depths.get_unchecked(a) };
        if (da as usize) >= max_d {
            continue;
        }
        let need = h ^ unsafe { *base.vals.get_unchecked(a) };
        if let Some(b_u32) = base.map.get(need) {
            let b = b_u32 as usize;
            if a < b {
                let dh = da.max(unsafe { *base.depths.get_unchecked(b) }) + 1;
                if (dh as usize) <= max_d {
                    if best.map_or(true, |bp| dh < bp.2) {
                        best = Some((a as u16, b as u16, dh));
                        if dh <= 1 {
                            return best;
                        }
                    }
                }
            }
        }
    }
    best
}

/// Extract distinct helper values (non-input, non-target internal wires) from a circuit.
fn extract_pool_and_helpers(c: &Circuit, mat: &Matrix) -> (Vec<u128>, Vec<u128>) {
    let (vals, _) = c.eval_values_and_depths();
    let mut target_map = FastMap::with_capacity(mat.rows * 2 + 16);
    for &t in &mat.rows_bits {
        if t != 0 {
            target_map.insert(t, 1);
        }
    }
    let mut pool = Vec::with_capacity(c.gates.len());
    let mut helpers = Vec::with_capacity(c.gates.len());
    let mut seen = FastMap::with_capacity(c.n_in + c.gates.len() + 16);
    for i in 0..c.n_in {
        seen.insert(1u128 << i, 1);
    }
    for g in 0..c.gates.len() {
        let v = vals[c.n_in + g];
        if v != 0 && seen.get(v).is_none() {
            seen.insert(v, 1);
            pool.push(v);
            if target_map.get(v).is_none() {
                helpers.push(v);
            }
        }
    }
    (pool, helpers)
}

/// Exact Exhaustive 1->0 and 2->1 Value-Set Collapse Sweep!
/// Checks EVERY single helper removal (1->0) and sampled/exhaustive pairs of helper removals (2->1)!
fn exhaustive_collapse_sweep(mut c: Circuit, mat: &Matrix, max_depth: usize, rng: &mut Rng, max_pairs: usize) -> Circuit {
    loop {
        let mut improved = false;
        let (pool, helpers) = extract_pool_and_helpers(&c, mat);
        let g_cur = c.gates.len();

        // 1. Exhaustive 1->0 helper drop (with FULL topological re-ordering!)
        for &h in &helpers {
            let sub: Vec<u128> = pool.iter().copied().filter(|&v| v != h).collect();
            let cl = run_closure(c.n_in, &sub, &mat.rows_bits, max_depth, max_depth);
            if cl.all_targets_reached {
                let mut outputs = Vec::with_capacity(mat.rows);
                for &t in &mat.rows_bits {
                    outputs.push(cl.map.get(t).unwrap() as u16);
                }
                let cand = Circuit {
                    n_in: c.n_in,
                    gates: cl.parents,
                    outputs,
                }
                .compact(mat)
                .reparent_min_depth(mat);
                if let Ok((ng, nd)) = cand.verify(mat) {
                    if ng < g_cur && nd <= max_depth {
                        c = cand;
                        improved = true;
                        break;
                    }
                }
            }
        }
        if improved {
            continue;
        }

        // 2. Pair excision 2->1 collapse!
        let nh = helpers.len();
        if nh < 2 {
            break;
        }
        let total_pairs = nh * (nh - 1) / 2;
        let check_all = total_pairs <= max_pairs;
        let mut checked = 0usize;

        'pair_outer: for i in 0..nh {
            for j in (i + 1)..nh {
                let (h1, h2) = if check_all {
                    (helpers[i], helpers[j])
                } else {
                    let a = rng.usize(nh);
                    let mut b = rng.usize(nh - 1);
                    if b >= a {
                        b += 1;
                    }
                    (helpers[a], helpers[b])
                };
                checked += 1;
                if checked > max_pairs {
                    break 'pair_outer;
                }
                let sub: Vec<u128> = pool.iter().copied().filter(|&v| v != h1 && v != h2).collect();
                let cl = run_closure(c.n_in, &sub, &mat.rows_bits, max_depth, max_depth);
                if cl.all_targets_reached {
                    // Instant 2->0 collapse!!
                    let mut outputs = Vec::with_capacity(mat.rows);
                    for &t in &mat.rows_bits {
                        outputs.push(cl.map.get(t).unwrap() as u16);
                    }
                    let cand = Circuit {
                        n_in: c.n_in,
                        gates: cl.parents,
                        outputs,
                    }
                    .compact(mat)
                    .reparent_min_depth(mat);
                    if let Ok((ng, nd)) = cand.verify(mat) {
                        if ng < g_cur && nd <= max_depth {
                            c = cand;
                            improved = true;
                            break 'pair_outer;
                        }
                    }
                } else if cl.stranded.len() <= 20 {
                    let bridges = find_candidate_bridges(&cl, max_depth, &[h1, h2], rng, 12);
                    for (h, a, b, dh, _) in bridges {
                        if let Some((cand, ng, nd, _)) = try_extend_one_bridge(c.n_in, &cl, h, a, b, dh, mat, max_depth) {
                            if ng < g_cur && nd <= max_depth {
                                c = cand;
                                improved = true;
                                break 'pair_outer;
                            }
                        }
                    }
                }
            }
        }
        if !improved {
            break;
        }
    }
    c
}

struct SharedPareto {
    pareto: BTreeMap<usize, Circuit>, // depth -> best circuit strictly at depth <= D (stored at exact depth D)
    best_under_cap: Option<(usize, usize, Circuit)>,
    archive_by_depth: BTreeMap<usize, Vec<Circuit>>,
}

impl SharedPareto {
    fn register(&mut self, c: Circuit, mat: &Matrix, depth_cap: usize, out_path: &Path, t0: Instant, moves: u64) -> bool {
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
                "[VSET-PARETO t={:.2}s moves={}] NEW {}@{} (cap={})",
                t0.elapsed().as_secs_f64(),
                moves,
                g,
                d,
                depth_cap
            );
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("best");
            let pareto_file = out_path.with_file_name(format!("{}_xor{}_d{}.slp", stem, g, d));
            let _ = save_slp(&c, &pareto_file, &format!("VSet Pareto {}@{}", g, d));
        }

        // Store in per-depth archive for diverse restarts
        let bucket = self.archive_by_depth.entry(d).or_default();
        if bucket.is_empty() || g <= bucket[0].gates.len() {
            if !bucket.is_empty() && g < bucket[0].gates.len() {
                bucket.clear();
            }
            if bucket.len() < 12 {
                bucket.push(c.clone());
            }
        }

        if d <= depth_cap {
            let better_cap = match &self.best_under_cap {
                None => true,
                Some((bg, bd, _)) => (g, d) < (*bg, *bd),
            };
            if better_cap {
                self.best_under_cap = Some((g, d, c.clone()));
                let _ = save_slp(&c, out_path, &format!("VSet best cap={} -> {}@{}", depth_cap, g, d));
                improved = true;
            }
        }
        improved
    }

    /// Best known circuit that ALREADY satisfies depth <= cap (critical fix for Bug #1!).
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

    /// Shallowest gate-optimal circuit at depth > cap (for Depth-Pull workers trying to pull depth down into cap!).
    fn best_for_pull_to(&self, target_d: usize) -> Option<Circuit> {
        // Look for the circuit with fewest gates at depth == target_d + 1 or target_d + 2!
        let mut best: Option<(usize, usize, &Circuit)> = None;
        for (&d, pc) in &self.pareto {
            if d > target_d && d <= target_d + 3 {
                let g = pc.gates.len();
                if best.map_or(true, |(bg, bd, _)| (g, d) < (bg, bd)) {
                    best = Some((g, d, pc));
                }
            }
        }
        best.map(|x| x.2.clone())
    }
}

/// Build DAG-adjacent neighbor list among `helpers`: two helpers are adjacent if one is a parent/child
/// of the other OR they share a common parent or common consumer in `cur`!
fn build_helper_adj(c: &Circuit, helpers: &[u128]) -> Vec<Vec<usize>> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    let mut vals = vec![0u128; total];
    for i in 0..n {
        vals[i] = 1u128 << i;
    }
    let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); total];
    for (gi, &(a, b)) in c.gates.iter().enumerate() {
        vals[n + gi] = vals[a as usize] ^ vals[b as usize];
        consumers[a as usize].push(n + gi);
        consumers[b as usize].push(n + gi);
    }
    let mut h_map = FastMap::with_capacity(helpers.len() * 2 + 16);
    for (hi, &hv) in helpers.iter().enumerate() {
        h_map.insert(hv, hi as u32);
    }
    let mut wire_to_h = vec![usize::MAX; total];
    for w in n..total {
        if let Some(hi) = h_map.get(vals[w]) {
            wire_to_h[w] = hi as usize;
        }
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); helpers.len()];
    for w in n..total {
        let hi = wire_to_h[w];
        if hi == usize::MAX {
            continue;
        }
        let (pa, pb) = c.gates[w - n];
        let mut add_nb = |ow: usize| {
            let hj = wire_to_h[ow];
            if hj != usize::MAX && hj != hi && !adj[hi].contains(&hj) {
                adj[hi].push(hj);
            }
        };
        // Direct parents & siblings sharing a parent
        for &p in &[pa as usize, pb as usize] {
            add_nb(p);
            for &sib in &consumers[p] {
                add_nb(sib);
            }
        }
        // Direct children & co-parents sharing a child
        for &ch in &consumers[w] {
            add_nb(ch);
            if ch >= n {
                let (ca, cb) = c.gates[ch - n];
                add_nb(ca as usize);
                add_nb(cb as usize);
            }
        }
    }
    adj
}

fn pick_adj_pair(helpers_len: usize, adj: &[Vec<usize>], rng: &mut Rng) -> (usize, usize) {
    let i1 = rng.usize(helpers_len);
    if !adj[i1].is_empty() && rng.usize(100) < 85 {
        let i2 = adj[i1][rng.usize(adj[i1].len())];
        return (i1, i2);
    }
    let mut i2 = rng.usize(helpers_len - 1);
    if i2 >= i1 {
        i2 += 1;
    }
    (i1, i2)
}

fn pick_adj_triple(helpers_len: usize, adj: &[Vec<usize>], rng: &mut Rng) -> (usize, usize, usize) {
    let (i1, i2) = pick_adj_pair(helpers_len, adj, rng);
    if rng.usize(100) < 85 {
        let mut cands: Vec<usize> = Vec::with_capacity(adj[i1].len() + adj[i2].len());
        for &x in &adj[i1] {
            if x != i2 {
                cands.push(x);
            }
        }
        for &x in &adj[i2] {
            if x != i1 && !cands.contains(&x) {
                cands.push(x);
            }
        }
        if !cands.is_empty() {
            let i3 = cands[rng.usize(cands.len())];
            return (i1, i2, i3);
        }
    }
    let mut i3 = rng.usize(helpers_len - 2);
    let (lo, hi) = if i1 < i2 { (i1, i2) } else { (i2, i1) };
    if i3 >= lo {
        i3 += 1;
    }
    if i3 >= hi {
        i3 += 1;
    }
    (i1, i2, i3)
}

pub fn run_parallel_vset(
    mat: Arc<Matrix>,
    initial_pool: Vec<Circuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    max_depth: usize,
    min_depth: usize,
    allow_dual: bool,
) {
    let t0 = Instant::now();
    let total_moves = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let mat_t = if allow_dual && mat.rows == mat.cols {
        Some(Arc::new(transpose_matrix(&mat)))
    } else {
        None
    };

    let shared = Arc::new(Mutex::new(SharedPareto {
        pareto: BTreeMap::new(),
        best_under_cap: None,
        archive_by_depth: BTreeMap::new(),
    }));

    {
        let mut s = shared.lock().unwrap();
        let mut rng0 = Rng(0xCAFEBABE12345678);
        for c in &initial_pool {
            let cr = c.compact(&mat).reparent_min_depth(&mat);
            let d = cr.max_output_depth();
            s.register(cr.clone(), &mat, max_depth, out_path, t0, 0);
            // Immediate fast 1->0 + 2->1 collapse check on each seed!
            let cs = exhaustive_collapse_sweep(cr.clone(), &mat, d, &mut rng0, 300);
            s.register(cs, &mat, max_depth, out_path, t0, 0);
            // Also try immediate dualization!
            if let Some(mt) = &mat_t {
                let cd1 = cr.dualize_square(&mat).compact(mt).reparent_min_depth(mt);
                if cd1.verify(mt).is_ok() {
                    let cd2 = cd1.dualize_square(mt).compact(&mat).reparent_min_depth(&mat);
                    if cd2.verify(&mat).is_ok() {
                        s.register(cd2, &mat, max_depth, out_path, t0, 0);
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
        let out_c = Arc::clone(&out_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0x9876_5432_10FE_DCBAu64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            // Assign each thread a specialized depth cap across [min_depth ..= max_depth]!
            let span = max_depth.saturating_sub(min_depth) + 1;
            let my_cap = min_depth + (tid % span);
            // Alternate worker roles:
            //   - role 0 (50%): Gate-Squeeze at exact cap `my_cap` (plateau 1->1 + 2->1 collapse + +1 kick + 2->1!)
            //   - role 1 (25%): Depth-Pull into `my_cap` (starts from best circuit at depth my_cap+1..+2 and pulls depth down!)
            //   - role 2 (25%): Dual-Space Gate-Squeeze in M^T space (maps back to M on every improvement!)
            // When max_depth >= 50 (unbounded global g-XOR hunt!), put 50% Primal / 50% Dual and 0% Pull!
            let is_global = max_depth >= 50 && min_depth >= 20;
            let is_dual = mat_tc.is_some() && (if is_global { tid % 2 == 1 } else { tid % 4 == 3 });
            let is_pull = !is_global && !is_dual && (tid % 4 == 2);
            let work_mat: &Matrix = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };

            let adopt_fn = |rng: &mut Rng| -> (Circuit, usize) {
                let s = shared_c.lock().unwrap();
                let picked = if is_pull {
                    s.best_for_pull_to(my_cap)
                        .or_else(|| s.best_for_cap(my_cap))
                        .or_else(|| s.pareto.values().next().cloned())
                } else {
                    // Occasionally pick diverse circuit from bucket at my_cap
                    let mut c_opt = None;
                    if rng.usize(3) == 0 {
                        if let Some(b) = s.archive_by_depth.get(&my_cap) {
                            if !b.is_empty() {
                                c_opt = Some(b[rng.usize(b.len())].clone());
                            }
                        }
                    }
                    c_opt
                        .or_else(|| s.best_for_cap(my_cap))
                        .or_else(|| s.pareto.values().next().cloned())
                };
                let c0 = picked.expect("non-empty pareto");
                let c1 = if is_dual {
                    c0.dualize_square(&mat_c).compact(work_mat).reparent_min_depth(work_mat)
                } else {
                    c0
                };
                let d1 = c1.max_output_depth();
                (c1, d1)
            };

            let (mut cur, mut cur_d) = adopt_fn(&mut rng);
            let mut cur_g = cur.gates.len();
            let mut best_local_g = cur_g;
            let mut best_local_d = cur_d;
            let mut stale = 0usize;
            let mut local_moves = 0u64;

            while !stop_c.load(Ordering::Relaxed) {
                local_moves += 1;
                if local_moves % 128 == 0 {
                    moves_c.fetch_add(128, Ordering::Relaxed);
                }

                let hard_cap = if is_pull { cur_d.max(my_cap) } else { my_cap.max(cur_d) };
                let (pool, helpers) = extract_pool_and_helpers(&cur, work_mat);
                if helpers.len() < 2 {
                    let (nc, nd) = adopt_fn(&mut rng);
                    cur = nc;
                    cur_d = nd;
                    cur_g = cur.gates.len();
                    continue;
                }
                let h_adj = build_helper_adj(&cur, &helpers);

                // Choose move type:
                //   0..3 (40%): 2-for-1 DAG-Adjacent Pair Collapse (delete 2 adjacent helpers -> bridge with 1!) -> STRICT -1 GATE!
                //   4..6 (30%): 1-for-1 Plateau / Depth-Pull Swap (delete 1 helper -> bridge with DIFFERENT helper!)
                //   7    (10%): +1 Hub Kick -> local-cone 2-for-0 Collapse!
                //   8..9 (20%): 3-for-2 DAG-Adjacent Triple Collapse (delete 3 adjacent helpers -> 2-stage bridge!)
                let mv = rng.usize(10);

                if mv <= 3 {
                    // 2 -> 1 DAG-Adjacent Collapse!
                    let (i1, i2) = pick_adj_pair(helpers.len(), &h_adj, &mut rng);
                    let h1 = helpers[i1];
                    let h2 = helpers[i2];
                    let sub: Vec<u128> = pool.iter().copied().filter(|&v| v != h1 && v != h2).collect();
                    let cl = run_closure(cur.n_in, &sub, &work_mat.rows_bits, hard_cap, my_cap);
                    let mut found_cand: Option<Circuit> = None;

                    if cl.all_targets_reached {
                        let mut outputs = Vec::with_capacity(work_mat.rows);
                        for &t in &work_mat.rows_bits {
                            outputs.push(cl.map.get(t).unwrap() as u16);
                        }
                        let cand = Circuit {
                            n_in: cur.n_in,
                            gates: cl.parents,
                            outputs,
                        }
                        .compact(work_mat)
                        .reparent_min_depth(work_mat);
                        if let Ok((ng, nd)) = cand.verify(work_mat) {
                            if ng < cur_g && nd <= hard_cap {
                                found_cand = Some(cand);
                            }
                        }
                    } else if cl.stranded.len() <= 64 {
                        let bridges = find_candidate_bridges(&cl, hard_cap, &[h1, h2], &mut rng, 12);
                        for (h, a, b, dh, _) in bridges {
                            if let Some((cand, ng, nd, _)) =
                                try_extend_one_bridge(cur.n_in, &cl, h, a, b, dh, work_mat, hard_cap)
                            {
                                if ng < cur_g && nd <= hard_cap {
                                    found_cand = Some(cand);
                                    break;
                                }
                            }
                        }
                    }

                    if let Some(cand) = found_cand {
                        let cand = exhaustive_collapse_sweep(cand, work_mat, hard_cap, &mut rng, 200);
                        cur = cand;
                        cur_g = cur.gates.len();
                        cur_d = cur.max_output_depth();
                        best_local_g = best_local_g.min(cur_g);
                        best_local_d = cur_d;
                        stale = 0;

                        let primal = if is_dual {
                            cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                        } else {
                            cur.clone()
                        };
                        let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 128);
                        shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                    } else {
                        stale += 1;
                    }
                } else if mv <= 6 {
                    // 1 -> 1 Plateau / Depth-Pull Swap!
                    let h1 = helpers[rng.usize(helpers.len())];
                    let sub: Vec<u128> = pool.iter().copied().filter(|&v| v != h1).collect();
                    let cl = run_closure(cur.n_in, &sub, &work_mat.rows_bits, hard_cap, my_cap);

                    if cl.all_targets_reached {
                        // Instant 1 -> 0 drop!!
                        let mut outputs = Vec::with_capacity(work_mat.rows);
                        for &t in &work_mat.rows_bits {
                            outputs.push(cl.map.get(t).unwrap() as u16);
                        }
                        let cand = Circuit {
                            n_in: cur.n_in,
                            gates: cl.parents,
                            outputs,
                        }
                        .compact(work_mat)
                        .reparent_min_depth(work_mat);
                        if let Ok((ng, nd)) = cand.verify(work_mat) {
                            if ng < cur_g && nd <= hard_cap {
                                cur = cand;
                                cur_g = ng;
                                cur_d = nd;
                                stale = 0;
                                let primal = if is_dual {
                                    cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                } else {
                                    cur.clone()
                                };
                                let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 128);
                                shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                            }
                        }
                    } else if cl.stranded.len() <= 64 {
                        // Enumerate candidate replacement helpers h_new != h1!
                        let bridges = find_candidate_bridges(&cl, hard_cap, &[h1], &mut rng, 12);
                        let mut valid_swaps: Vec<(Circuit, usize, usize, usize)> = Vec::new();
                        for (h, a, b, dh, _) in bridges {
                            if let Some(res) = try_extend_one_bridge(cur.n_in, &cl, h, a, b, dh, work_mat, hard_cap) {
                                if res.1 <= cur_g && res.2 <= hard_cap {
                                    valid_swaps.push(res);
                                }
                            }
                        }
                        if !valid_swaps.is_empty() {
                            // Prefer strict gate drop, then strict depth drop, then lower sum_target_depth (in pull mode) or random diverse swap!
                            valid_swaps.sort_by_key(|x| (x.1, x.2, x.3));
                            let pick_idx = if valid_swaps[0].1 < cur_g || valid_swaps[0].2 < cur_d {
                                0
                            } else if is_pull {
                                rng.usize(valid_swaps.len().min(2))
                            } else {
                                rng.usize(valid_swaps.len().min(4))
                            };
                            let (cand, ng, nd, _) = valid_swaps.swap_remove(pick_idx);
                            let strict_better = (ng < cur_g) || (ng == cur_g && nd < cur_d);
                            cur = cand;
                            cur_g = ng;
                            cur_d = nd;
                            if strict_better {
                                stale = 0;
                                let primal = if is_dual {
                                    cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                } else {
                                    cur.clone()
                                };
                                let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 128);
                                shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                            } else {
                                stale += 1;
                            }
                        } else {
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                } else if mv == 7 {
                    // +1 Hub Kick -> DAG-Adjacent 2->0 Collapse Tunnel!
                    let (vals, depths) = cur.eval_values_and_depths();
                    // Pick a helper gate and combine two wires from its 2-hop neighborhood!
                    let g_pick = rng.usize(cur.gates.len());
                    let (pa, pb) = cur.gates[g_pick];
                    let mut local_w = vec![pa as usize, pb as usize, cur.n_in + g_pick];
                    for &pw in &[pa as usize, pb as usize] {
                        if pw >= cur.n_in {
                            let (ga, gb) = cur.gates[pw - cur.n_in];
                            local_w.push(ga as usize);
                            local_w.push(gb as usize);
                        }
                    }
                    let a = local_w[rng.usize(local_w.len())];
                    let b = local_w[rng.usize(local_w.len())];
                    if a != b && (depths[a].max(depths[b]) as usize) + 1 < hard_cap {
                        let h_add = vals[a] ^ vals[b];
                        if h_add != 0 && !pool.contains(&h_add) && (h_add.count_ones() > 1) {
                            let mut aug_pool = pool.clone();
                            aug_pool.push(h_add);
                            let mut best_tunnel: Option<(Circuit, usize, usize)> = None;
                            for _ in 0..8 {
                                let (i1, i2) = pick_adj_pair(helpers.len(), &h_adj, &mut rng);
                                let h1 = helpers[i1];
                                let h2 = helpers[i2];
                                let sub: Vec<u128> = aug_pool.iter().copied().filter(|&v| v != h1 && v != h2).collect();
                                let cl = run_closure(cur.n_in, &sub, &work_mat.rows_bits, hard_cap, my_cap);
                                if cl.all_targets_reached {
                                    let mut outputs = Vec::with_capacity(work_mat.rows);
                                    for &t in &work_mat.rows_bits {
                                        outputs.push(cl.map.get(t).unwrap() as u16);
                                    }
                                    let cand = Circuit {
                                        n_in: cur.n_in,
                                        gates: cl.parents,
                                        outputs,
                                    }
                                    .compact(work_mat)
                                    .reparent_min_depth(work_mat);
                                    if let Ok((ng, nd)) = cand.verify(work_mat) {
                                        if ng < cur_g && nd <= hard_cap {
                                            best_tunnel = Some((cand, ng, nd));
                                            break;
                                        }
                                    }
                                }
                            }
                            if let Some((cand, ng, nd)) = best_tunnel {
                                cur = cand;
                                cur_g = ng;
                                cur_d = nd;
                                stale = 0;
                                let primal = if is_dual {
                                    cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                } else {
                                    cur.clone()
                                };
                                let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 128);
                                shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                            } else {
                                stale += 1;
                            }
                        }
                    }
                } else {
                    // 3 -> 2 DAG-Adjacent Triple Excision Collapse!
                    if helpers.len() >= 3 {
                        let (i1, i2, i3) = pick_adj_triple(helpers.len(), &h_adj, &mut rng);
                        let (h1, h2, h3) = (helpers[i1], helpers[i2], helpers[i3]);
                        let sub: Vec<u128> = pool
                            .iter()
                            .copied()
                            .filter(|&v| v != h1 && v != h2 && v != h3)
                            .collect();
                        let cl1 = run_closure(cur.n_in, &sub, &work_mat.rows_bits, hard_cap, my_cap);
                        if !cl1.all_targets_reached && cl1.stranded.len() <= 50 {
                            // Stage 1: add 1 strong bridge h_a
                            let b1 = find_candidate_bridges(&cl1, hard_cap, &[h1, h2, h3], &mut rng, 5);
                            let mut won = false;
                            for (ha_val, _, _, _, _) in b1 {
                                let mut sub2 = sub.clone();
                                sub2.push(ha_val);
                                let cl2 = run_closure(cur.n_in, &sub2, &work_mat.rows_bits, hard_cap, my_cap);
                                if cl2.all_targets_reached {
                                    // 3 -> 1 collapse (-2 gates!!)!
                                    let mut outputs = Vec::with_capacity(work_mat.rows);
                                    for &t in &work_mat.rows_bits {
                                        outputs.push(cl2.map.get(t).unwrap() as u16);
                                    }
                                    let cand = Circuit {
                                        n_in: cur.n_in,
                                        gates: cl2.parents,
                                        outputs,
                                    }
                                    .compact(work_mat)
                                    .reparent_min_depth(work_mat);
                                    if let Ok((ng, nd)) = cand.verify(work_mat) {
                                        if ng < cur_g && nd <= hard_cap {
                                            cur = cand;
                                            cur_g = ng;
                                            cur_d = nd;
                                            stale = 0;
                                            won = true;
                                            let primal = if is_dual {
                                                cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                            } else {
                                                cur.clone()
                                            };
                                            let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 128);
                                            shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                                            break;
                                        }
                                    }
                                } else if cl2.stranded.len() <= 36 {
                                    // Stage 2: add 2nd bridge h_b -> 3 -> 2 collapse (-1 gate!)
                                    let b2 = find_candidate_bridges(&cl2, hard_cap, &[h1, h2, h3], &mut rng, 4);
                                    for (hb_val, ba, bb, bdh, _) in b2 {
                                        if let Some((cand, ng, nd, _)) =
                                            try_extend_one_bridge(cur.n_in, &cl2, hb_val, ba, bb, bdh, work_mat, hard_cap)
                                        {
                                            if ng < cur_g && nd <= hard_cap {
                                                cur = cand;
                                                cur_g = ng;
                                                cur_d = nd;
                                                stale = 0;
                                                won = true;
                                                let primal = if is_dual {
                                                    cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                                } else {
                                                    cur.clone()
                                                };
                                                let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 128);
                                                shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                                                break;
                                            }
                                        }
                                    }
                                    if won {
                                        break;
                                    }
                                }
                            }
                            if !won {
                                stale += 1;
                            }
                        } else {
                            stale += 1;
                        }
                    }
                }

                // Periodic adopt-on-improve / restart from global archive
                if stale >= 300 {
                    stale = 0;
                    let (nc, nd) = adopt_fn(&mut rng);
                    cur = nc;
                    cur_d = nd;
                    cur_g = cur.gates.len();
                    best_local_g = cur_g;
                    best_local_d = cur_d;
                }
            }
            moves_c.fetch_add(local_moves % 128, Ordering::Relaxed);
        }));
    }

    thread::sleep(dur);
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let s = shared.lock().unwrap();
    println!(
        "=== VSET DONE ({:.2}s, {} moves) ===",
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
