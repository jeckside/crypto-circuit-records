use crate::circuit::{save_slp, transpose_matrix, Circuit, FastMap, Matrix};
use crate::constructive::Rng;
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone)]
struct BaseState {
    vals: Vec<u128>,
    depths: Vec<u16>,
    parents: Vec<(u16, u16)>,
    map: FastMap,
    missing_targets: Vec<usize>, // indices into mat.rows_bits
}

/// Exact level-by-level closure of `pool` from `n_in` inputs up to `max_depth`.
/// Drops ALL unreachable/stranded non-target helpers automatically!
fn closure_base(n_in: usize, pool: &[u128], targets: &[u128], max_depth: usize) -> BaseState {
    let cap = n_in + pool.len() + 64;
    let mut vals = Vec::with_capacity(cap);
    let mut depths = Vec::with_capacity(cap);
    let mut parents = Vec::with_capacity(pool.len() + 32);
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

    let mut missing_targets = Vec::new();
    for (r, &t) in targets.iter().enumerate() {
        if map.get(t).is_none() {
            missing_targets.push(r);
        }
    }

    BaseState {
        vals,
        depths,
        parents,
        map,
        missing_targets,
    }
}

/// Express a single target vector `t` as a small XOR sum of wires in `base` (all with depth < max_depth,
/// or depth <= max_depth - 1 so they can combine within `max_depth`!).
/// Uses exact 1-gate check, exact 2-gate check, and fast randomized greedy weight-reduction (OMP) over `base`!
fn decompose_over_base(
    t: u128,
    vals: &[u128],
    depths: &[u16],
    map: &FastMap,
    n_in: usize,
    max_depth: usize,
    rng: &mut Rng,
) -> Option<Vec<u16>> {
    if let Some(w) = map.get(t) {
        if (depths[w as usize] as usize) <= max_depth {
            return Some(vec![w as u16]);
        }
    }
    let blen = vals.len();
    // 1. Exact 2-term check (1 gate): t = a ^ b with max(da, db) < max_depth
    for a in 0..blen {
        let da = unsafe { *depths.get_unchecked(a) } as usize;
        if da >= max_depth {
            continue;
        }
        let need = t ^ unsafe { *vals.get_unchecked(a) };
        if let Some(b_u32) = map.get(need) {
            let b = b_u32 as usize;
            if a != b && (depths[b] as usize) < max_depth {
                return Some(vec![a as u16, b as u16]);
            }
        }
    }

    // 2. Exact 3-term check (2 gates): t = a ^ b ^ c with max(da, db) <= max_depth-2, dc <= max_depth-1!
    if max_depth >= 2 {
        let step = if blen > 200 { 2 } else { 1 };
        let mut c = rng.usize(step);
        while c < blen {
            let dc = unsafe { *depths.get_unchecked(c) } as usize;
            if dc < max_depth {
                let rem = t ^ unsafe { *vals.get_unchecked(c) };
                // Check if rem = a ^ b with da, db <= max_depth - 2
                let lim2 = max_depth - 1;
                for a in 0..blen {
                    let da = unsafe { *depths.get_unchecked(a) } as usize;
                    if da >= lim2 {
                        continue;
                    }
                    let need = rem ^ unsafe { *vals.get_unchecked(a) };
                    if let Some(b_u32) = map.get(need) {
                        let b = b_u32 as usize;
                        if b != a && b != c && (depths[b] as usize) < lim2 {
                            return Some(vec![a as u16, b as u16, c as u16]);
                        }
                    }
                }
            }
            c += step;
        }
    }

    // 3. Randomized Greedy OMP over `base`: greedily pick wire b in base maximizing Hamming weight drop!
    //    Stop early as soon as remaining `rem` is in `map` or is a 2-term sum in `map`!
    let mut terms: Vec<u16> = Vec::with_capacity(12);
    let mut rem = t;
    let mut used_lim = max_depth.saturating_sub(1);

    for _step in 0..16 {
        if let Some(w) = map.get(rem) {
            if (depths[w as usize] as usize) <= used_lim {
                terms.push(w as u16);
                return Some(terms);
            }
        }
        // Check 2-term closure on rem!
        if used_lim >= 1 {
            for a in 0..blen {
                let da = unsafe { *depths.get_unchecked(a) } as usize;
                if da >= used_lim {
                    continue;
                }
                let need = rem ^ unsafe { *vals.get_unchecked(a) };
                if let Some(b_u32) = map.get(need) {
                    let b = b_u32 as usize;
                    if a != b && (depths[b] as usize) < used_lim {
                        terms.push(a as u16);
                        terms.push(b as u16);
                        return Some(terms);
                    }
                }
            }
        }

        // Greedy pick best wire reducing popcount(rem ^ vals[w])
        let cur_w = rem.count_ones() as i32;
        let mut best_drop = 0i32;
        let mut best_cands: Vec<u16> = Vec::new();
        for w in 0..blen {
            let dw = unsafe { *depths.get_unchecked(w) } as usize;
            if dw > used_lim {
                continue;
            }
            let nw = (rem ^ unsafe { *vals.get_unchecked(w) }).count_ones() as i32;
            let drop = cur_w - nw;
            if drop > best_drop {
                best_drop = drop;
                best_cands.clear();
                best_cands.push(w as u16);
            } else if drop > 0 && drop == best_drop {
                best_cands.push(w as u16);
            }
        }
        if best_cands.is_empty() {
            // Fallback: expand remaining bits as raw inputs (depth 0)!
            for i in 0..n_in {
                if (rem >> i) & 1 != 0 {
                    terms.push(i as u16);
                }
            }
            return Some(terms);
        }
        let chosen = best_cands[rng.usize(best_cands.len())];
        terms.push(chosen);
        rem ^= vals[chosen as usize];
        // Don't drop used_lim too fast — keep balanced tree feasibility
        if terms.len() >= 4 && used_lim > 1 {
            used_lim -= 1;
        }
    }
    // Finish any leftover bits from inputs
    for i in 0..n_in {
        if (rem >> i) & 1 != 0 {
            terms.push(i as u16);
        }
    }
    Some(terms)
}

/// True Ruin-and-Recreate Repair!
/// Synthesizes ONLY `base.missing_targets` starting from `base` within `gate_budget` new gates and `max_depth`.
/// Discards ALL old stranded helpers completely and invents brand-new shared intermediates!
fn repair_missing_targets(
    mut base: BaseState,
    mat: &Matrix,
    gate_budget: usize,
    max_depth: usize,
    rng: &mut Rng,
    variant: usize,
) -> Option<Circuit> {
    let n_in = mat.cols;
    let mut unsolved = base.missing_targets.clone();
    let mut new_gates_used = 0usize;

    // Fast-path: check if already solved!
    if unsolved.is_empty() {
        let mut outputs = Vec::with_capacity(mat.rows);
        for &t in &mat.rows_bits {
            outputs.push(base.map.get(t)? as u16);
        }
        let c = Circuit {
            n_in,
            gates: base.parents,
            outputs,
        }
        .compact(mat)
        .reparent_min_depth(mat);
        let (_, d) = c.verify(mat).ok()?;
        return if d <= max_depth { Some(c) } else { None };
    }

    // Build initial sparse representations `reps` over `base` for each missing target!
    let mut reps: Vec<Vec<u16>> = Vec::with_capacity(unsolved.len());
    for &r in &unsolved {
        let dec = decompose_over_base(
            mat.rows_bits[r],
            &base.vals,
            &base.depths,
            &base.map,
            n_in,
            max_depth,
            rng,
        )?;
        reps.push(dec);
    }

    while !unsolved.is_empty() {
        let budget_left = gate_budget.saturating_sub(new_gates_used);
        if unsolved.len() > budget_left {
            return None;
        }

        // 1. Greedy 1-Gate Easy-Steps (ALWAYS optimal: costs 1 gate per unseen target and expands Base!)
        let mut did_easy = false;
        let mut idx = 0;
        while idx < unsolved.len() {
            let r = unsolved[idx];
            let target = mat.rows_bits[r];
            let mut pair: Option<(u16, u16, u16)> = None;

            if reps[idx].len() == 2 {
                let a = reps[idx][0];
                let b = reps[idx][1];
                let nd = base.depths[a as usize].max(base.depths[b as usize]) + 1;
                if (nd as usize) <= max_depth {
                    pair = Some((a.min(b), a.max(b), nd));
                }
            }
            if pair.is_none() {
                let blen = base.vals.len();
                for a in 0..blen {
                    let da = unsafe { *base.depths.get_unchecked(a) };
                    if (da as usize) >= max_depth {
                        continue;
                    }
                    let need = target ^ unsafe { *base.vals.get_unchecked(a) };
                    if let Some(b_u32) = base.map.get(need) {
                        let b = b_u32 as usize;
                        if a != b {
                            let nd = da.max(unsafe { *base.depths.get_unchecked(b) }) + 1;
                            if (nd as usize) <= max_depth {
                                if pair.map_or(true, |p| nd < p.2) {
                                    pair = Some((a.min(b) as u16, a.max(b) as u16, nd));
                                    if nd <= 2 {
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if let Some((a, b, nd)) = pair {
                if new_gates_used >= gate_budget {
                    return None;
                }
                let wid = base.vals.len() as u16;
                base.parents.push((a, b));
                base.vals.push(target);
                base.depths.push(nd);
                base.map.insert(target, wid as u32);
                new_gates_used += 1;

                unsolved.swap_remove(idx);
                reps.swap_remove(idx);
                replace_pair_all(&mut reps, a, b, wid);
                did_easy = true;
            } else {
                idx += 1;
            }
        }
        if did_easy {
            continue;
        }

        // Now NO unsolved target is 1-gate reachable -> need >= unsolved.len() + 1 gates!
        if unsolved.len() + 1 > gate_budget.saturating_sub(new_gates_used) {
            return None;
        }

        // 2. Check Exact O(|Base|) Common-Pivot MITM across unsolved targets (when |unsolved| >= 2)!
        //    Finds a brand-new wire h = a ^ b (at depth < max_depth) that makes >= 2 targets 1-gate reachable!
        let mut chosen_pair: Option<(u16, u16, u16)> = None;
        if unsolved.len() >= 2 && rng.usize(4) != 0 {
            let blen = base.vals.len();
            let mut best_hits = 1usize;
            let mut best_pivs: Vec<(u16, u16, u16)> = Vec::new();
            let max_p = unsolved.len().min(8);

            for ii in 0..max_p {
                let vi = mat.rows_bits[unsolved[ii]];
                for jj in (ii + 1)..max_p {
                    let vj = mat.rows_bits[unsolved[jj]];
                    let delta = vi ^ vj;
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
                            let h = vi ^ vu;
                            if h == 0 || base.map.get(h).is_some() {
                                continue;
                            }
                            // Check if h = a ^ b in base with dh < max_depth
                            let mut h_rep: Option<(u16, u16, u16)> = None;
                            for a in 0..blen {
                                let da = unsafe { *base.depths.get_unchecked(a) };
                                if (da as usize) + 1 >= max_depth {
                                    continue;
                                }
                                let need_b = h ^ unsafe { *base.vals.get_unchecked(a) };
                                if let Some(b_u32) = base.map.get(need_b) {
                                    let b = b_u32 as usize;
                                    if a < b {
                                        let dh = da.max(unsafe { *base.depths.get_unchecked(b) }) + 1;
                                        if (dh as usize) < max_depth {
                                            if h_rep.map_or(true, |r| dh < r.2) {
                                                h_rep = Some((a as u16, b as u16, dh));
                                            }
                                        }
                                    }
                                }
                            }
                            if let Some((a, b, dh)) = h_rep {
                                let mut hits = 0usize;
                                for &rk in &unsolved {
                                    if let Some(w_u32) = base.map.get(mat.rows_bits[rk] ^ h) {
                                        if (base.depths[w_u32 as usize].max(dh) as usize) + 1 <= max_depth {
                                            hits += 1;
                                        }
                                    }
                                }
                                if hits > best_hits {
                                    best_hits = hits;
                                    best_pivs.clear();
                                    best_pivs.push((a, b, dh));
                                } else if hits == best_hits && hits >= 2 {
                                    best_pivs.push((a, b, dh));
                                }
                            }
                        }
                    }
                }
            }
            if !best_pivs.is_empty() {
                chosen_pair = Some(best_pivs[rng.usize(best_pivs.len())]);
            }
        }

        // 3. Otherwise, score candidate pairs (a, b) appearing inside `reps` (Boyar-Peralta / Paar / Depth-aware!)
        if chosen_pair.is_none() {
            let mut pair_scores: std::collections::HashMap<u32, i64> = std::collections::HashMap::with_capacity(256);
            for rep in &reps {
                let rlen = rep.len();
                let w_short: i64 = match variant {
                    0 => 1000,
                    1 => 1000 + 800 / (rlen as i64).max(1),
                    _ => 1000 + if rlen <= 3 { 1500 } else { 200 / (rlen as i64).max(1) },
                };
                for ii in 0..rlen {
                    let a = rep[ii];
                    let da = base.depths[a as usize] as usize;
                    if da + 1 >= max_depth {
                        continue;
                    }
                    for jj in (ii + 1)..rlen {
                        let b = rep[jj];
                        let db = base.depths[b as usize] as usize;
                        let nd = da.max(db) + 1;
                        if nd >= max_depth {
                            continue;
                        }
                        let (u, v) = if a < b { (a, b) } else { (b, a) };
                        let key = ((u as u32) << 16) | (v as u32);
                        *pair_scores.entry(key).or_insert(0) += w_short;
                    }
                }
            }

            let mut best_sc = i64::MIN;
            let mut cands: Vec<(u16, u16, u16)> = Vec::new();
            for (key, base_sc) in pair_scores {
                let a = (key >> 16) as u16;
                let b = (key & 0xFFFF) as u16;
                let h = base.vals[a as usize] ^ base.vals[b as usize];
                if h == 0 || base.map.get(h).is_some() {
                    continue;
                }
                let nd = base.depths[a as usize].max(base.depths[b as usize]) + 1;
                // Check extra bonus: does `h` make ANY other target 1-gate reachable?!
                let mut extra = 0i64;
                for &rk in &unsolved {
                    if let Some(w_u32) = base.map.get(mat.rows_bits[rk] ^ h) {
                        if (base.depths[w_u32 as usize].max(nd) as usize) + 1 <= max_depth {
                            extra += 1800;
                        }
                    }
                }
                let sc = base_sc + extra - (nd as i64) * (if max_depth <= 10 { 80 } else { 15 });
                if sc > best_sc {
                    best_sc = sc;
                    cands.clear();
                    cands.push((a, b, nd));
                } else if sc >= best_sc - 250 {
                    cands.push((a, b, nd));
                }
            }
            if cands.is_empty() {
                // Re-decompose a single deep target or abort
                return None;
            }
            chosen_pair = Some(cands[rng.usize(cands.len())]);
        }

        let (a, b, nd) = chosen_pair?;
        let wid = base.vals.len() as u16;
        let h = base.vals[a as usize] ^ base.vals[b as usize];
        base.parents.push((a, b));
        base.vals.push(h);
        base.depths.push(nd);
        base.map.insert(h, wid as u32);
        new_gates_used += 1;
        replace_pair_all(&mut reps, a, b, wid);
    }

    let mut outputs = Vec::with_capacity(mat.rows);
    for &t in &mat.rows_bits {
        outputs.push(base.map.get(t)? as u16);
    }
    let c = Circuit {
        n_in,
        gates: base.parents,
        outputs,
    }
    .compact(mat)
    .reparent_min_depth(mat);
    let (_, d) = c.verify(mat).ok()?;
    if d <= max_depth {
        Some(c)
    } else {
        None
    }
}

#[inline]
fn replace_pair_all(reps: &mut [Vec<u16>], a: u16, b: u16, wid: u16) {
    for terms in reps.iter_mut() {
        let mut pa = None;
        let mut pb = None;
        for (i, &t) in terms.iter().enumerate() {
            if t == a {
                pa = Some(i);
            } else if t == b {
                pb = Some(i);
            }
        }
        if let (Some(ia), Some(ib)) = (pa, pb) {
            let (hi, lo) = if ia > ib { (ia, ib) } else { (ib, ia) };
            terms.swap_remove(hi);
            terms.swap_remove(lo);
            terms.push(wid);
        }
    }
}

fn extract_helpers(c: &Circuit, mat: &Matrix) -> (Vec<u128>, Vec<u128>, Vec<u16>) {
    let (vals, depths) = c.eval_values_and_depths();
    let mut tmap = FastMap::with_capacity(mat.rows * 2 + 16);
    for &t in &mat.rows_bits {
        if t != 0 {
            tmap.insert(t, 1);
        }
    }
    let mut pool = Vec::with_capacity(c.gates.len());
    let mut helpers = Vec::with_capacity(c.gates.len());
    let mut h_depths = Vec::with_capacity(c.gates.len());
    let mut seen = FastMap::with_capacity(c.n_in + c.gates.len() + 16);
    for i in 0..c.n_in {
        seen.insert(1u128 << i, 1);
    }
    for g in 0..c.gates.len() {
        let wi = c.n_in + g;
        let v = vals[wi];
        if v != 0 && seen.get(v).is_none() {
            seen.insert(v, 1);
            pool.push(v);
            if tmap.get(v).is_none() {
                helpers.push(v);
                h_depths.push(depths[wi]);
            }
        }
    }
    (pool, helpers, h_depths)
}

struct SharedRR {
    pareto: BTreeMap<usize, Circuit>,
    best_under_cap: Option<(usize, usize, Circuit)>,
    buckets: BTreeMap<usize, Vec<Circuit>>,
}

impl SharedRR {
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
                "[RR-PARETO t={:.2}s moves={}] NEW {}@{} (cap={})",
                t0.elapsed().as_secs_f64(),
                moves,
                g,
                d,
                depth_cap
            );
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("best");
            let pf = out_path.with_file_name(format!("{}_xor{}_d{}.slp", stem, g, d));
            let _ = save_slp(&c, &pf, &format!("RR Pareto {}@{}", g, d));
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
                let _ = save_slp(&c, out_path, &format!("RR best cap={} -> {}@{}", depth_cap, g, d));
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

pub fn run_parallel_rr(
    mat: Arc<Matrix>,
    initial_pool: Vec<Circuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    min_depth: usize,
    max_depth: usize,
    ruin_max: usize,
    allow_dual: bool,
) {
    let t0 = Instant::now();
    let total_moves = Arc::new(AtomicU64::new(0));
    let accepted_moves = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let mat_t = if allow_dual && mat.rows == mat.cols {
        Some(Arc::new(transpose_matrix(&mat)))
    } else {
        None
    };

    let shared = Arc::new(Mutex::new(SharedRR {
        pareto: BTreeMap::new(),
        best_under_cap: None,
        buckets: BTreeMap::new(),
    }));

    {
        let mut s = shared.lock().unwrap();
        for c in &initial_pool {
            let cr = c.compact(&mat).reparent_min_depth(&mat);
            s.register(cr.clone(), &mat, max_depth, out_path, t0, 0);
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
        let acc_c = Arc::clone(&accepted_moves);
        let out_c = Arc::clone(&out_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0xDEAD_BEEF_1337_4242u64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let span = max_depth.saturating_sub(min_depth) + 1;
            let my_cap = min_depth + (tid % span);
            let is_dual = mat_tc.is_some() && (tid % 4 == 3);
            let work_mat: &Matrix = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };

            let adopt = |rng: &mut Rng| -> Circuit {
                let s = shared_c.lock().unwrap();
                let mut picked = None;
                if rng.usize(3) == 0 {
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
            let mut local_acc = 0u64;

            while !stop_c.load(Ordering::Relaxed) {
                local_moves += 1;
                if local_moves % 64 == 0 {
                    moves_c.fetch_add(64, Ordering::Relaxed);
                    acc_c.fetch_add(local_acc, Ordering::Relaxed);
                    local_acc = 0;
                }

                // Dynamic hard depth cap: normally `my_cap` (or cur_d if cur_d > my_cap -> pull down!)
                // During brief oscillation kick, allow depth my_cap (or +1) and +1..+2 gate Record-to-Record slack!
                let hard_cap = if cur_d > my_cap {
                    // Actively pull depth down by 1!
                    cur_d - 1
                } else {
                    my_cap
                };
                let rtr_slack: usize = if cur_d > my_cap {
                    // Pulling depth: allow up to +4 gates if depth drops!
                    4
                } else if stale > 120 && (stale % 160) < 35 {
                    // Record-to-Record Travel excursion (+1 or +2 gates to cross deep valley!)
                    if cur_g <= best_g_here { 1 + rng.usize(2) } else { 0 }
                } else {
                    0
                };

                let (pool, helpers, h_depths) = extract_helpers(&cur, work_mat);
                if helpers.is_empty() {
                    cur = adopt(&mut rng);
                    cur_g = cur.gates.len();
                    cur_d = cur.max_output_depth();
                    best_g_here = cur_g;
                    continue;
                }

                // Choose how many helpers to ruin (1..ruin_max)!
                // Prefer:
                //  - small ruin (1..3 helpers) for fine-grained compression & plateau walks
                //  - medium ruin (4..ruin_max) for deep structural reshaping
                //  - depth-biased ruin when pulling depth (prefer deleting deep helpers!)
                let k_del = if rng.usize(3) == 0 {
                    1 + rng.usize(3.min(helpers.len()))
                } else {
                    1 + rng.usize(ruin_max.min(helpers.len()))
                };

                let mut del_flags = vec![false; helpers.len()];
                let mut del_count = 0usize;
                if cur_d > my_cap || rng.usize(4) == 0 {
                    // Bias toward deleting high-depth helpers!
                    let deep_h: Vec<usize> = (0..helpers.len())
                        .filter(|&i| (h_depths[i] as usize) >= hard_cap.saturating_sub(1))
                        .collect();
                    if !deep_h.is_empty() {
                        for _ in 0..k_del.min(deep_h.len()) {
                            let idx = deep_h[rng.usize(deep_h.len())];
                            if !del_flags[idx] {
                                del_flags[idx] = true;
                                del_count += 1;
                            }
                        }
                    }
                }
                while del_count < k_del {
                    let idx = rng.usize(helpers.len());
                    if !del_flags[idx] {
                        del_flags[idx] = true;
                        del_count += 1;
                    }
                }

                // Filter deleted helpers out of pool (keep ALL target values in pool; any unreachable target or helper drops out cleanly!)
                let mut del_map = FastMap::with_capacity(k_del * 2 + 8);
                for i in 0..helpers.len() {
                    if del_flags[i] {
                        del_map.insert(helpers[i], 1);
                    }
                }
                let sub_pool: Vec<u128> = pool.iter().copied().filter(|&v| del_map.get(v).is_none()).collect();

                let base = closure_base(cur.n_in, &sub_pool, &work_mat.rows_bits, hard_cap);
                let kept_gates = base.parents.len();
                let max_total_gates = cur_g + rtr_slack;
                if kept_gates > max_total_gates {
                    stale += 1;
                    continue;
                }
                let gate_budget = max_total_gates - kept_gates;
                // Avoid massive degenerate ruins where > 35 targets vanish at once (too slow to repair well)
                if base.missing_targets.len() > 28 && work_mat.rows <= 64 {
                    stale += 1;
                    continue;
                }

                let variant = rng.usize(3);
                if let Some(cand) = repair_missing_targets(base, work_mat, gate_budget, hard_cap, &mut rng, variant) {
                    let ng = cand.gates.len();
                    let nd = cand.max_output_depth();

                    let accept = (ng < cur_g && nd <= hard_cap)
                        || (nd < cur_d && ng <= cur_g + rtr_slack)
                        || (ng <= cur_g + rtr_slack && nd <= hard_cap);

                    if accept {
                        local_acc += 1;
                        let strictly_better = (nd <= my_cap && ng < best_g_here)
                            || (nd < cur_d && ng <= best_g_here);
                        cur = cand;
                        cur_g = ng;
                        cur_d = nd;

                        if strictly_better {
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
                            shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                        } else {
                            // Even equal-gate moves can register new Pareto depth points or fresh archive entries!
                            if ng <= best_g_here && nd <= my_cap && rng.usize(16) == 0 {
                                let primal = if is_dual {
                                    cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                } else {
                                    cur.clone()
                                };
                                let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 64);
                                shared_c.lock().unwrap().register(primal, &mat_c, max_depth, &out_c, t0, tot);
                            }
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                } else {
                    stale += 1;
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
            acc_c.fetch_add(local_acc, Ordering::Relaxed);
        }));
    }

    thread::sleep(dur);
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let s = shared.lock().unwrap();
    println!(
        "=== RR DONE ({:.2}s, {} moves, {} accepted) ===",
        t0.elapsed().as_secs_f64(),
        total_moves.load(Ordering::Relaxed),
        accepted_moves.load(Ordering::Relaxed)
    );
    println!("Pareto frontier:");
    for (&d, pc) in &s.pareto {
        println!("  {}@{}", pc.gates.len(), d);
    }
    if let Some((bg, bd, _)) = &s.best_under_cap {
        println!("Best under cap={}: {}@{} -> {}", max_depth, bg, bd, out_path.display());
    }
}
