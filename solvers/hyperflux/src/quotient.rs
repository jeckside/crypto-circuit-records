use crate::mask::{Circuit, FlatIdMap, Mask, Matrix, Rng};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone)]
pub struct AutGroup<M: Mask> {
    #[allow(dead_code)]
    pub n_in: usize,
    pub perms: Vec<Vec<u8>>,
    pub bit_img: Vec<Vec<M>>,
}

impl<M: Mask> AutGroup<M> {
    pub fn load(path: &Path, n_in: usize) -> Result<Self, String> {
        let f = File::open(path).map_err(|e| e.to_string())?;
        let r = BufReader::new(f);
        let mut perms = Vec::new();
        for ln in r.lines() {
            let s = ln.map_err(|e| e.to_string())?;
            let t = s.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let p: Vec<u8> = t
                .split_whitespace()
                .map(|x| x.parse::<u8>().unwrap())
                .collect();
            if p.len() != n_in {
                return Err(format!("Group perm len {} != {}", p.len(), n_in));
            }
            perms.push(p);
        }
        let bit_img: Vec<Vec<M>> = perms
            .iter()
            .map(|p| p.iter().map(|&j| M::bit(j as usize)).collect())
            .collect();
        Ok(AutGroup {
            n_in,
            perms,
            bit_img,
        })
    }

    #[inline(always)]
    pub fn apply_g(&self, mut mask: M, g: usize) -> M {
        let tbl = &self.bit_img[g];
        let mut out = M::ZERO;
        while !mask.is_zero() {
            let j = mask.trailing_zeros_u32() as usize;
            out |= unsafe { *tbl.get_unchecked(j) };
            mask = mask.clear_lsb();
        }
        out
    }

    #[inline]
    pub fn orbit_rep_and_weight(&self, mask: M) -> (M, usize, Vec<M>) {
        let mut elems: Vec<M> = Vec::with_capacity(self.perms.len());
        for g in 0..self.perms.len() {
            let mv = self.apply_g(mask, g);
            if !elems.contains(&mv) {
                elems.push(mv);
            }
        }
        elems.sort_unstable();
        let rep = elems[0];
        let w = elems.len();
        (rep, w, elems)
    }

    #[inline]
    pub fn rep_only(&self, mask: M) -> M {
        let mut best = mask;
        for g in 1..self.perms.len() {
            let mv = self.apply_g(mask, g);
            if mv < best {
                best = mv;
            }
        }
        best
    }
}

struct OrbitClosure<M: Mask> {
    reps: Vec<M>,
    #[allow(dead_code)]
    weights: Vec<u16>,
    depths: Vec<u16>,
    recipes: Vec<(M, M)>, // concrete (a, b) with a ^ b == rep
    all_targets_ok: bool,
    total_gates: usize,
    max_target_d: u16,
    stuck_reps: Vec<M>,
    /// All concrete masks realized at depth < cap
    concrete_realized: Vec<(M, u16)>,
    concrete_map: FlatIdMap<M>,
}

/// Ultra-fast exact level-by-level closure in Quotient Orbit Space!
fn eval_quotient_closure<M: Mask>(
    grp: &AutGroup<M>,
    in_reps: &[M],
    target_reps: &[M],
    pool_reps: &[M],
    depth_cap: u16,
) -> OrbitClosure<M> {
    let g_sz = grp.perms.len();
    let max_concrete = (in_reps.len() + pool_reps.len() + target_reps.len() + 8) * g_sz;
    let mut concrete_map: FlatIdMap<M> = FlatIdMap::with_capacity(max_concrete);
    let mut concrete_realized: Vec<(M, u16)> = Vec::with_capacity(max_concrete);

    let mut reps: Vec<M> = Vec::with_capacity(in_reps.len() + pool_reps.len() + target_reps.len());
    let mut weights: Vec<u16> = Vec::with_capacity(reps.capacity());
    let mut depths: Vec<u16> = Vec::with_capacity(reps.capacity());
    let mut recipes: Vec<(M, M)> = Vec::with_capacity(reps.capacity());

    // Insert input orbits at depth 0
    for &ir in in_reps {
        let (rep, w, elems) = grp.orbit_rep_and_weight(ir);
        let oid = reps.len() as u16;
        reps.push(rep);
        weights.push(w as u16);
        depths.push(0);
        recipes.push((M::ZERO, M::ZERO));
        for e in elems {
            concrete_map.insert(e, oid);
            concrete_realized.push((e, 0));
        }
    }

    // Remaining candidate non-input orbits (deduped)
    let mut rem: Vec<M> = Vec::with_capacity(pool_reps.len() + target_reps.len());
    let mut seen_r: HashSet<M> = in_reps.iter().copied().collect();
    for &r in target_reps.iter().chain(pool_reps.iter()) {
        if !r.is_zero() && seen_r.insert(r) {
            rem.push(r);
        }
    }

    let mut lvl_start = 0usize;
    let mut lvl_end = concrete_realized.len();
    let mut cur_lvl = 0u16;

    while !rem.is_empty() && cur_lvl < depth_cap {
        cur_lvl += 1;
        let mut placed: Vec<(M, M, M)> = Vec::new();
        let mut next_rem: Vec<M> = Vec::with_capacity(rem.len());

        for &r in &rem {
            let mut hit = None;
            // At least one concrete operand must come from [lvl_start..lvl_end)
            for ci in lvl_start..lvl_end {
                let a = unsafe { concrete_realized.get_unchecked(ci).0 };
                let b = r ^ a;
                if concrete_map.get(b).is_some() {
                    hit = Some(if a < b { (a, b) } else { (b, a) });
                    break;
                }
            }
            if let Some((a, b)) = hit {
                placed.push((r, a, b));
            } else {
                next_rem.push(r);
            }
        }
        if placed.is_empty() {
            break;
        }
        lvl_start = concrete_realized.len();
        for (r, a, b) in placed {
            let (rep, w, elems) = grp.orbit_rep_and_weight(r);
            let oid = reps.len() as u16;
            reps.push(rep);
            weights.push(w as u16);
            depths.push(cur_lvl);
            recipes.push((a, b));
            for e in elems {
                concrete_map.insert(e, oid);
                concrete_realized.push((e, cur_lvl));
            }
        }
        lvl_end = concrete_realized.len();
        rem = next_rem;
    }

    // Trim to live orbits backwards from targets!
    let mut all_ok = true;
    let mut max_td = 0u16;
    let mut live = vec![false; reps.len()];
    let mut stack: Vec<usize> = Vec::new();
    for &tr in target_reps {
        if let Some(oid) = concrete_map.get(tr) {
            let oi = oid as usize;
            max_td = max_td.max(depths[oi]);
            if !live[oi] {
                live[oi] = true;
                stack.push(oi);
            }
        } else {
            all_ok = false;
        }
    }
    while let Some(oi) = stack.pop() {
        if depths[oi] > 0 {
            let (a, b) = recipes[oi];
            let oa = concrete_map.get(a).unwrap() as usize;
            let ob = concrete_map.get(b).unwrap() as usize;
            if !live[oa] {
                live[oa] = true;
                stack.push(oa);
            }
            if !live[ob] {
                live[ob] = true;
                stack.push(ob);
            }
        }
    }

    let mut total_gates = 0usize;
    if all_ok {
        let mut k_reps = Vec::new();
        let mut k_w = Vec::new();
        let mut k_d = Vec::new();
        let mut k_rec = Vec::new();
        for i in 0..reps.len() {
            if depths[i] == 0 || live[i] {
                if depths[i] > 0 {
                    total_gates += weights[i] as usize;
                }
                k_reps.push(reps[i]);
                k_w.push(weights[i]);
                k_d.push(depths[i]);
                k_rec.push(recipes[i]);
            }
        }
        reps = k_reps;
        weights = k_w;
        depths = k_d;
        recipes = k_rec;
    }

    OrbitClosure {
        reps,
        weights,
        depths,
        recipes,
        all_targets_ok: all_ok,
        total_gates,
        max_target_d: max_td,
        stuck_reps: rem,
        concrete_realized,
        concrete_map,
    }
}

fn lift_closure_to_circuit<M: Mask>(
    mat: &Matrix<M>,
    grp: &AutGroup<M>,
    cl: &OrbitClosure<M>,
) -> Circuit {
    let mut mask_to_wid: HashMap<M, u16> = HashMap::with_capacity(cl.total_gates + mat.cols + 16);
    for i in 0..mat.cols {
        mask_to_wid.insert(M::bit(i), i as u16);
    }
    let mut order: Vec<usize> = (0..cl.reps.len()).filter(|&i| cl.depths[i] > 0).collect();
    order.sort_by_key(|&i| (cl.depths[i], cl.reps[i]));
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(cl.total_gates);
    for i in order {
        let r = cl.reps[i];
        let (a, b) = cl.recipes[i];
        for g in 0..grp.perms.len() {
            let vr = grp.apply_g(r, g);
            if mask_to_wid.contains_key(&vr) {
                continue;
            }
            let va = grp.apply_g(a, g);
            let vb = grp.apply_g(b, g);
            let wa = mask_to_wid[&va];
            let wb = mask_to_wid[&vb];
            let wid = (mat.cols + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            mask_to_wid.insert(vr, wid);
        }
    }
    let outputs: Vec<u16> = mat
        .row_masks
        .iter()
        .map(|&rm| if rm.is_zero() { 0 } else { mask_to_wid[&rm] })
        .collect();
    Circuit {
        n_in: mat.cols,
        gates,
        outputs,
    }
    .compact::<M>()
}

/// Fast Native Rust Weighted Quotient-ValueSet Search Engine (G2)!
/// Searches directly in orbit space (typically 45..90 orbits for 64x64!) with weighted
/// exact orbit removal/repair (`remove1`, `remove2->repair1`, `expand`)!
pub fn run_quotient_search<M: Mask>(
    mat: Arc<Matrix<M>>,
    grp: Arc<AutGroup<M>>,
    seeds: Vec<Circuit>,
    out_path: &Path,
    depth_cap: u16,
    seconds: f64,
    threads: usize,
    seed: u64,
) -> Circuit {
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs_f64(seconds);

    // Input & target canonical orbit reps
    let mut in_reps: Vec<M> = (0..mat.cols).map(|i| grp.rep_only(M::bit(i))).collect();
    in_reps.sort_unstable();
    in_reps.dedup();
    let mut target_reps: Vec<M> = mat
        .row_masks
        .iter()
        .filter(|m| !m.is_zero())
        .map(|&m| grp.rep_only(m))
        .collect();
    target_reps.sort_unstable();
    target_reps.dedup();
    let target_set: HashSet<M> = target_reps.iter().copied().collect();
    let in_set: HashSet<M> = in_reps.iter().copied().collect();

    println!(
        "[QUOTIENT-RS] |G|={} in_orbits={} target_orbits={} depth_cap={}",
        grp.perms.len(),
        in_reps.len(),
        target_reps.len(),
        depth_cap
    );

    // Build initial feasible quotient seed pools by projecting input seeds into orbit space + peeling!
    let mut init_pools: Vec<Vec<M>> = Vec::new();
    for sc in &seeds {
        let (vals, _) = sc.eval::<M>();
        let mut pool: Vec<M> = vals[mat.cols..]
            .iter()
            .filter(|v| !v.is_zero())
            .map(|&v| grp.rep_only(v))
            .filter(|r| !in_set.contains(r))
            .collect();
        pool.sort_unstable();
        pool.dedup();
        let cl = eval_quotient_closure(&grp, &in_reps, &target_reps, &pool, depth_cap);
        if cl.all_targets_ok {
            let trimmed: Vec<M> = cl
                .reps
                .iter()
                .enumerate()
                .filter(|&(i, _)| cl.depths[i] > 0)
                .map(|(_, &r)| r)
                .collect();
            println!(
                "  [Q-SEED] projected -> {} gates ({} orbits) @ d={}",
                cl.total_gates,
                trimmed.len(),
                cl.max_target_d
            );
            init_pools.push(trimmed);
        }
    }

    // If no seed projected feasibly at depth_cap, build a balanced quotient tree from scratch!
    if init_pools.is_empty() {
        let mut pool: Vec<M> = target_reps.clone();
        // Recursively split any target/mask with popcount > 2 into balanced halves (depth-1..cap)
        let mut queue: Vec<M> = target_reps.clone();
        let mut seen_q: HashSet<M> = in_set.clone();
        seen_q.extend(target_reps.iter().copied());
        while let Some(v) = queue.pop() {
            let pc = v.popcnt();
            if pc <= 2 {
                continue;
            }
            let half = pc / 2;
            let mut a = M::ZERO;
            let mut rem = v;
            for _ in 0..half {
                let j = rem.trailing_zeros_u32() as usize;
                a |= M::bit(j);
                rem = rem.clear_lsb();
            }
            let b = v ^ a;
            for sub in [a, b] {
                if sub.popcnt() >= 2 {
                    let sr = grp.rep_only(sub);
                    if seen_q.insert(sr) {
                        pool.push(sr);
                        queue.push(sr);
                    }
                }
            }
        }
        let cl = eval_quotient_closure(&grp, &in_reps, &target_reps, &pool, depth_cap);
        assert!(cl.all_targets_ok, "Balanced quotient root failed at cap={}", depth_cap);
        let trimmed: Vec<M> = cl
            .reps
            .iter()
            .enumerate()
            .filter(|&(i, _)| cl.depths[i] > 0)
            .map(|(_, &r)| r)
            .collect();
        println!(
            "  [Q-ROOT] balanced tree -> {} gates ({} orbits) @ d={}",
            cl.total_gates,
            trimmed.len(),
            cl.max_target_d
        );
        init_pools.push(trimmed);
    }

    // Immediately greedy-peel initial pools down to local 1-minimal!
    let mut rng0 = Rng::new(seed);
    for pool in &mut init_pools {
        let mut order = pool.clone();
        rng0.shuffle(&mut order);
        for &cand in &order {
            if target_set.contains(&cand) {
                continue;
            }
            let next: Vec<M> = pool.iter().copied().filter(|&x| x != cand).collect();
            let cl = eval_quotient_closure(&grp, &in_reps, &target_reps, &next, depth_cap);
            if cl.all_targets_ok {
                *pool = cl
                    .reps
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| cl.depths[i] > 0)
                    .map(|(_, &r)| r)
                    .collect();
            }
        }
        let cl = eval_quotient_closure(&grp, &in_reps, &target_reps, pool, depth_cap);
        println!(
            "  [Q-PEEL] -> {} gates ({} orbits) @ d={}",
            cl.total_gates,
            pool.len(),
            cl.max_target_d
        );
    }

    let best_global: Arc<Mutex<(usize, u16, Vec<M>, Circuit)>> = {
        let cl0 = eval_quotient_closure(&grp, &in_reps, &target_reps, &init_pools[0], depth_cap);
        let c0 = lift_closure_to_circuit(&mat, &grp, &cl0);
        let (g0, d0) = c0.verify(&mat).expect("init lift verify");
        let _ = c0.save_slp(out_path, &format!("Quotient-RS init {}@{}", g0, d0));
        Arc::new(Mutex::new((g0, d0 as u16, init_pools[0].clone(), c0)))
    };

    let init_pools_arc = Arc::new(init_pools);
    let total_props = Arc::new(Mutex::new(0u64));

    let mut handles = Vec::new();
    for tid in 0..threads {
        let mat_c = Arc::clone(&mat);
        let grp_c = Arc::clone(&grp);
        let in_c = in_reps.clone();
        let tgt_c = target_reps.clone();
        let tgt_set = target_set.clone();
        let in_s = in_set.clone();
        let best_c = Arc::clone(&best_global);
        let pools_c = Arc::clone(&init_pools_arc);
        let props_c = Arc::clone(&total_props);
        let out_p = out_path.to_path_buf();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed ^ ((tid as u64 + 1) * 0xBF58476D1CE4E5B9));
            let mut cur_pool = pools_c[tid % pools_c.len()].clone();
            let mut cur_cl = eval_quotient_closure(&grp_c, &in_c, &tgt_c, &cur_pool, depth_cap);
            let mut cur_g = cur_cl.total_gates;
            let mut chain_best_g = cur_g;
            let mut props = 0u64;
            let mut stall = 0u64;

            while Instant::now() < deadline {
                props += 1;
                stall += 1;

                // Pick 1 non-target victim orbit (or 2 with 20% probability!)
                let helpers: Vec<M> = cur_pool
                    .iter()
                    .copied()
                    .filter(|r| !tgt_set.contains(r))
                    .collect();
                if helpers.is_empty() {
                    break;
                }
                let two_vic = helpers.len() >= 2 && rng.f64() < 0.20;
                let v1 = helpers[rng.usize(helpers.len())];
                let v2 = if two_vic {
                    let mut x = helpers[rng.usize(helpers.len())];
                    if x == v1 {
                        x = helpers[(rng.usize(helpers.len()) + 1) % helpers.len()];
                    }
                    Some(x)
                } else {
                    None
                };

                let base: Vec<M> = cur_pool
                    .iter()
                    .copied()
                    .filter(|&r| r != v1 && Some(r) != v2)
                    .collect();
                let cl_rem = eval_quotient_closure(&grp_c, &in_c, &tgt_c, &base, depth_cap);

                if cl_rem.all_targets_ok {
                    // FREE REMOVAL!
                    cur_pool = cl_rem
                        .reps
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| cl_rem.depths[i] > 0)
                        .map(|(_, &r)| r)
                        .collect();
                    cur_cl = cl_rem;
                    cur_g = cur_cl.total_gates;
                } else {
                    // Find exact single-orbit repairs!
                    // Pick a stuck target (or stuck orbit) s0 and enumerate candidate orbits
                    // w_rep = rep(s0 ^ concrete_realized) that are buildable from concrete_realized at depth < depth_cap!
                    let stuck_tgt: Vec<M> = cl_rem
                        .stuck_reps
                        .iter()
                        .copied()
                        .filter(|r| tgt_set.contains(r))
                        .collect();
                    let s0 = if !stuck_tgt.is_empty() {
                        stuck_tgt[rng.usize(stuck_tgt.len())]
                    } else {
                        cl_rem.stuck_reps[rng.usize(cl_rem.stuck_reps.len())]
                    };

                    // Collect ALL buildable candidate repair orbits (zero sampling skip!)
                    let mut cands: Vec<M> = Vec::with_capacity(64);
                    let mut seen_cand: HashSet<M> = HashSet::new();
                    for &(cm, cd) in &cl_rem.concrete_realized {
                        if cd >= depth_cap {
                            continue;
                        }
                        let w_raw = s0 ^ cm;
                        if w_raw.is_zero() || w_raw.min_depth_lb() >= depth_cap {
                            continue;
                        }
                        let w_rep = grp_c.rep_only(w_raw);
                        if w_rep == v1 || Some(w_rep) == v2 || in_s.contains(&w_rep) || !seen_cand.insert(w_rep) {
                            continue;
                        }
                        // Quick buildability test: exists a in concrete_realized (d < cap-1) s.t. (w_rep ^ a) in concrete_map!
                        let mut ok_b = w_rep.popcnt() == 2 && depth_cap >= 2;
                        if !ok_b {
                            for &(am, ad) in &cl_rem.concrete_realized {
                                if ad + 1 >= depth_cap {
                                    continue;
                                }
                                if let Some(bid) = cl_rem.concrete_map.get(w_rep ^ am) {
                                    if cl_rem.depths[bid as usize] + 1 < depth_cap {
                                        ok_b = true;
                                        break;
                                    }
                                }
                            }
                        }
                        if ok_b {
                            cands.push(w_rep);
                            if cands.len() >= 64 {
                                break;
                            }
                        }
                    }

                    if cands.is_empty() {
                        continue;
                    }
                    // Score up to 12 candidates (prefer smaller orbit weight + smaller popcnt)
                    rng.shuffle(&mut cands);
                    cands.sort_unstable_by_key(|&r| (r.popcnt(), grp_c.orbit_rep_and_weight(r).1));
                    let allow_up = if rng.f64() < 0.08 && cur_g <= chain_best_g + grp_c.perms.len() {
                        grp_c.perms.len()
                    } else {
                        0
                    };
                    let mut best_cand: Option<(usize, u16, OrbitClosure<M>)> = None;
                    for &w_rep in cands.iter().take(12) {
                        let mut trial = base.clone();
                        trial.push(w_rep);
                        let cl_t = eval_quotient_closure(&grp_c, &in_c, &tgt_c, &trial, depth_cap);
                        if cl_t.all_targets_ok {
                            let gt = cl_t.total_gates;
                            let dt = cl_t.max_target_d;
                            if gt <= cur_g + allow_up {
                                let better = match &best_cand {
                                    None => true,
                                    Some((bg, bd, _)) => (gt, dt) < (*bg, *bd),
                                };
                                if better {
                                    best_cand = Some((gt, dt, cl_t));
                                }
                            }
                        }
                    }
                    if let Some((gt, _, cl_win)) = best_cand {
                        cur_pool = cl_win
                            .reps
                            .iter()
                            .enumerate()
                            .filter(|&(i, _)| cl_win.depths[i] > 0)
                            .map(|(_, &r)| r)
                            .collect();
                        cur_cl = cl_win;
                        cur_g = gt;
                    } else {
                        continue;
                    }
                }

                // Check improvement!
                if cur_g < chain_best_g {
                    chain_best_g = cur_g;
                    stall = 0;
                    // Greedy 1-minimal peel on new best
                    let mut ord = cur_pool.clone();
                    rng.shuffle(&mut ord);
                    for cand in ord {
                        if tgt_set.contains(&cand) {
                            continue;
                        }
                        let nxt: Vec<M> = cur_pool.iter().copied().filter(|&x| x != cand).collect();
                        let cl2 = eval_quotient_closure(&grp_c, &in_c, &tgt_c, &nxt, depth_cap);
                        if cl2.all_targets_ok && cl2.total_gates < cur_g {
                            cur_pool = cl2
                                .reps
                                .iter()
                                .enumerate()
                                .filter(|&(i, _)| cl2.depths[i] > 0)
                                .map(|(_, &r)| r)
                                .collect();
                            cur_cl = cl2;
                            cur_g = cur_cl.total_gates;
                            chain_best_g = cur_g;
                        }
                    }

                    let lifted = lift_closure_to_circuit(&mat_c, &grp_c, &cur_cl);
                    if let Ok((vg, vd)) = lifted.verify(&mat_c) {
                        let mut bg = best_c.lock().unwrap();
                        if (vg, vd as u16) < (bg.0, bg.1) {
                            let el = t0.elapsed().as_secs_f64();
                            println!(
                                "[QUOTIENT-RS t={:6.2}s w={:02}] NEW SYMMETRIC BEST {}@{} ({} orbits, avg_w={:.2})!",
                                el,
                                tid,
                                vg,
                                vd,
                                cur_pool.len(),
                                (vg as f64) / (cur_pool.len().max(1) as f64)
                            );
                            *bg = (vg, vd as u16, cur_pool.clone(), lifted.clone());
                            let _ = lifted.save_slp(
                                &out_p,
                                &format!("G2 Quotient-RS |G|={} {}@{}", grp_c.perms.len(), vg, vd),
                            );
                        }
                    }
                }

                if stall >= 4000 {
                    stall = 0;
                    let bg = best_c.lock().unwrap();
                    cur_pool = bg.2.clone();
                    cur_cl = eval_quotient_closure(&grp_c, &in_c, &tgt_c, &cur_pool, depth_cap);
                    cur_g = cur_cl.total_gates;
                }
            }
            *props_c.lock().unwrap() += props;
        }));
    }

    for h in handles {
        h.join().unwrap();
    }

    let el = t0.elapsed().as_secs_f64().max(1e-6);
    let tp = *total_props.lock().unwrap();
    let bg = best_global.lock().unwrap();
    println!(
        "[QUOTIENT-RS DONE] best={}@{} ({} orbits) | {:.1} orbit-props/s/core (total={})",
        bg.0,
        bg.1,
        bg.2.len(),
        (tp as f64) / (el * (threads as f64)),
        tp
    );
    bg.3.clone()
}
