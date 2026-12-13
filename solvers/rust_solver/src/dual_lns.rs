// Global Dual Large-Neighborhood Search (Dual-LNS) Engine for Unbounded Minimum g-XOR Circuits.
// Specifically engineered to break global minimum gate-count records on 32x32, 64x64, and 128x128
// cryptographic diffusion matrices (Whirlpool, Grostl, Khazad, FOX MU8, ARIA, Twofish, CLEFIA, AES).
//
// Key breakthroughs over small-window local search:
//   1. ZERO surviving-wire truncation: ALL 400..560+ surviving wires stay in `full_map` for exact O(1)
//      1-step & 2-step cancellation across the entire circuit.
//   2. Large-neighborhood ruin (R = 10..70 gates):
//        - Multi-output MFFC Cone Ruin
//        - Multi-Hub Fanout Ruin (rips out 2..6 high-fanout hubs + their cones to invent new global hubs)
//        - Topological Band / Random Sub-DAG Ruin
//   3. Exact sparse basis tracking + Cancellation-Aware Randomized BP / RNBP / A1 / A2 / MITM repair
//      with instant branch-bound early abort when `added + lb > budget`.
//   4. 50% Primal (M) / 50% Dual (M^T) parallel workers with continuous cross-space elite sharing &
//      dual bounce, plus unbounded depth during gate hunting followed by Bellman-Ford depth polish!

use crate::circuit::{save_slp, transpose_matrix, Circuit, FastMap, Matrix};
use std::collections::{BTreeMap, HashSet};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

struct Rng(u64);
impl Rng {
    #[inline(always)]
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline(always)]
    fn usize(&mut self, n: usize) -> usize {
        if n <= 1 { 0 } else { (self.next() as usize) % n }
    }
}

struct DagInfo {
    vals: Vec<u128>,
    depths: Vec<u16>,
    consumers: Vec<Vec<u16>>,
    is_target: Vec<bool>,
}

fn analyze(c: &Circuit) -> DagInfo {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    let mut vals = vec![0u128; total];
    let mut depths = vec![0u16; total];
    let mut consumers = vec![Vec::new(); total];
    let mut is_target = vec![false; total];
    for i in 0..n {
        vals[i] = 1u128 << i;
    }
    for (g, &(a, b)) in c.gates.iter().enumerate() {
        let wi = n + g;
        vals[wi] = vals[a as usize] ^ vals[b as usize];
        depths[wi] = depths[a as usize].max(depths[b as usize]) + 1;
        consumers[a as usize].push(g as u16);
        consumers[b as usize].push(g as u16);
    }
    for &ow in &c.outputs {
        is_target[ow as usize] = true;
    }
    DagInfo {
        vals,
        depths,
        consumers,
        is_target,
    }
}

fn value_sig(c: &Circuit) -> u64 {
    let n = c.n_in;
    let mut vals = vec![0u128; n + c.gates.len()];
    for i in 0..n {
        vals[i] = 1u128 << i;
    }
    let mut h = (c.gates.len() as u64).wrapping_mul(0x9E3779B97F4A7C15);
    for (g, &(a, b)) in c.gates.iter().enumerate() {
        let v = vals[a as usize] ^ vals[b as usize];
        vals[n + g] = v;
        let lo = v as u64;
        let hi = (v >> 64) as u64;
        let x = lo.wrapping_mul(0xBF58476D1CE4E5B9) ^ hi.wrapping_mul(0x94D049BB133111EB);
        h = h.wrapping_add(x ^ (x >> 29));
    }
    h
}

/// Toggle bit `k` in a sorted Vec<u16> (XOR over F_2 on term indices).
#[inline]
fn xor_sorted_into(dst: &mut Vec<u16>, src: &[u16]) {
    let mut out = Vec::with_capacity(dst.len() + src.len());
    let (mut i, mut j) = (0, 0);
    while i < dst.len() && j < src.len() {
        if dst[i] < src[j] {
            out.push(dst[i]);
            i += 1;
        } else if dst[i] > src[j] {
            out.push(src[j]);
            j += 1;
        } else {
            // Cancel!
            i += 1;
            j += 1;
        }
    }
    out.extend_from_slice(&dst[i..]);
    out.extend_from_slice(&src[j..]);
    *dst = out;
}

/// Check if sorted `rep` contains both `a` and `b` (a < b); if so, replace both with `wid`!
#[inline]
fn try_sub_pair(rep: &mut Vec<u16>, a: u16, b: u16, wid: u16) -> bool {
    if let Ok(ia) = rep.binary_search(&a) {
        if let Ok(ib) = rep.binary_search(&b) {
            // Remove larger index first
            if ib > ia {
                rep.remove(ib);
                rep.remove(ia);
            } else {
                rep.remove(ia);
                rep.remove(ib);
            }
            // Insert wid in sorted order (wid is always larger than existing terms unless reused)
            match rep.binary_search(&wid) {
                Ok(pos) => { rep.remove(pos); }
                Err(pos) => { rep.insert(pos, wid); }
            }
            return true;
        }
    }
    false
}

/// Large-Neighborhood Ruin & Cancellation-Aware BP/RNBP/A1/A2/MITM Repair.
/// `allow_equal`: accept `added.len() == rem_count` for plateau exploration (must introduce novel helper!).
/// `allow_plus1`: accept `added.len() == rem_count + 1` during escape kicks.
fn try_large_ruin_repair(
    c: &Circuit,
    mat: &Matrix,
    dag: &DagInfo,
    rng: &mut Rng,
    r_min: usize,
    r_max: usize,
    max_depth: usize,
    allow_equal: bool,
    allow_plus1: bool,
    strategy: usize,
) -> Option<Circuit> {
    let n = c.n_in;
    let g_cnt = c.gates.len();
    let total = n + g_cnt;
    if g_cnt < r_min + 4 {
        return None;
    }

    let r_target = r_min + rng.usize(r_max.saturating_sub(r_min).max(1));
    let mut removed = vec![false; g_cnt];
    let mut rem_count = 0usize;

    match strategy % 3 {
        0 => {
            // Strategy 0: Multi-Output / Multi-Root MFFC Cone Ruin!
            // Pick 2..10 target outputs (or high-level gates) and absorb their entire MFFC + shared parents!
            let n_roots = 2 + rng.usize(9);
            let mut roots = Vec::with_capacity(n_roots);
            // Pick first root randomly from outputs or gates
            let first_out = rng.usize(c.outputs.len());
            let w0 = c.outputs[first_out] as usize;
            if w0 >= n {
                roots.push(w0 - n);
            }
            // Prefer correlated outputs sharing ancestors with first root!
            let mut anc = vec![false; total];
            if !roots.is_empty() {
                let mut stack = vec![n + roots[0]];
                anc[n + roots[0]] = true;
                while let Some(u) = stack.pop() {
                    if u >= n {
                        let (pa, pb) = c.gates[u - n];
                        if !anc[pa as usize] { anc[pa as usize] = true; stack.push(pa as usize); }
                        if !anc[pb as usize] { anc[pb as usize] = true; stack.push(pb as usize); }
                    }
                }
            }
            let mut scored_outs: Vec<(u32, usize)> = Vec::new();
            for &ow in &c.outputs {
                let owu = ow as usize;
                if owu < n { continue; }
                let og = owu - n;
                if roots.contains(&og) { continue; }
                let (pa, pb) = c.gates[og];
                let sh = (anc[pa as usize] as u32) + (anc[pb as usize] as u32);
                scored_outs.push((sh * 100 + (rng.usize(80) as u32), og));
            }
            scored_outs.sort_by(|a, b| b.0.cmp(&a.0));
            for &(_, og) in scored_outs.iter().take(n_roots.saturating_sub(1)) {
                roots.push(og);
            }
            for g in roots {
                if !removed[g] && rem_count < r_target {
                    removed[g] = true;
                    rem_count += 1;
                }
            }
            // Iteratively absorb MFFC parents (all consumers in `removed` -> 0 new boundary wires!)
            // and shared parents (>=2 consumers in `removed`) up to r_target!
            let mut tries = 0;
            while rem_count < r_target && tries < 100 {
                tries += 1;
                let mut best_cands: Vec<(i32, usize)> = Vec::new();
                for g in 0..g_cnt {
                    if !removed[g] { continue; }
                    let (pa, pb) = c.gates[g];
                    for &pw in &[pa as usize, pb as usize] {
                        if pw < n { continue; }
                        let pg = pw - n;
                        if removed[pg] { continue; }
                        let in_r = dag.consumers[pw].iter().filter(|&&cg| removed[cg as usize]).count();
                        let out_r = dag.consumers[pw].len() - in_r + if dag.is_target[pw] { 1 } else { 0 };
                        let sc = if out_r == 0 {
                            1200 + (in_r as i32) * 120
                        } else if in_r >= 2 {
                            450 + (in_r as i32) * 80 - (out_r as i32) * 60
                        } else {
                            50 - (out_r as i32) * 40
                        };
                        best_cands.push((sc, pg));
                    }
                }
                if best_cands.is_empty() { break; }
                best_cands.sort_by(|a, b| b.0.cmp(&a.0));
                let pick = best_cands[rng.usize(best_cands.len().min(4))].1;
                if !removed[pick] {
                    removed[pick] = true;
                    rem_count += 1;
                }
            }
        }
        1 => {
            // Strategy 1: Multi-Hub Ruin! Rip out 2..6 high-fanout hubs + their direct consumers!
            let mut hubs: Vec<(usize, usize)> = (0..g_cnt)
                .filter(|&g| dag.consumers[n + g].len() >= 2)
                .map(|g| (dag.consumers[n + g].len(), g))
                .collect();
            if hubs.is_empty() {
                return None;
            }
            let n_hubs = 1 + rng.usize(5);
            for _ in 0..n_hubs {
                if rem_count >= r_target { break; }
                let idx = rng.usize(hubs.len());
                let hg = hubs[idx].1;
                if !removed[hg] {
                    removed[hg] = true;
                    rem_count += 1;
                }
                // Also pull in consumers of this hub (so the hub isn't just forced to be recreated identically!)
                for &cg in &dag.consumers[n + hg] {
                    if rem_count >= r_target { break; }
                    let cgu = cg as usize;
                    if !removed[cgu] {
                        removed[cgu] = true;
                        rem_count += 1;
                    }
                }
            }
            // Pull in any MFFC parents of removed gates (free internal helper exposure!)
            let mut changed = true;
            while changed && rem_count < r_target {
                changed = false;
                for g in 0..g_cnt {
                    if !removed[g] { continue; }
                    let (pa, pb) = c.gates[g];
                    for &pw in &[pa as usize, pb as usize] {
                        if pw < n { continue; }
                        let pg = pw - n;
                        if removed[pg] || dag.is_target[pw] { continue; }
                        if dag.consumers[pw].iter().all(|&cg| removed[cg as usize]) {
                            removed[pg] = true;
                            rem_count += 1;
                            changed = true;
                            if rem_count >= r_target { break; }
                        }
                    }
                    if rem_count >= r_target { break; }
                }
            }
        }
        _ => {
            // Strategy 2: Topological Band / Connected Random Sub-DAG Ruin!
            let start = rng.usize(g_cnt);
            removed[start] = true;
            rem_count = 1;
            let mut front = vec![start];
            let mut tries = 0;
            while rem_count < r_target && !front.is_empty() && tries < r_target * 4 {
                tries += 1;
                let cur = front[rng.usize(front.len())];
                let mut neigh = Vec::new();
                let (pa, pb) = c.gates[cur];
                if (pa as usize) >= n && !removed[(pa as usize) - n] { neigh.push((pa as usize) - n); }
                if (pb as usize) >= n && !removed[(pb as usize) - n] { neigh.push((pb as usize) - n); }
                for &cg in &dag.consumers[n + cur] {
                    if !removed[cg as usize] { neigh.push(cg as usize); }
                }
                if neigh.is_empty() { continue; }
                let nxt = neigh[rng.usize(neigh.len())];
                removed[nxt] = true;
                rem_count += 1;
                front.push(nxt);
            }
        }
    }

    if rem_count < 6 {
        return None;
    }

    // Mark all descendants of removed gates (`down[w] == true` means `w` cannot be in surviving pre-base)
    let mut down = vec![false; total];
    for g in 0..g_cnt {
        let wi = n + g;
        let (a, b) = c.gates[g];
        if removed[g] || down[a as usize] || down[b as usize] {
            down[wi] = true;
        }
    }

    // Collect required boundary wires (removed gates that are outputs or feed surviving gates outside `removed`)
    // AND record old internal helper values to enforce novelty on equal-size plateau moves!
    let mut req_old_wires: Vec<u16> = Vec::new();
    let mut req_vals: Vec<u128> = Vec::new();
    let mut old_helpers = FastMap::with_capacity(rem_count * 2 + 8);
    for g in 0..g_cnt {
        if !removed[g] { continue; }
        let wi = n + g;
        let needed = dag.is_target[wi] || dag.consumers[wi].iter().any(|&cg| !removed[cg as usize]);
        if needed {
            req_old_wires.push(wi as u16);
            req_vals.push(dag.vals[wi]);
        } else {
            old_helpers.insert(dag.vals[wi], 1);
        }
    }

    let q = req_vals.len();
    if q == 0 || q >= rem_count + if allow_plus1 { 1 } else { 0 } {
        return None;
    }

    // Build COMPLETE surviving pre-base (ZERO TRUNCATION — ALL surviving wires included!)
    let mut base_old: Vec<u16> = Vec::with_capacity(total);
    let mut base_vals: Vec<u128> = Vec::with_capacity(total + rem_count + 8);
    let mut base_depths: Vec<u16> = Vec::with_capacity(total + rem_count + 8);
    let mut old_to_base = vec![u16::MAX; total];
    let mut full_map = FastMap::with_capacity((total + rem_count) * 2 + 64);

    for w in 0..total {
        if !down[w] && dag.vals[w] != 0 {
            let bidx = base_vals.len() as u16;
            old_to_base[w] = bidx;
            base_old.push(w as u16);
            base_vals.push(dag.vals[w]);
            base_depths.push(dag.depths[w]);
            full_map.insert(dag.vals[w], bidx as u32);
        }
    }
    let init_blen = base_vals.len();

    // Compute exact sparse representations `reps[0..q]` of every required boundary wire
    // in terms of surviving `base` wire indices!
    // Walk forward through `removed` gates: surviving inputs map directly to `vec![old_to_base[w]]`!
    let mut wire_rep: Vec<Vec<u16>> = vec![Vec::new(); total];
    for w in 0..total {
        if old_to_base[w] != u16::MAX {
            wire_rep[w] = vec![old_to_base[w]];
        }
    }
    for g in 0..g_cnt {
        if !removed[g] { continue; }
        let (pa, pb) = c.gates[g];
        let mut r = wire_rep[pa as usize].clone();
        xor_sorted_into(&mut r, &wire_rep[pb as usize]);
        wire_rep[n + g] = r;
    }

    let mut reps: Vec<Vec<u16>> = req_old_wires.iter().map(|&ow| wire_rep[ow as usize].clone()).collect();
    let mut solved: Vec<Option<u16>> = vec![None; q];
    let mut unsolved: Vec<usize> = Vec::with_capacity(q);

    // Check any boundary wire already present in `full_map` (0 gates!)
    for i in 0..q {
        if let Some(bidx) = full_map.get(req_vals[i]) {
            solved[i] = Some(bidx as u16);
            reps[i].clear();
        } else {
            unsolved.push(i);
        }
    }

    // Budget limit: strict `-1` preferred; allow `rem_count` or `rem_count + 1` if enabled
    let max_budget = if allow_plus1 {
        rem_count + 1
    } else if allow_equal {
        rem_count
    } else {
        rem_count - 1
    };

    let mut added: Vec<(u16, u16)> = Vec::with_capacity(max_budget + 2);
    let variant = rng.usize(4); // 0=BP/RNBP, 1=A1(sum_d2), 2=A2(min_max_d), 3=Paar+MITM

    while !unsolved.is_empty() {
        // Branch-and-bound early abort: every remaining unsolved distinct target needs at least 1 gate!
        if added.len() + unsolved.len() > max_budget {
            return None;
        }

        // 1. Exact O(1) distance-1 completion over ALL `base_vals.len()` wires (ZERO truncation!)
        let mut did_easy = false;
        let mut ui = 0;
        while ui < unsolved.len() {
            let ri = unsolved[ui];
            let tv = req_vals[ri];
            let mut hit: Option<(u16, u16, u16)> = None;
            if reps[ri].len() == 2 {
                let a = reps[ri][0];
                let b = reps[ri][1];
                let d = base_depths[a as usize].max(base_depths[b as usize]) + 1;
                if (d as usize) <= max_depth {
                    hit = Some((a.min(b), a.max(b), d));
                }
            }
            if hit.is_none() {
                // Full scan of ALL surviving+added wires via FastMap!
                let blen = base_vals.len();
                for a in 0..blen {
                    if (base_depths[a] as usize) >= max_depth { continue; }
                    let need = tv ^ unsafe { *base_vals.get_unchecked(a) };
                    if let Some(b_u32) = full_map.get(need) {
                        let b = b_u32 as usize;
                        if b > a {
                            let d = base_depths[a].max(base_depths[b]) + 1;
                            if (d as usize) <= max_depth {
                                hit = Some((a as u16, b as u16, d));
                                break;
                            }
                        }
                    }
                }
            }
            if let Some((a, b, d)) = hit {
                let wid = base_vals.len() as u16;
                added.push((a, b));
                base_vals.push(tv);
                base_depths.push(d);
                full_map.insert(tv, wid as u32);
                solved[ri] = Some(wid);
                reps[ri].clear();
                unsolved.swap_remove(ui);
                for &oj in &unsolved {
                    try_sub_pair(&mut reps[oj], a, b, wid);
                }
                did_easy = true;
            } else {
                ui += 1;
            }
        }
        if did_easy {
            continue;
        }
        if added.len() + unsolved.len() >= max_budget {
            // None are at distance 1, so we need at least `unsolved.len() + 1` more gates -> impossible!
            return None;
        }

        // 2. Gather active pairs (a, b) from `reps` + exact MITM cross-circuit cancellations!
        // Co-occurrence frequency map over pairs appearing in `reps`!
        let mut pair_list: Vec<(u16, u16, u16)> = Vec::new(); // (a, b, co_freq)
        let mut pair_counts: std::collections::HashMap<(u16, u16), u16> = std::collections::HashMap::with_capacity(256);
        for &ri in &unsolved {
            let r = &reps[ri];
            let rl = r.len();
            for i in 0..rl {
                let ai = r[i];
                for j in (i + 1)..rl {
                    let k = (ai, r[j]);
                    *pair_counts.entry(k).or_insert(0) += 1;
                }
            }
        }
        for ((a, b), cnt) in pair_counts {
            let d = base_depths[a as usize].max(base_depths[b as usize]) + 1;
            if (d as usize) < max_depth {
                let nv = base_vals[a as usize] ^ base_vals[b as usize];
                if nv != 0 && full_map.get(nv).is_none() {
                    pair_list.push((a, b, cnt));
                }
            }
        }

        // ALSO check exact 2-step cross-circuit MITM cancellations using ALL 400+ surviving wires!
        // If tv ^ w1 ^ w2 == w3 (w3 in full_map), then h = w1 ^ w2 makes tv distance-1 (h ^ w3 == tv)!
        // Specifically sample up to 6 unsolved targets and scan pairs (w_active, w_any) where tv ^ w_active ^ w_any in full_map!
        let mut mitm_hits: Vec<(i32, u16, u16)> = Vec::new();
        let blen = base_vals.len();
        let check_targets = unsolved.len().min(6);
        for ti in 0..check_targets {
            let ri = unsolved[(ti + rng.usize(unsolved.len())) % unsolved.len()];
            let tv = req_vals[ri];
            // Try combining a term from reps[ri] with a random/low-index surviving wire!
            let r_len = reps[ri].len();
            if r_len >= 3 {
                // Check if tv ^ reps[ri][k] is a 2-sum of existing wires in base (meaning dropping term k gives a 2-sum!)
                let k = rng.usize(r_len);
                let term_w = reps[ri][k] as usize;
                let rem_v = tv ^ base_vals[term_w];
                // Scan a stride of surviving wires for rem_v = u ^ v
                let step = (blen / 64).max(1);
                let off = rng.usize(step);
                let mut u = off;
                while u < blen {
                    if u != term_w && (base_depths[u] as usize) < max_depth {
                        let need = rem_v ^ unsafe { *base_vals.get_unchecked(u) };
                        if let Some(v_u32) = full_map.get(need) {
                            let v = v_u32 as usize;
                            if v > u && v != term_w {
                                let d = base_depths[u].max(base_depths[v]) + 1;
                                if (d as usize) < max_depth {
                                    // Found exact 2-step completion for ri using wire u and v from ANYWHERE in the 450-wire base!
                                    let hv = base_vals[u] ^ base_vals[v];
                                    if hv != 0 && full_map.get(hv).is_none() {
                                        // Count how many OTHER unsolved targets become dist-1 via hv!
                                        let mut bonus = 1i32;
                                        for &oj in &unsolved {
                                            if oj != ri && full_map.get(req_vals[oj] ^ hv).is_some() {
                                                bonus += 1;
                                            }
                                        }
                                        let is_nov = old_helpers.get(hv).is_none();
                                        let sc = bonus * 500 + if is_nov { 120 } else { 0 };
                                        mitm_hits.push((sc, u as u16, v as u16));
                                        if mitm_hits.len() >= 12 { break; }
                                    }
                                }
                            }
                        }
                    }
                    u += step;
                }
            }
        }

        // Score all candidates and pick via randomized Boyar-Peralta / RNBP / A1 / A2!
        let mut best_cands: Vec<(i32, u16, u16)> = Vec::with_capacity(32);
        for &(sc, a, b) in &mitm_hits {
            best_cands.push((sc + (rng.usize(40) as i32), a, b));
        }

        // Top co-occurring pairs from reps
        pair_list.sort_by(|x, y| y.2.cmp(&x.2));
        let top_p = pair_list.len().min(36);
        for &(a, b, cnt) in &pair_list[..top_p] {
            let hv = base_vals[a as usize] ^ base_vals[b as usize];
            // Check how many unsolved targets become EXACT distance-1 via hv (including cross-circuit cancellations!)
            let mut d1_made = 0i32;
            let mut norm_sq_red = 0i32;
            for &ri in &unsolved {
                if full_map.get(req_vals[ri] ^ hv).is_some() {
                    d1_made += 1;
                }
                if reps[ri].binary_search(&a).is_ok() && reps[ri].binary_search(&b).is_ok() {
                    let l = reps[ri].len() as i32;
                    norm_sq_red += 2 * l - 1; // (l^2 - (l-1)^2)
                }
            }
            let is_nov = old_helpers.get(hv).is_none();
            let d = base_depths[a as usize].max(base_depths[b as usize]) + 1;
            let sc = match variant {
                0 => (cnt as i32) * 120 + d1_made * 350 + if is_nov { 60 } else { 0 } + (rng.usize(50) as i32),
                1 => (cnt as i32) * 100 + norm_sq_red * 15 + d1_made * 300 + (rng.usize(45) as i32),
                2 => d1_made * 450 + (cnt as i32) * 90 - (d as i32) * 8 + (rng.usize(50) as i32),
                _ => (cnt as i32) * 140 + d1_made * 400 + if is_nov { 90 } else { -30 } + (rng.usize(60) as i32),
            };
            best_cands.push((sc, a, b));
        }

        if best_cands.is_empty() {
            return None;
        }
        best_cands.sort_by(|x, y| y.0.cmp(&x.0));
        let pick_idx = if rng.usize(3) == 0 {
            rng.usize(best_cands.len().min(3))
        } else {
            0
        };
        let (_, a, b) = best_cands[pick_idx];
        let hv = base_vals[a as usize] ^ base_vals[b as usize];
        let hd = base_depths[a as usize].max(base_depths[b as usize]) + 1;
        let wid = base_vals.len() as u16;
        added.push((a, b));
        base_vals.push(hv);
        base_depths.push(hd);
        full_map.insert(hv, wid as u32);
        for &ri in &unsolved {
            // Update sparse rep both by pair substitution AND check if `hv ^ existing` shortcuts it to len 2!
            if !try_sub_pair(&mut reps[ri], a, b, wid) {
                if let Some(wu) = full_map.get(req_vals[ri] ^ hv) {
                    let w = wu as u16;
                    if w != wid {
                        reps[ri] = if w < wid { vec![w, wid] } else { vec![wid, w] };
                    }
                }
            }
        }
    }

    // Check novelty if equal size!
    if added.len() == rem_count {
        let any_nov = (init_blen..base_vals.len()).any(|i| old_helpers.get(base_vals[i]).is_none());
        if !any_nov {
            return None;
        }
    }

    // Reconstruct full circuit cleanly in topological order!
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
    let mut base_to_new = vec![u16::MAX; init_blen + added.len()];
    for bi in 0..init_blen {
        base_to_new[bi] = old_to_new[base_old[bi] as usize];
    }
    for (li, &(la, lb)) in added.iter().enumerate() {
        let na = base_to_new[la as usize];
        let nb = base_to_new[lb as usize];
        if na == u16::MAX || nb == u16::MAX || na == nb {
            return None;
        }
        let nw = (n + out_gates.len()) as u16;
        out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
        base_to_new[init_blen + li] = nw;
    }
    for (i, &ow) in req_old_wires.iter().enumerate() {
        let bidx = solved[i]? as usize;
        old_to_new[ow as usize] = base_to_new[bidx];
    }
    for g in 0..g_cnt {
        let wi = n + g;
        if down[wi] && !removed[g] {
            let (pa, pb) = c.gates[g];
            let na = old_to_new[pa as usize];
            let nb = old_to_new[pb as usize];
            if na == u16::MAX || nb == u16::MAX || na == nb {
                return None;
            }
            let nw = (n + out_gates.len()) as u16;
            out_gates.push(if na < nb { (na, nb) } else { (nb, na) });
            old_to_new[wi] = nw;
        }
    }
    let mut new_outs = Vec::with_capacity(mat.rows);
    for &ow in &c.outputs {
        let nw = old_to_new[ow as usize];
        if nw == u16::MAX {
            return None;
        }
        new_outs.push(nw);
    }

    let cand = Circuit {
        n_in: n,
        gates: out_gates,
        outputs: new_outs,
    }
    .compact(mat)
    .reparent_min_depth(mat);

    if let Ok((_, cd)) = cand.verify(mat) {
        if cd <= max_depth {
            return Some(cand);
        }
    }
    None
}

struct SharedDualLns {
    best_gates: usize,
    best_depth: usize,
    best_circ: Circuit,
    pareto: BTreeMap<usize, Circuit>,
    elite: Vec<Circuit>,
}

impl SharedDualLns {
    fn register(&mut self, c: Circuit, mat: &Matrix, out_path: &Path, t0: Instant, trials: u64, tag: &str) -> bool {
        let (g, d) = match c.verify(mat) {
            Ok(v) => v,
            Err(_) => return false,
        };
        let mut improved = false;
        let dominated = self.pareto.iter().any(|(&pd, pc)| pd <= d && pc.gates.len() <= g);
        if !dominated {
            let rm: Vec<usize> = self
                .pareto
                .iter()
                .filter(|(&pd, pc)| pd >= d && pc.gates.len() >= g)
                .map(|(&pd, _)| pd)
                .collect();
            for pd in rm {
                self.pareto.remove(&pd);
            }
            self.pareto.insert(d, c.clone());
            improved = true;
            println!(
                "[DUAL-LNS t={:.2}s trials={} {}] NEW PARETO {}@{}",
                t0.elapsed().as_secs_f64(),
                trials,
                tag,
                g,
                d
            );
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("best");
            let pf = out_path.with_file_name(format!("{}_xor{}_d{}.slp", stem, g, d));
            let _ = save_slp(&c, &pf, &format!("Dual-LNS {}@{} via {}", g, d, tag));
        }
        if (g, d) < (self.best_gates, self.best_depth) {
            self.best_gates = g;
            self.best_depth = d;
            self.best_circ = c.clone();
            let _ = save_slp(&c, out_path, &format!("Dual-LNS global best {}@{}", g, d));
            improved = true;
        }
        if improved || g <= self.best_gates {
            self.elite.push(c);
            if self.elite.len() > 24 {
                self.elite.remove(0);
            }
        }
        improved
    }
}

pub fn run_parallel_dual_lns(
    mat: Arc<Matrix>,
    initial_pool: Vec<Circuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    r_min: usize,
    r_max: usize,
    max_depth: usize,
    allow_dual: bool,
) {
    let t0 = Instant::now();
    let total_trials = Arc::new(AtomicU64::new(0));
    let novel_accepts = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));

    let mat_t = if allow_dual && mat.rows == mat.cols {
        Some(Arc::new(transpose_matrix(&mat)))
    } else {
        None
    };

    let first = initial_pool[0].compact(&mat).reparent_min_depth(&mat);
    let (fg, fd) = first.verify(&mat).expect("first seed invalid");
    let shared = Arc::new(Mutex::new(SharedDualLns {
        best_gates: fg,
        best_depth: fd,
        best_circ: first.clone(),
        pareto: BTreeMap::new(),
        elite: vec![first],
    }));

    {
        let mut s = shared.lock().unwrap();
        for c in &initial_pool {
            let cr = c.compact(&mat).reparent_min_depth(&mat);
            s.register(cr.clone(), &mat, out_path, t0, 0, "seed");
            if let Some(mt) = &mat_t {
                let cd1 = cr.dualize_square(&mat).compact(mt).reparent_min_depth(mt);
                if cd1.verify(mt).is_ok() {
                    let cd2 = cd1.dualize_square(mt).compact(&mat).reparent_min_depth(&mat);
                    if cd2.verify(&mat).is_ok() {
                        s.register(cd2, &mat, out_path, t0, 0, "dual-seed");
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
        let trials_c = Arc::clone(&total_trials);
        let acc_c = Arc::clone(&novel_accepts);
        let out_c = Arc::clone(&out_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0xCAFE_BABE_1357_9BDFu64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            // 50% of threads work in Dual Space M^T!
            let is_dual = mat_tc.is_some() && (tid % 2 == 1);
            let work_mat: &Matrix = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };
            let tag = if is_dual { "dual-ruin" } else { "primal-ruin" };

            let adopt = |rng: &mut Rng| -> Circuit {
                let s = shared_c.lock().unwrap();
                let base = if !s.elite.is_empty() && rng.usize(2) == 0 {
                    s.elite[rng.usize(s.elite.len())].clone()
                } else {
                    s.best_circ.clone()
                };
                if is_dual {
                    base.dualize_square(&mat_c).compact(work_mat).reparent_min_depth(work_mat)
                } else {
                    base
                }
            };

            let mut cur = adopt(&mut rng);
            let mut best_local_g = cur.gates.len();
            let mut tabu: HashSet<u64> = HashSet::with_capacity(2048);
            tabu.insert(value_sig(&cur));
            let mut stale = 0usize;
            let mut local_trials = 0u64;

            while !stop_c.load(Ordering::Relaxed) {
                local_trials += 1;
                if local_trials % 32 == 0 {
                    trials_c.fetch_add(32, Ordering::Relaxed);
                }

                let dag = analyze(&cur);
                let in_kick = stale > 120 && (stale % 160) < 40 && cur.gates.len() <= best_local_g + 1;
                let strat = rng.usize(3);

                // Occasionally do a full dual-bounce to re-express top<->bottom!
                let cand_opt = if mat_tc.is_some() && rng.usize(40) == 0 {
                    let other: &Matrix = if is_dual { &mat_c } else { mat_tc.as_ref().unwrap() };
                    let cd1 = cur.dualize_square(work_mat).compact(other).reparent_min_depth(other);
                    if cd1.verify(other).is_ok() {
                        let cd2 = cd1.dualize_square(other).compact(work_mat).reparent_min_depth(work_mat);
                        if cd2.verify(work_mat).is_ok() { Some(cd2) } else { None }
                    } else {
                        None
                    }
                } else {
                    try_large_ruin_repair(
                        &cur,
                        work_mat,
                        &dag,
                        &mut rng,
                        r_min,
                        r_max,
                        max_depth,
                        true,
                        in_kick,
                        strat,
                    )
                };

                if let Some(cand) = cand_opt {
                    let cg = cand.gates.len();
                    let sig = value_sig(&cand);
                    let is_new = !tabu.contains(&sig);

                    let accept = cg < cur.gates.len()
                        || (cg == cur.gates.len() && is_new)
                        || (in_kick && is_new && cg <= best_local_g + 1);

                    if accept {
                        if is_new {
                            tabu.insert(sig);
                            if tabu.len() > 4096 {
                                tabu.clear();
                                tabu.insert(sig);
                            }
                            acc_c.fetch_add(1, Ordering::Relaxed);
                        }
                        let strict_drop = cg < best_local_g;
                        cur = cand;
                        if strict_drop {
                            best_local_g = cg;
                            stale = 0;
                            let primal = if is_dual {
                                cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                            } else {
                                cur.clone()
                            };
                            let tot = trials_c.load(Ordering::Relaxed) + (local_trials % 32);
                            shared_c.lock().unwrap().register(primal, &mat_c, &out_c, t0, tot, tag);
                        } else {
                            stale += 1;
                            if cg <= best_local_g && is_new && (local_trials % 32 == 0) {
                                let primal = if is_dual {
                                    cur.dualize_square(work_mat).compact(&mat_c).reparent_min_depth(&mat_c)
                                } else {
                                    cur.clone()
                                };
                                let tot = trials_c.load(Ordering::Relaxed) + (local_trials % 32);
                                shared_c.lock().unwrap().register(primal, &mat_c, &out_c, t0, tot, tag);
                            }
                        }
                    } else {
                        stale += 1;
                    }
                } else {
                    stale += 1;
                }

                if stale >= 500 {
                    stale = 0;
                    cur = adopt(&mut rng);
                    best_local_g = cur.gates.len();
                    tabu.clear();
                    tabu.insert(value_sig(&cur));
                }
            }
            trials_c.fetch_add(local_trials % 32, Ordering::Relaxed);
        }));
    }

    thread::sleep(dur);
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let s = shared.lock().unwrap();
    println!(
        "=== DUAL-LNS DONE ({:.2}s, {} trials, {} novel_accepts) | BEST={}@{} ===",
        t0.elapsed().as_secs_f64(),
        total_trials.load(Ordering::Relaxed),
        novel_accepts.load(Ordering::Relaxed),
        s.best_gates,
        s.best_depth
    );
    for (&d, pc) in &s.pareto {
        println!("  {}@{}", pc.gates.len(), d);
    }
}
