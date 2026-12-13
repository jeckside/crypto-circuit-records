use crate::bits::{BitVec, Rng};
use crate::circuit::GxorCircuit;
use crate::matrix::Matrix;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum GxorHeuristic {
    Rnbp,
    A1,
    A2,
    PaarNorm,
}

#[inline(always)]
fn hash_u128(k: u128) -> usize {
    let lo = k as u64;
    let hi = (k >> 64) as u64;
    let mut h = lo ^ hi.wrapping_mul(0x9E3779B97F4A7C15);
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^= h >> 33;
    h as usize
}

/// Ultra-fast flat open-addressed hash table mapping BitVec -> (wire_idx, depth)
struct FlatBaseMap {
    keys: Vec<u128>,
    vals: Vec<(u16, u16)>,
    mask: usize,
}

impl FlatBaseMap {
    fn new(cap_pow2: usize) -> Self {
        let sz = cap_pow2.next_power_of_two().max(64);
        Self {
            keys: vec![0; sz],
            vals: vec![(0, 0); sz],
            mask: sz - 1,
        }
    }

    #[inline(always)]
    fn get(&self, k: BitVec) -> Option<(u16, u16)> {
        if k.0 == 0 {
            return None;
        }
        let mut idx = hash_u128(k.0) & self.mask;
        loop {
            let cur = self.keys[idx];
            if cur == k.0 {
                return Some(self.vals[idx]);
            }
            if cur == 0 {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn insert(&mut self, k: BitVec, wire: u16, dep: u16) {
        if k.0 == 0 {
            return;
        }
        let mut idx = hash_u128(k.0) & self.mask;
        loop {
            let cur = self.keys[idx];
            if cur == 0 {
                self.keys[idx] = k.0;
                self.vals[idx] = (wire, dep);
                return;
            }
            if cur == k.0 {
                if dep < self.vals[idx].1 {
                    self.vals[idx] = (wire, dep);
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Ultra-fast flat open-addressed BitVec set for incremental PairSet {b_i ^ b_j}!
struct FlatBitSet {
    keys: Vec<u128>,
    mask: usize,
    len: usize,
}

impl FlatBitSet {
    fn new(cap_pow2: usize) -> Self {
        let sz = cap_pow2.next_power_of_two().max(256);
        Self {
            keys: vec![0; sz],
            mask: sz - 1,
            len: 0,
        }
    }

    #[inline(always)]
    fn contains(&self, k: BitVec) -> bool {
        if k.0 == 0 {
            return false;
        }
        let mut idx = hash_u128(k.0) & self.mask;
        loop {
            let cur = self.keys[idx];
            if cur == k.0 {
                return true;
            }
            if cur == 0 {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn grow(&mut self) {
        let new_sz = self.keys.len() * 2;
        let new_mask = new_sz - 1;
        let mut nkeys = vec![0u128; new_sz];
        for &k in &self.keys {
            if k != 0 {
                let mut idx = hash_u128(k) & new_mask;
                while nkeys[idx] != 0 {
                    idx = (idx + 1) & new_mask;
                }
                nkeys[idx] = k;
            }
        }
        self.keys = nkeys;
        self.mask = new_mask;
    }

    #[inline]
    fn insert(&mut self, k: BitVec) {
        if k.0 == 0 {
            return;
        }
        if self.len * 2 >= self.keys.len() {
            self.grow();
        }
        let mut idx = hash_u128(k.0) & self.mask;
        loop {
            let cur = self.keys[idx];
            if cur == k.0 {
                return;
            }
            if cur == 0 {
                self.keys[idx] = k.0;
                self.len += 1;
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// 100% Exact MITM + Unit-Basis Collapse Boyar-Peralta `bp_reduces_by_one`:
/// Checks whether `rem = target ^ cand` is expressible as XOR of AT MOST `k = old_d - 1`
/// elements of `base`, checking exact <= 0, 1, 2, 3 cases in ascending cost order FIRST
/// so no drop is ever missed and `dists[t]` never desynchronizes!
#[inline]
fn bp_reduces_by_one(
    target: BitVec,
    old_d: u16,
    cand: BitVec,
    cd: u16,
    base: &[BitVec],
    bmap: &FlatBaseMap,
    pair_set: &FlatBitSet,
    pair_set_active: bool,
    gates_only: &[BitVec],
    gate_pairs: &[BitVec],
    max_depth: Option<u16>,
    deep_commit: bool,
) -> bool {
    if old_d == 0 {
        return false;
    }
    if let Some(md) = max_depth {
        if cd > md {
            return false;
        }
        if old_d == 1 {
            return target == cand;
        }
        if cd >= md {
            return false;
        }
    }

    let rem = target.xor(cand);
    // Exact k = 0
    if rem.0 == 0 {
        return true;
    }
    if old_d == 1 {
        return false;
    }
    // Exact k <= 1 (bmap)
    if let Some((_, d2)) = bmap.get(rem) {
        if max_depth.map_or(true, |md| 1 + cd.max(d2) <= md) {
            return true;
        }
    }
    if old_d == 2 {
        return false;
    }
    // Exact k <= 2 (weight <= 2 or pair_set)
    if (rem.weight() as u16) <= 2 || (pair_set_active && pair_set.contains(rem)) {
        return true;
    }
    if old_d == 3 {
        if !pair_set_active {
            for &g in gates_only {
                if (rem.xor(g).weight() as u16) <= 1 {
                    return true;
                }
            }
        }
        return false;
    }
    // Exact k <= 3 (old_d == 4)
    if (rem.weight() as u16) <= 3 {
        return true;
    }
    if old_d == 4 {
        if pair_set_active {
            for &b in base {
                if pair_set.contains(rem.xor(b)) {
                    return true;
                }
            }
            return false;
        }
        for &g in gates_only {
            if (rem.xor(g).weight() as u16) <= 2 {
                return true;
            }
        }
        return false;
    }
    // Exact Unit-Basis Collapse for old_d >= 5 (k = old_d - 1):
    let k = (old_d - 1) as u32;
    if rem.weight() <= k {
        return true;
    }
    for &g in gates_only {
        if rem.xor(g).weight() + 1 <= k {
            return true;
        }
    }
    // Only scan gate_pairs when deep_commit == true OR tiny gates_only (<= 24) to prevent O(s^2) blowup!
    if !gate_pairs.is_empty() && k >= 2 && (deep_commit || gates_only.len() <= 24) {
        let km2 = k - 2;
        for &p in gate_pairs {
            if rem.xor(p).weight() <= km2 {
                return true;
            }
        }
        if deep_commit && k == 4 && pair_set_active && gates_only.len() <= 80 {
            for &p in gate_pairs {
                if pair_set.contains(rem.xor(p)) {
                    return true;
                }
            }
        }
    }
    false
}

/// Core 100% Exact MITM Boyar-Peralta / RNBP / A1 / A2 / SBP synthesizer for (init_base -> targets).
pub fn bp_synthesize_subproblem(
    n_inputs: usize,
    init_base: &[BitVec],
    init_deps: &[u16],
    targets: &[BitVec],
    target_max_deps: &[u16],
    global_max_depth: Option<u16>,
    heuristic: GxorHeuristic,
    gate_cap: Option<usize>,
    deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<(Vec<(u16, u16)>, Vec<u16>)> {
    let mut base: Vec<BitVec> = init_base.to_vec();
    let mut deps: Vec<u16> = init_deps.to_vec();
    let map_cap = (init_base.len() + targets.len() * 6 + 256).next_power_of_two() * 2;
    let mut bmap = FlatBaseMap::new(map_cap);

    let mut gates_only: Vec<BitVec> = Vec::with_capacity(256);
    let mut gate_pairs: Vec<BitVec> = Vec::with_capacity(2048);

    for (i, (&v, &d)) in base.iter().zip(deps.iter()).enumerate() {
        bmap.insert(v, i as u16, d);
        if v.weight() > 1 {
            if gates_only.len() < 104 {
                for &prev_g in &gates_only {
                    gate_pairs.push(v.xor(prev_g));
                }
            }
            gates_only.push(v);
        }
    }

    // Build PairSet incrementally if base is small/medium (<= 160)
    let mut pair_set_active = base.len() <= 160;
    let mut pair_set = FlatBitSet::new(if pair_set_active { 16384 } else { 256 });
    if pair_set_active {
        for i in 0..base.len() {
            for j in (i + 1)..base.len() {
                pair_set.insert(base[i].xor(base[j]));
            }
        }
    }

    let m = targets.len();
    let mut out_idx: Vec<Option<u16>> = vec![None; m];
    let mut dists: Vec<u16> = vec![0; m];
    let mut remaining = 0usize;

    let pure_unit_init = init_base.len() == n_inputs && gates_only.is_empty();

    for t in 0..m {
        let md = match (global_max_depth, target_max_deps.get(t).copied()) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (Some(a), None) => Some(a),
            (None, Some(b)) if b < u16::MAX => Some(b),
            _ => None,
        };
        if let Some((w, d)) = bmap.get(targets[t]) {
            if md.map_or(true, |lim| d <= lim) {
                out_idx[t] = Some(w);
                dists[t] = 0;
                continue;
            }
        }
        let mut d0 = targets[t].weight().saturating_sub(1) as u16;
        if !pure_unit_init {
            if pair_set_active && pair_set.contains(targets[t]) {
                d0 = 1;
            } else {
                // Check dist == 1 directly if pair_set inactive
                let mut found1 = false;
                if !pair_set_active {
                    for i in 0..base.len() {
                        if let Some((j, dj)) = bmap.get(targets[t].xor(base[i])) {
                            if (j as usize) > i && md.map_or(true, |lim| 1 + deps[i].max(dj) <= lim) {
                                d0 = 1;
                                found1 = true;
                                break;
                            }
                        }
                    }
                }
                if !found1 {
                    // Check dist == 2 via pair_set
                    let mut found2 = false;
                    if pair_set_active {
                        for &b in &base {
                            if pair_set.contains(targets[t].xor(b)) {
                                d0 = d0.min(2);
                                found2 = true;
                                break;
                            }
                        }
                    }
                    if !found2 {
                        // Unit-Basis Collapse upper bound (always >= true exact dist!)
                        for &g in &gates_only {
                            let ub = targets[t].xor(g).weight() as u16; // 1 gate + ub units => dist = ub
                            if ub < d0 {
                                d0 = ub.max(2);
                            }
                        }
                        for &p in &gate_pairs {
                            let ub = (targets[t].xor(p).weight() as u16) + 1; // 2 gates + w units => dist = w + 1
                            if ub < d0 {
                                d0 = ub.max(2);
                            }
                        }
                    }
                }
            }
        }
        dists[t] = d0;
        remaining += 1;
    }

    let mut new_gates: Vec<(u16, u16)> = Vec::new();
    let mut cand_pairs: Vec<(u16, u16, BitVec, u16)> = Vec::new();
    let mut best_ties: Vec<(u16, u16, BitVec, u16)> = Vec::new();
    let mut unsolved: Vec<usize> = Vec::with_capacity(m);

    while remaining > 0 {
        if let Some(dl) = deadline {
            if Instant::now() >= dl {
                return None;
            }
        }
        if let Some(cap) = gate_cap {
            if new_gates.len() >= cap {
                return None;
            }
        }
        if new_gates.len() > n_inputs * 25 + 2000 {
            return None;
        }

        // 1. Immediate dist-1 target completion (with O(1) pair_set safety net!)
        let mut solved_now = false;
        let start_t = rng.usize_range(m);
        for off in 0..m {
            let t = (start_t + off) % m;
            if out_idx[t].is_some() || !(dists[t] <= 1 || (pair_set_active && pair_set.contains(targets[t]))) {
                continue;
            }
            let md = match (global_max_depth, target_max_deps.get(t).copied()) {
                (Some(a), Some(b)) => Some(a.min(b)),
                (Some(a), None) => Some(a),
                (None, Some(b)) if b < u16::MAX => Some(b),
                _ => None,
            };
            let mut best_pair: Option<(u16, u16, u16)> = None;
            for i in 0..base.len() {
                if let Some(lim) = md {
                    if deps[i] >= lim {
                        continue;
                    }
                }
                let need = targets[t].xor(base[i]);
                if let Some((j, dj)) = bmap.get(need) {
                    if j as usize == i {
                        continue;
                    }
                    let d = 1 + deps[i].max(dj);
                    if md.map_or(true, |lim| d <= lim) {
                        if best_pair.map_or(true, |(_, _, bd)| d < bd) {
                            best_pair = Some((i as u16, j, d));
                            if d <= 1 {
                                break;
                            }
                        }
                    }
                }
            }
            if let Some((a, b, d)) = best_pair {
                let idx = base.len() as u16;
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                new_gates.push((lo, hi));
                let v = targets[t];
                // Update remaining targets BEFORE adding `v` to base/pair_set!
                for t2 in 0..m {
                    if out_idx[t2].is_none() && t2 != t {
                        let md2 = match (global_max_depth, target_max_deps.get(t2).copied()) {
                            (Some(x), Some(y)) => Some(x.min(y)),
                            (Some(x), None) => Some(x),
                            (None, Some(y)) if y < u16::MAX => Some(y),
                            _ => None,
                        };
                        while dists[t2] > 1
                            && bp_reduces_by_one(
                                targets[t2],
                                dists[t2],
                                v,
                                d,
                                &base,
                                &bmap,
                                &pair_set,
                                pair_set_active,
                                &gates_only,
                                &gate_pairs,
                                md2,
                                true,
                            )
                        {
                            dists[t2] -= 1;
                        }
                    }
                }
                // Incremental PairSet & gates_only update
                if pair_set_active {
                    if base.len() < 160 {
                        for &prev in &base {
                            pair_set.insert(v.xor(prev));
                        }
                    } else {
                        pair_set_active = false;
                    }
                }
                if v.weight() > 1 {
                    if gates_only.len() < 104 {
                        for &pg in &gates_only {
                            gate_pairs.push(v.xor(pg));
                        }
                    }
                    gates_only.push(v);
                }
                base.push(v);
                deps.push(d);
                bmap.insert(v, idx, d);

                for t2 in 0..m {
                    if out_idx[t2].is_none() && targets[t2] == v {
                        let md2 = match (global_max_depth, target_max_deps.get(t2).copied()) {
                            (Some(x), Some(y)) => Some(x.min(y)),
                            (Some(x), None) => Some(x),
                            (None, Some(y)) if y < u16::MAX => Some(y),
                            _ => None,
                        };
                        if md2.map_or(true, |lim| d <= lim) {
                            out_idx[t2] = Some(idx);
                            dists[t2] = 0;
                            remaining -= 1;
                        }
                    } else if out_idx[t2].is_none() && pair_set_active && pair_set.contains(targets[t2]) {
                        dists[t2] = 1;
                    }
                }
                solved_now = true;
                break;
            }
        }
        if solved_now {
            continue;
        }

        // 2. Build candidate pairs
        let nb = base.len();
        let max_d_allowed = global_max_depth.unwrap_or(u16::MAX);
        cand_pairs.clear();

        if nb <= 128 {
            for i in 0..nb {
                if deps[i] >= max_d_allowed {
                    continue;
                }
                for j in (i + 1)..nb {
                    if deps[j] >= max_d_allowed {
                        continue;
                    }
                    let d = 1 + deps[i].max(deps[j]);
                    if d > max_d_allowed {
                        continue;
                    }
                    let v = base[i].xor(base[j]);
                    if v.0 == 0 {
                        continue;
                    }
                    if let Some((_, od)) = bmap.get(v) {
                        if od <= d {
                            continue;
                        }
                    }
                    cand_pairs.push((i as u16, j as u16, v, d));
                }
            }
        } else {
            let mut active_mask = BitVec::ZERO;
            for t in 0..m {
                if out_idx[t].is_none() {
                    active_mask = BitVec(active_mask.0 | targets[t].0);
                }
            }
            for _ in 0..2500 {
                let i = rng.usize_range(nb);
                let j = rng.usize_range(nb);
                if i == j || deps[i] >= max_d_allowed || deps[j] >= max_d_allowed {
                    continue;
                }
                let d = 1 + deps[i].max(deps[j]);
                if d > max_d_allowed {
                    continue;
                }
                let v = base[i].xor(base[j]);
                if v.0 == 0 || (v.0 & active_mask.0) == 0 {
                    continue;
                }
                if let Some((_, od)) = bmap.get(v) {
                    if od <= d {
                        continue;
                    }
                }
                let (lo, hi) = if i < j { (i as u16, j as u16) } else { (j as u16, i as u16) };
                cand_pairs.push((lo, hi, v, d));
            }
        }

        if cand_pairs.is_empty() {
            return None;
        }

        // Sort unsolved targets by ASCENDING dists[t] so cheap O(1) targets (d <= 3) prune BEFORE O(N) targets!
        unsolved.clear();
        for t in 0..m {
            if out_idx[t].is_none() {
                unsolved.push(t);
            }
        }
        unsolved.sort_unstable_by_key(|&t| dists[t]);
        let n_unsolved = unsolved.len();

        let mut best_drops: i64 = -1;
        let mut best_secondary: i64 = i64::MIN;
        best_ties.clear();

        // For A2 with 10% slack exploration, keep near-best ties too? No, exact RNBP/A1/A2 first!
        for (cidx, &(a, b, v, d)) in cand_pairs.iter().enumerate() {
            if (cidx & 255) == 0 {
                if let Some(dl) = deadline {
                    if Instant::now() >= dl {
                        return None;
                    }
                }
            }
            let mut drops: i64 = 0;
            let mut sum_sq_delta: i64 = 0; // sum(new_d^2 - old_d^2) = sum(-2*old_d + 1) when dropped!
            let mut pruned = false;

            for (pos, &t) in unsolved.iter().enumerate() {
                let md = match (global_max_depth, target_max_deps.get(t).copied()) {
                    (Some(x), Some(y)) => Some(x.min(y)),
                    (Some(x), None) => Some(x),
                    (None, Some(y)) if y < u16::MAX => Some(y),
                    _ => None,
                };
                if bp_reduces_by_one(
                    targets[t],
                    dists[t],
                    v,
                    d,
                    &base,
                    &bmap,
                    &pair_set,
                    pair_set_active,
                    &gates_only,
                    &gate_pairs,
                    md,
                    false,
                ) {
                    drops += 1;
                    let od = dists[t] as i64;
                    // new_d^2 - old_d^2 = 1 - 2*od
                    sum_sq_delta += 1 - 2 * od;
                }
                // 100% EXACT branch-and-bound early exit!
                if heuristic != GxorHeuristic::PaarNorm {
                    let rem_after = (n_unsolved - 1 - pos) as i64;
                    if drops + rem_after < best_drops {
                        pruned = true;
                        break;
                    }
                }
            }
            if pruned {
                continue;
            }

            let depth_bonus = if global_max_depth.is_some() { -(d as i64) * 8 } else { 0 };
            let (primary, secondary) = match heuristic {
                // TRUE Tan-Peyrin RNBP: uniform random over ALL pairs achieving max_drops (NO sum_sq filter!)
                GxorHeuristic::Rnbp => (drops, depth_bonus),
                // TRUE Tan-Peyrin A1: maximize sum(new_d^2) (= maximize sum_sq_delta) among max_drops!
                GxorHeuristic::A1 => (drops, sum_sq_delta + depth_bonus),
                // TRUE Tan-Peyrin A2: minimize sum(new_d^2) (= minimize sum_sq_delta) among max_drops!
                GxorHeuristic::A2 => (drops, -sum_sq_delta + depth_bonus),
                // Paar/Norm hybrid
                GxorHeuristic::PaarNorm => {
                    let mut ov = 0i64;
                    for &t in &unsolved {
                        if (v.0 & targets[t].0) == v.0 {
                            ov += v.weight() as i64;
                        }
                    }
                    (drops * 4 + ov, sum_sq_delta + depth_bonus)
                }
            };

            if primary > best_drops || (primary == best_drops && secondary > best_secondary) {
                best_drops = primary;
                best_secondary = secondary;
                best_ties.clear();
                best_ties.push((a, b, v, d));
            } else if primary == best_drops && secondary == best_secondary {
                best_ties.push((a, b, v, d));
            }
        }

        let &(a, b, v, d) = &best_ties[rng.usize_range(best_ties.len())];
        let idx = base.len() as u16;
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        new_gates.push((lo, hi));

        // Update distances BEFORE adding `v` to base/pair_set!
        for &t in &unsolved {
            let md = match (global_max_depth, target_max_deps.get(t).copied()) {
                (Some(x), Some(y)) => Some(x.min(y)),
                (Some(x), None) => Some(x),
                (None, Some(y)) if y < u16::MAX => Some(y),
                _ => None,
            };
            if targets[t] == v && md.map_or(true, |lim| d <= lim) {
                out_idx[t] = Some(idx);
                dists[t] = 0;
                remaining -= 1;
            } else {
                while dists[t] > 1
                    && bp_reduces_by_one(
                        targets[t],
                        dists[t],
                        v,
                        d,
                        &base,
                        &bmap,
                        &pair_set,
                        pair_set_active,
                        &gates_only,
                        &gate_pairs,
                        md,
                        true,
                    )
                {
                    dists[t] -= 1;
                }
            }
        }

        if pair_set_active {
            if base.len() < 160 {
                for &prev in &base {
                    pair_set.insert(v.xor(prev));
                }
            } else {
                pair_set_active = false;
            }
        }
        if v.weight() > 1 {
            if gates_only.len() < 104 {
                for &pg in &gates_only {
                    gate_pairs.push(v.xor(pg));
                }
            }
            gates_only.push(v);
        }
        base.push(v);
        deps.push(d);
        bmap.insert(v, idx, d);
        if pair_set_active {
            for &t in &unsolved {
                if out_idx[t].is_none() && pair_set.contains(targets[t]) {
                    dists[t] = 1;
                }
            }
        }
    }

    let outs: Vec<u16> = out_idx.into_iter().map(|o| o.unwrap()).collect();
    Some((new_gates, outs))
}

/// Depth-bounded Backward Splitting Constructor (for minimum depth D_min = 3, 4, 5)
pub fn backward_split_construct(m: &Matrix, max_depth: usize, rng: &mut Rng) -> Option<GxorCircuit> {
    let n = m.cols;
    let mut gates: Vec<(u16, u16)> = Vec::new();
    let mut v_to_w: HashMap<BitVec, u16> = HashMap::new();
    let mut w_dep: Vec<u16> = Vec::new();
    for i in 0..n {
        v_to_w.insert(BitVec::unit(i), i as u16);
        w_dep.push(0);
    }

    fn build_rec(
        target: BitVec,
        d_lim: u16,
        n: usize,
        gates: &mut Vec<(u16, u16)>,
        v_to_w: &mut HashMap<BitVec, u16>,
        w_dep: &mut Vec<u16>,
        rng: &mut Rng,
    ) -> Option<u16> {
        if let Some(&w) = v_to_w.get(&target) {
            if w_dep[w as usize] <= d_lim {
                return Some(w);
            }
        }
        let wt = target.weight();
        if wt == 0 || (wt > (1u32 << d_lim)) {
            return None;
        }
        if wt == 1 {
            return Some(target.trailing_zeros() as u16);
        }
        if wt == 2 {
            let mut mk = target.0;
            let b1 = mk.trailing_zeros() as u16;
            mk &= mk - 1;
            let b2 = mk.trailing_zeros() as u16;
            let nw = (n + gates.len()) as u16;
            gates.push((b1, b2));
            w_dep.push(1);
            v_to_w.insert(target, nw);
            return Some(nw);
        }

        let half_cap = 1u32 << (d_lim - 1);
        let existing: Vec<(BitVec, u16)> = v_to_w
            .iter()
            .filter(|(_, &w)| w_dep[w as usize] < d_lim)
            .map(|(&v, &w)| (v, w))
            .collect();
        for &(va, wa) in &existing {
            let need = target.xor(va);
            if let Some(&wb) = v_to_w.get(&need) {
                if w_dep[wb as usize] < d_lim && wa != wb {
                    let nw = (n + gates.len()) as u16;
                    let (lo, hi) = if wa < wb { (wa, wb) } else { (wb, wa) };
                    gates.push((lo, hi));
                    let nd = 1 + w_dep[lo as usize].max(w_dep[hi as usize]);
                    w_dep.push(nd);
                    v_to_w.insert(target, nw);
                    return Some(nw);
                }
            }
        }

        let mut best_sc = 0u32;
        let mut sub_ties: Vec<(BitVec, u16)> = Vec::new();
        for &(va, wa) in &existing {
            if va.weight() >= 2 && (va.0 & target.0) == va.0 {
                let rem = target.xor(va);
                if rem.weight() <= half_cap && rem.weight() >= 1 {
                    let sc = va.weight();
                    if sc > best_sc {
                        best_sc = sc;
                        sub_ties.clear();
                        sub_ties.push((va, wa));
                    } else if sc == best_sc {
                        sub_ties.push((va, wa));
                    }
                }
            }
        }
        if !sub_ties.is_empty() {
            let (va, wa) = sub_ties[rng.usize_range(sub_ties.len())];
            let rem = target.xor(va);
            let wb = build_rec(rem, d_lim - 1, n, gates, v_to_w, w_dep, rng)?;
            let nw = (n + gates.len()) as u16;
            let (lo, hi) = if wa < wb { (wa, wb) } else { (wb, wa) };
            gates.push((lo, hi));
            let nd = 1 + w_dep[lo as usize].max(w_dep[hi as usize]);
            w_dep.push(nd);
            v_to_w.insert(target, nw);
            return Some(nw);
        }

        let mut bits = Vec::with_capacity(wt as usize);
        let mut mk = target.0;
        while mk != 0 {
            bits.push(mk.trailing_zeros() as usize);
            mk &= mk - 1;
        }
        rng.shuffle(&mut bits);
        let split = (wt / 2).max(wt - half_cap) as usize;
        let mut left = BitVec::ZERO;
        let mut right = BitVec::ZERO;
        for (i, &b) in bits.iter().enumerate() {
            if i < split {
                left.set(b);
            } else {
                right.set(b);
            }
        }
        let wl = build_rec(left, d_lim - 1, n, gates, v_to_w, w_dep, rng)?;
        let wr = build_rec(right, d_lim - 1, n, gates, v_to_w, w_dep, rng)?;
        let nw = (n + gates.len()) as u16;
        let (lo, hi) = if wl < wr { (wl, wr) } else { (wr, wl) };
        gates.push((lo, hi));
        let nd = 1 + w_dep[lo as usize].max(w_dep[hi as usize]);
        w_dep.push(nd);
        v_to_w.insert(target, nw);
        Some(nw)
    }

    let mut order: Vec<usize> = (0..m.rows).collect();
    rng.shuffle(&mut order);
    if rng.usize_range(2) == 0 {
        order.sort_by_key(|&r| std::cmp::Reverse(m.data[r].weight()));
    }
    let mut outputs = vec![0u16; m.rows];
    for r in order {
        let w = build_rec(m.data[r], max_depth as u16, n, &mut gates, &mut v_to_w, &mut w_dep, rng)?;
        outputs[r] = w;
    }
    let c = GxorCircuit { n_inputs: n, gates, outputs }.prune_and_cse();
    if c.depth() <= max_depth && c.verify(m).is_ok() {
        Some(c)
    } else {
        None
    }
}

/// Engine 1 Parallel 24-Thread g-XOR Constructor on BOTH M and M^T!
/// True Tan-Peyrin Diversity Portfolio: 8 RNBP + 8 A1 + 4 A2 + 4 PaarNorm!
pub fn parallel_construct_gxor(
    m: &Matrix,
    max_depth: Option<usize>,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> GxorCircuit {
    let mt = m.transpose();
    let square = m.rows == m.cols;
    let best_gates = AtomicUsize::new(usize::MAX);
    let best_circ: Mutex<Option<GxorCircuit>> = Mutex::new(None);
    let start = Instant::now();
    let budget = Duration::from_secs(seconds);

    std::thread::scope(|s| {
        for tid in 0..threads {
            let m_ref = m;
            let mt_ref = &mt;
            let bg_ref = &best_gates;
            let bc_ref = &best_circ;
            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 1).wrapping_mul(0x517CC1B727220A95)));
                let h = match tid % 6 {
                    0 | 1 => GxorHeuristic::Rnbp,
                    2 | 3 => GxorHeuristic::A1,
                    4 => GxorHeuristic::A2,
                    _ => GxorHeuristic::PaarNorm,
                };
                let mut iter = 0usize;
                while start.elapsed() < budget {
                    let use_t = square && (tid % 2 == 1) && max_depth.is_none();
                    let cur_m = if use_t { mt_ref } else { m_ref };
                    iter += 1;
                    let dl = Some(start + budget);

                    let cand_opt = if let Some(md) = max_depth {
                        if iter % 3 == 0 {
                            backward_split_construct(cur_m, md, &mut rng)
                        } else {
                            let init_b: Vec<BitVec> = (0..cur_m.cols).map(BitVec::unit).collect();
                            let init_d = vec![0u16; cur_m.cols];
                            let t_deps = vec![md as u16; cur_m.rows];
                            let cap = bg_ref.load(Ordering::Relaxed);
                            let cap_opt = if cap < usize::MAX { Some(cap + 2) } else { None };
                            bp_synthesize_subproblem(
                                cur_m.cols,
                                &init_b,
                                &init_d,
                                &cur_m.data,
                                &t_deps,
                                Some(md as u16),
                                h,
                                cap_opt,
                                dl,
                                &mut rng,
                            )
                            .map(|(g, o)| GxorCircuit { n_inputs: cur_m.cols, gates: g, outputs: o }.prune_and_cse())
                        }
                    } else {
                        let init_b: Vec<BitVec> = (0..cur_m.cols).map(BitVec::unit).collect();
                        let init_d = vec![0u16; cur_m.cols];
                        let t_deps = vec![u16::MAX; cur_m.rows];
                        let cap = bg_ref.load(Ordering::Relaxed);
                        let cap_opt = if cap < usize::MAX { Some(cap + 4) } else { None };
                        bp_synthesize_subproblem(
                            cur_m.cols,
                            &init_b,
                            &init_d,
                            &cur_m.data,
                            &t_deps,
                            None,
                            h,
                            cap_opt,
                            dl,
                            &mut rng,
                        )
                        .map(|(g, o)| GxorCircuit { n_inputs: cur_m.cols, gates: g, outputs: o }.prune_and_cse())
                    };

                    if let Some(mut c) = cand_opt {
                        if use_t {
                            c = c.constructive_transpose();
                        }
                        if let Ok(d) = c.verify(m_ref) {
                            if max_depth.map_or(true, |md| d <= md) {
                                let sz = c.gates.len();
                                let cur_best = bg_ref.load(Ordering::Relaxed);
                                if sz <= cur_best {
                                    let mut guard = bc_ref.lock().unwrap();
                                    let replace = match guard.as_ref() {
                                        None => true,
                                        Some(prev) => {
                                            sz < prev.gates.len()
                                                || (sz == prev.gates.len() && d < prev.depth())
                                        }
                                    };
                                    if replace {
                                        bg_ref.store(sz, Ordering::Relaxed);
                                        *guard = Some(c);
                                    }
                                }
                            }
                        }
                    }
                    if start.elapsed() >= budget && bg_ref.load(Ordering::Relaxed) < usize::MAX {
                        break;
                    }
                }
            });
        }
    });

    if let Some(best) = best_circ.into_inner().unwrap() {
        return best;
    }
    // Fast guaranteed fallback (balanced binary trees) if budget expired before any BP run completed
    let mut rng = Rng::new(seed ^ 0xDEADBEEF);
    let md_fallback = max_depth.unwrap_or(16).max(m.min_depth());
    backward_split_construct(m, md_fallback, &mut rng).expect("fallback construction failed")
}
