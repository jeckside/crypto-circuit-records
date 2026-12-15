//! G16-v2: Pure-Rust Full-Cancellation Global g-XOR & Depth-Bounded d-XOR Synthesizer (`xiang_bp.rs`).
//!
//! Combines TWO mathematically rigorous cancellation-aware engines on arbitrary GF(2) matrices (n <= 128):
//!   1) `rnbp`: True Boyar-Peralta / Tan-Peyrin RNBP/A2 with EXACT residual-gate cancellation metric:
//!      For every target t_i, maintains a compact valid decomposition:
//!          t_i = (XOR_{g in used[i]} B[g]) ^ rem[i]
//!      with exact basis distance `dist[i] = |used[i]| + popcount(rem[i]) - 1`.
//!      When testing ANY candidate `s = B[u] ^ B[v]`, checks in O(|used[i]|) nanoseconds:
//!        (a) Direct cancellation add: `popcount(rem[i] ^ s) <= popcount(rem[i]) - 2` (multi-bit cancel!)
//!        (b) 1-for-1 gate replacement: `popcount(rem[i] ^ B[g] ^ s) < popcount(rem[i])`
//!        (c) 2-for-1 gate fusion: `B[g1] ^ B[g2] == s` (or `popcount(rem[i] ^ B[g1] ^ B[g2] ^ s) <= popcount(rem[i])`)
//!        (d) Exact `dist <= 3` lookup via incremental `in_base` & `pair_set`!
//!      Works on ARBITRARY rectangular m x n matrices, BOTH primal M and Tellegen-dual M^T, with
//!      optional depth cap `--cap D`!
//!   2) `xiang`: Cycle-free 4-Way Xiang-2020 cancellation row-reduction across `{M, M^T, M^{-1}, (M^{-1})^T}`
//!      with 2-step lookahead and guaranteed-termination weight reduction!

use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

#[derive(Clone, Copy)]
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self { Self(seed | 1) }
    #[inline(always)]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        self.0 = x; x
    }
    #[inline(always)]
    fn usize(&mut self, n: usize) -> usize { (self.next_u64() as usize) % n }
}

struct FlatSet128 {
    keys: Vec<u128>,
    mask: usize,
    len: usize,
}
impl FlatSet128 {
    fn new(cap_pow2: usize) -> Self {
        let cap = cap_pow2.next_power_of_two().max(256);
        Self { keys: vec![0u128; cap], mask: cap - 1, len: 0 }
    }
    #[inline(always)]
    fn hash(k: u128) -> usize {
        let h = ((k as u64) ^ ((k >> 64) as u64)).wrapping_mul(0x9E3779B97F4A7C15);
        (h ^ (h >> 30)) as usize
    }
    fn grow(&mut self) {
        let new_cap = self.keys.len() * 2;
        let old = std::mem::replace(&mut self.keys, vec![0u128; new_cap]);
        self.mask = new_cap - 1;
        self.len = 0;
        for k in old { if k != 0 { self.insert(k); } }
    }
    #[inline(always)]
    fn insert(&mut self, k: u128) -> bool {
        if k == 0 { return false; }
        if self.len * 2 >= self.keys.len() { self.grow(); }
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == 0 {
                unsafe { *self.keys.get_unchecked_mut(idx) = k; }
                self.len += 1;
                return true;
            }
            if cur == k { return false; }
            idx = (idx + 1) & self.mask;
        }
    }
    #[inline(always)]
    fn contains(&self, k: u128) -> bool {
        if k == 0 { return false; }
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == k { return true; }
            if cur == 0 { return false; }
            idx = (idx + 1) & self.mask;
        }
    }
}

#[derive(Clone)]
struct Matrix128 {
    rows: usize,
    cols: usize,
    row_masks: Vec<u128>,
}

impl Matrix128 {
    fn load(path: &Path) -> Self {
        let f = File::open(path).expect("open matrix");
        let mut lines: Vec<String> = Vec::new();
        for l in BufReader::new(f).lines() {
            let t = l.unwrap().trim().to_string();
            if !t.is_empty() && !t.starts_with('#') && !t.starts_with('%') {
                lines.push(t);
            }
        }
        let mut idx = 0;
        if lines[0] == "1" { idx = 1; }
        let c0 = lines[idx].replace(['[', ']', ','], " ");
        let t0: Vec<&str> = c0.split_whitespace().collect();
        let (m, n, ds) = if t0.len() == 2 && t0.iter().all(|x| x.chars().all(|c| c.is_ascii_digit())) {
            (t0[0].parse::<usize>().unwrap(), t0[1].parse::<usize>().unwrap(), idx + 1)
        } else {
            let nc = if t0.len() == 1 { t0[0].len() } else { t0.len() };
            (lines.len() - idx, nc, idx)
        };
        assert!(n <= 128, "cols > 128");
        let mut row_masks = Vec::with_capacity(m);
        for ln in &lines[ds..ds + m] {
            let cl = ln.replace(['[', ']', ','], " ");
            let toks: Vec<&str> = cl.split_whitespace().collect();
            let bits = if toks.len() == 1 && toks[0].len() == n { toks[0].to_string() } else { toks.concat() };
            let mut mask = 0u128;
            for (j, ch) in bits.bytes().enumerate() {
                if ch == b'1' { mask |= 1u128 << j; }
            }
            row_masks.push(mask);
        }
        Self { rows: m, cols: n, row_masks }
    }

    fn transpose(&self) -> Option<Self> {
        if self.rows > 128 { return None; }
        let mut t_rows = vec![0u128; self.cols];
        for (i, &rm) in self.row_masks.iter().enumerate() {
            let mut x = rm;
            while x != 0 {
                let j = x.trailing_zeros() as usize;
                t_rows[j] |= 1u128 << i;
                x &= x - 1;
            }
        }
        Some(Self { rows: self.cols, cols: self.rows, row_masks: t_rows })
    }

    fn invert(&self) -> Option<Self> {
        if self.rows != self.cols { return None; }
        let n = self.rows;
        let mut a = self.row_masks.clone();
        let mut inv: Vec<u128> = (0..n).map(|i| 1u128 << i).collect();
        for col in 0..n {
            let bit = 1u128 << col;
            let piv = (col..n).find(|&r| a[r] & bit != 0)?;
            a.swap(col, piv);
            inv.swap(col, piv);
            let ar = a[col];
            let ir = inv[col];
            for r in 0..n {
                if r != col && (a[r] & bit != 0) {
                    a[r] ^= ar;
                    inv[r] ^= ir;
                }
            }
        }
        Some(Self { rows: n, cols: n, row_masks: inv })
    }
}

#[derive(Clone)]
struct Circuit {
    n_in: usize,
    gates: Vec<(u16, u16)>,
    outputs: Vec<u16>,
    depth: usize,
}

impl Circuit {
    fn compact_and_verify(n_in: usize, mat: &Matrix128, gates: &[(u16, u16)], outputs: &[u16]) -> Option<Self> {
        let mut vals = vec![0u128; n_in + gates.len()];
        for i in 0..n_in { vals[i] = 1u128 << i; }
        for (gi, &(a, b)) in gates.iter().enumerate() {
            vals[n_in + gi] = vals[a as usize] ^ vals[b as usize];
        }
        if outputs.len() != mat.rows { return None; }
        for (i, &ow) in outputs.iter().enumerate() {
            if vals[ow as usize] != mat.row_masks[i] { return None; }
        }
        let mut live = vec![false; n_in + gates.len()];
        for &ow in outputs { live[ow as usize] = true; }
        for gi in (0..gates.len()).rev() {
            if live[n_in + gi] {
                let (a, b) = gates[gi];
                live[a as usize] = true;
                live[b as usize] = true;
            }
        }
        let mut remap = vec![u16::MAX; n_in + gates.len()];
        for i in 0..n_in { remap[i] = i as u16; }
        let mut ng = Vec::new();
        let mut nd = vec![0usize; n_in];
        for gi in 0..gates.len() {
            if live[n_in + gi] {
                let (a, b) = gates[gi];
                let na = remap[a as usize];
                let nb = remap[b as usize];
                let nw = (n_in + ng.len()) as u16;
                remap[n_in + gi] = nw;
                ng.push(if na < nb { (na, nb) } else { (nb, na) });
                nd.push(nd[na as usize].max(nd[nb as usize]) + 1);
            }
        }
        let no: Vec<u16> = outputs.iter().map(|&o| remap[o as usize]).collect();
        let depth = no.iter().map(|&o| nd[o as usize]).max().unwrap_or(0);
        Some(Self { n_in, gates: ng, outputs: no, depth })
    }

    fn dualize(&self, target_mat: &Matrix128) -> Option<Self> {
        let m_d = self.n_in;
        let n_d = self.outputs.len();
        let num_g = self.gates.len();
        let total_w = m_d + num_g;
        let mut contributors: Vec<Vec<u16>> = vec![Vec::new(); total_w];
        for (out_k, &ow) in self.outputs.iter().enumerate() {
            contributors[ow as usize].push(out_k as u16);
        }
        let mut dual_gates: Vec<(u16, u16)> = Vec::new();
        let mut dual_depth: Vec<usize> = vec![0; n_d];
        for gi in (0..num_g).rev() {
            let w = m_d + gi;
            let mut c = std::mem::take(&mut contributors[w]);
            if c.is_empty() { continue; }
            while c.len() > 1 {
                c.sort_unstable_by_key(|&x| dual_depth[x as usize]);
                let a = c.remove(0);
                let b = c.remove(0);
                let nw = (n_d + dual_gates.len()) as u16;
                dual_gates.push(if a < b { (a, b) } else { (b, a) });
                dual_depth.push(dual_depth[a as usize].max(dual_depth[b as usize]) + 1);
                c.push(nw);
            }
            let dw = c[0];
            let (pa, pb) = self.gates[gi];
            contributors[pa as usize].push(dw);
            contributors[pb as usize].push(dw);
        }
        let mut dual_outs: Vec<u16> = Vec::with_capacity(m_d);
        for i in 0..m_d {
            let mut c = std::mem::take(&mut contributors[i]);
            if c.is_empty() { return None; }
            while c.len() > 1 {
                c.sort_unstable_by_key(|&x| dual_depth[x as usize]);
                let a = c.remove(0);
                let b = c.remove(0);
                let nw = (n_d + dual_gates.len()) as u16;
                dual_gates.push(if a < b { (a, b) } else { (b, a) });
                dual_depth.push(dual_depth[a as usize].max(dual_depth[b as usize]) + 1);
                c.push(nw);
            }
            dual_outs.push(c[0]);
        }
        Self::compact_and_verify(n_d, target_mat, &dual_gates, &dual_outs)
    }

    fn save_slp(&self, path: &Path, comment: &str) {
        let mut s = format!(
            "# {}\nINPUTS {}\n",
            comment,
            (0..self.n_in).map(|i| format!("x{}", i)).collect::<Vec<_>>().join(" ")
        );
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            let sa = if (a as usize) < self.n_in { format!("x{}", a) } else { format!("t{}", a as usize - self.n_in) };
            let sb = if (b as usize) < self.n_in { format!("x{}", b) } else { format!("t{}", b as usize - self.n_in) };
            s.push_str(&format!("t{} = {} ^ {}\n", gi, sa, sb));
        }
        let outs: Vec<String> = self.outputs.iter().map(|&o| {
            if (o as usize) < self.n_in { format!("x{}", o) } else { format!("t{}", o as usize - self.n_in) }
        }).collect();
        s.push_str(&format!("OUTPUTS {}\n", outs.join(" ")));
        fs::write(path, s).expect("save slp");
    }
}

/// Cycle-free Xiang-2020 row reduction: returns elementary row ops `ops` (r_i ^= r_j) and final permutation `perm`
/// such that `E_k ... E_1 * mat = P` (where row `i` of `P` is `1 << perm[i]`).
fn xiang_reduce_ops(mat: &Matrix128, rng: &mut Rng, lookahead: bool) -> Option<(Vec<(u16, u16)>, Vec<u16>)> {
    let m = mat.rows;
    if m != mat.cols { return None; }
    let mut cur = mat.row_masks.clone();
    let mut ops: Vec<(u16, u16)> = Vec::with_capacity(m * 8);
    let mut cands: Vec<(usize, usize)> = Vec::with_capacity(64);
    let mut neutral_streak = 0usize;

    loop {
        let mut non_unit: Vec<usize> = Vec::with_capacity(m);
        for i in 0..m {
            if cur[i].count_ones() > 1 { non_unit.push(i); }
        }
        if non_unit.is_empty() { break; }

        let mut best_gain = 0i32;
        cands.clear();
        for &i in &non_unit {
            let ri = cur[i];
            let wi = ri.count_ones() as i32;
            for j in 0..m {
                if i == j { continue; }
                let x = ri ^ cur[j];
                if x == 0 { continue; }
                let gain = wi - (x.count_ones() as i32);
                if gain > best_gain {
                    best_gain = gain;
                    cands.clear();
                    cands.push((i, j));
                } else if gain == best_gain && gain > 0 {
                    cands.push((i, j));
                }
            }
        }

        if best_gain > 0 {
            neutral_streak = 0;
            let (bi, bj) = if lookahead && cands.len() > 1 {
                let mut best_sc = i32::MIN;
                let mut top: Vec<(usize, usize)> = Vec::new();
                let lim = cands.len().min(20);
                for ci in 0..lim {
                    let (i, j) = if cands.len() <= 20 { cands[ci] } else { cands[rng.usize(cands.len())] };
                    let new_ri = cur[i] ^ cur[j];
                    let nw = new_ri.count_ones() as i32;
                    let mut next_g = 0i32;
                    let mut sum_g = 0i32;
                    for &k in &non_unit {
                        if k == i { continue; }
                        let rk = cur[k];
                        let wk = rk.count_ones() as i32;
                        let g1 = wk - (rk ^ new_ri).count_ones() as i32;
                        if g1 > 0 { sum_g += g1; if g1 > next_g { next_g = g1; } }
                        let g2 = nw - (new_ri ^ rk).count_ones() as i32;
                        if g2 > next_g { next_g = g2; }
                    }
                    let sc = next_g * 50 + sum_g + (if nw == 2 { 25 } else { 0 });
                    if sc > best_sc { best_sc = sc; top.clear(); top.push((i, j)); }
                    else if sc == best_sc { top.push((i, j)); }
                }
                top[rng.usize(top.len())]
            } else {
                cands[rng.usize(cands.len())]
            };
            cur[bi] ^= cur[bj];
            ops.push((bi as u16, bj as u16));
        } else {
            // Try at most 1 neutral step that strictly unlocks a >= 1 cancellation; otherwise strictly clear a bit!
            let mut did_neutral = false;
            if neutral_streak < 1 {
                let mut best_u = 0i32;
                let mut neutral: Vec<(usize, usize)> = Vec::new();
                for &i in &non_unit {
                    let ri = cur[i];
                    let wi = ri.count_ones() as i32;
                    for j in 0..m {
                        if i == j { continue; }
                        let new_ri = ri ^ cur[j];
                        if new_ri == 0 || new_ri.count_ones() as i32 != wi { continue; }
                        let mut u = 0i32;
                        for &k in &non_unit {
                            if k == i { continue; }
                            let g1 = (cur[k].count_ones() as i32) - ((cur[k] ^ new_ri).count_ones() as i32);
                            if g1 > u { u = g1; }
                        }
                        if u > best_u { best_u = u; neutral.clear(); neutral.push((i, j)); }
                        else if u == best_u && u > 0 { neutral.push((i, j)); }
                    }
                }
                if best_u > 0 {
                    let (bi, bj) = neutral[rng.usize(neutral.len())];
                    cur[bi] ^= cur[bj];
                    ops.push((bi as u16, bj as u16));
                    neutral_streak += 1;
                    did_neutral = true;
                }
            }
            if !did_neutral {
                neutral_streak = 0;
                // Strict column-pivot elimination (monotonically eliminates 1 column per round -> GUARANTEED termination!)
                let mut unit_mask = 0u128;
                let mut unit_of_bit = [usize::MAX; 128];
                for j in 0..m {
                    if cur[j].count_ones() == 1 {
                        let b = cur[j].trailing_zeros() as usize;
                        unit_mask |= 1u128 << b;
                        unit_of_bit[b] = j;
                    }
                }
                let mut cleared = false;
                non_unit.sort_unstable_by_key(|&r| cur[r].count_ones());
                for &i in &non_unit {
                    let ov = cur[i] & unit_mask;
                    if ov != 0 {
                        let b = ov.trailing_zeros() as usize;
                        let j = unit_of_bit[b];
                        cur[i] ^= cur[j];
                        ops.push((i as u16, j as u16));
                        cleared = true;
                        break;
                    }
                }
                if !cleared {
                    let mut best_cnt = usize::MAX;
                    let mut best_rs: Vec<usize> = Vec::new();
                    for c in 0..m {
                        if (unit_mask >> c) & 1 != 0 { continue; }
                        let bit = 1u128 << c;
                        let mut cnt = 0usize;
                        for &i in &non_unit { if cur[i] & bit != 0 { cnt += 1; } }
                        if cnt >= 2 && cnt < best_cnt {
                            best_cnt = cnt;
                            best_rs.clear();
                            for &i in &non_unit { if cur[i] & bit != 0 { best_rs.push(i); } }
                        }
                    }
                    if best_rs.len() < 2 { return None; }
                    best_rs.sort_unstable_by_key(|&r| cur[r].count_ones());
                    let piv = best_rs[0];
                    for &r in &best_rs[1..] {
                        cur[r] ^= cur[piv];
                        ops.push((r as u16, piv as u16));
                    }
                }
            }
        }
        if ops.len() > m * 20 { return None; }
    }
    let perm: Vec<u16> = (0..m).map(|i| cur[i].trailing_zeros() as u16).collect();
    Some((ops, perm))
}

/// Build circuit for `mat` from `E_k ... E_1 * mat = P` (reverse order of ops)!
fn run_xiang_forward(mat: &Matrix128, rng: &mut Rng, lookahead: bool) -> Option<Circuit> {
    let m = mat.rows;
    let (ops, perm) = xiang_reduce_ops(mat, rng, lookahead)?;
    let mut wire = perm;
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(ops.len());
    for &(i, j) in ops.iter().rev() {
        let wa = wire[i as usize];
        let wb = wire[j as usize];
        let nid = (m + gates.len()) as u16;
        gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
        wire[i as usize] = nid;
    }
    Circuit::compact_and_verify(m, mat, &gates, &wire)
}

/// Build circuit for `target_mat` from reducing `inv_mat = target_mat^{-1}` (`F_k ... F_1 * M^{-1} = P => M = P^{-1} F_k ... F_1`, forward order!)
fn run_xiang_inverse(target_mat: &Matrix128, inv_mat: &Matrix128, rng: &mut Rng, lookahead: bool) -> Option<Circuit> {
    let m = target_mat.rows;
    let (ops, perm) = xiang_reduce_ops(inv_mat, rng, lookahead)?;
    // Apply F_1, F_2, ..., F_k directly to inputs x_0..x_{m-1}!
    let mut wire: Vec<u16> = (0..m as u16).collect();
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(ops.len());
    for &(i, j) in &ops {
        let wa = wire[i as usize];
        let wb = wire[j as usize];
        let nid = (m + gates.len()) as u16;
        gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
        wire[i as usize] = nid;
    }
    // Output k is wire[row] where perm[row] == k (i.e. P^{-1})!
    let mut outs = vec![0u16; m];
    for (row, &col_k) in perm.iter().enumerate() {
        outs[col_k as usize] = wire[row];
    }
    Circuit::compact_and_verify(m, target_mat, &gates, &outs)
}

/// Evaluate exact new distance for target `i` given current decomposition `(used, rem)` and candidate gate `s`!
/// Returns `(new_dist, kind)` where kind encodes how to update `(used, rem)` if committed!
#[inline]
fn eval_target_cancel(
    ti: u128,
    cur_d: usize,
    used: &[u16],
    rem: u128,
    s: u128,
    base: &[u128],
    in_base: &FlatSet128,
    pair_set: &FlatSet128,
) -> usize {
    if cur_d == 0 { return 0; }
    if ti == s { return 0; }
    let x = ti ^ s;
    if cur_d == 1 { return 1; }
    if cur_d == 2 {
        return if in_base.contains(x) { 1 } else { 2 };
    }
    if cur_d == 3 {
        if in_base.contains(x) { return 1; }
        if pair_set.contains(x) { return 2; }
        return 3;
    }

    let ulen = used.len();
    let mut best_d = cur_d;

    // 0) Direct input-basis cancellation against full target `ti ^ s` (`r = 1` gate `s` + `popcount(x)` inputs!)
    let d_raw = x.count_ones() as usize;
    if d_raw < best_d { best_d = d_raw; }

    // 1) Add `s` to `used`: `new_rem = rem ^ s`, cost = `(ulen + 1) + popcount(rem ^ s) - 1 = ulen + popcount(rem ^ s)`
    let d_add = ulen + ((rem ^ s).count_ones() as usize);
    if d_add < best_d { best_d = d_add; }

    // 2) Replace 1 existing gate `g` in `used` by `s`: cost = `ulen + popcount(rem ^ B[g] ^ s) - 1`
    for &g in used {
        let nr = rem ^ base[g as usize] ^ s;
        let d_rep = ulen + (nr.count_ones() as usize) - 1;
        if d_rep < best_d { best_d = d_rep; }
    }

    // 3) Replace 2 existing gates `(g1, g2)` in `used` by `s`: cost = `(ulen - 1) + popcount(rem ^ B[g1] ^ B[g2] ^ s) - 1`
    if ulen >= 2 {
        let lim = ulen.min(10);
        for a in 0..lim {
            let r1 = rem ^ base[used[a] as usize] ^ s;
            for b in (a + 1)..lim {
                let nr = r1 ^ base[used[b] as usize];
                let d_fuse = ulen - 1 + (nr.count_ones() as usize);
                if d_fuse - 1 < best_d { best_d = d_fuse - 1; }
            }
        }
    }
    best_d
}

/// Apply best cancellation update to `(used[i], rem[i], dist[i])` when gate `nid` (value `s`) is committed!
fn apply_target_cancel(
    ti: u128,
    cur_d: &mut usize,
    used: &mut Vec<u16>,
    rem: &mut u128,
    nid: u16,
    s: u128,
    base: &[u128],
    in_base: &FlatSet128,
    pair_set: &FlatSet128,
) -> bool {
    if *cur_d == 0 { return false; }
    if ti == s {
        *cur_d = 0;
        used.clear();
        used.push(nid);
        *rem = 0;
        return true;
    }
    let x = ti ^ s;
    if in_base.contains(x) {
        if let Some(p) = base.iter().position(|&b| b == x) {
            if 1 < *cur_d {
                *cur_d = 1;
                used.clear();
                used.push(nid);
                if p >= (base.len() - base.len()) { // always true; split input vs gate
                    used.push(p as u16);
                    *rem = 0;
                }
                return true;
            }
        }
    }
    if *cur_d == 3 && pair_set.contains(x) {
        *cur_d = 2;
        // Find pair (a, b) with base[a] ^ base[b] == x for exact witness!
        for a in 0..base.len() {
            let need = x ^ base[a];
            if in_base.contains(need) {
                if let Some(b) = base.iter().position(|&v| v == need) {
                    used.clear();
                    used.push(nid);
                    used.push(a as u16);
                    used.push(b as u16);
                    *rem = 0;
                    return true;
                }
            }
        }
        return true;
    }

    let ulen = used.len();
    let mut best_d = *cur_d;
    let mut best_mode: (u8, usize, usize, u128) = (0, 0, 0, *rem);

    let d_raw = x.count_ones() as usize;
    if d_raw < best_d {
        best_d = d_raw;
        best_mode = (1, 0, 0, x);
    }
    let nr_add = *rem ^ s;
    let d_add = ulen + (nr_add.count_ones() as usize);
    if d_add < best_d {
        best_d = d_add;
        best_mode = (2, 0, 0, nr_add);
    }
    for (idx, &g) in used.iter().enumerate() {
        let nr = *rem ^ base[g as usize] ^ s;
        let d_rep = ulen + (nr.count_ones() as usize) - 1;
        if d_rep < best_d {
            best_d = d_rep;
            best_mode = (3, idx, 0, nr);
        }
    }
    if ulen >= 2 {
        let lim = ulen.min(10);
        for a in 0..lim {
            let r1 = *rem ^ base[used[a] as usize] ^ s;
            for b in (a + 1)..lim {
                let nr = r1 ^ base[used[b] as usize];
                let d_fuse = ulen - 1 + (nr.count_ones() as usize) - 1;
                if d_fuse < best_d {
                    best_d = d_fuse;
                    best_mode = (4, a, b, nr);
                }
            }
        }
    }
    if best_mode.0 == 0 { return false; }
    *cur_d = best_d;
    *rem = best_mode.3;
    match best_mode.0 {
        1 => { used.clear(); used.push(nid); }
        2 => { used.push(nid); }
        3 => { used[best_mode.1] = nid; }
        4 => {
            let (a, b) = (best_mode.1, best_mode.2);
            used.remove(b);
            used[a] = nid;
        }
        _ => {}
    }
    true
}

/// Engine 2: True Full-Cancellation RNBP / A2 with O(|used|) cancellation scoring & optional depth cap!
fn run_rnbp_v2(mat: &Matrix128, rng: &mut Rng, depth_cap: usize, top_k: usize, norm_mode: u8) -> Option<Circuit> {
    let n = mat.cols;
    let m = mat.rows;
    let mut base: Vec<u128> = (0..n).map(|i| 1u128 << i).collect();
    let mut b_depth: Vec<usize> = vec![0; n];
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(m * 8);
    let mut in_base = FlatSet128::new(1024);
    let mut pair_set = FlatSet128::new(65536);

    for i in 0..n { in_base.insert(base[i]); }
    for i in 0..n {
        for j in (i + 1)..n { pair_set.insert(base[i] ^ base[j]); }
    }

    let mut dist: Vec<usize> = mat.row_masks.iter().map(|&r| {
        let w = r.count_ones() as usize;
        if w == 0 { 0 } else { w - 1 }
    }).collect();
    let mut used: Vec<Vec<u16>> = vec![Vec::new(); m];
    let mut rem: Vec<u128> = mat.row_masks.clone();
    let mut solved_wire: Vec<Option<u16>> = vec![None; m];
    for i in 0..m {
        if dist[i] == 0 && mat.row_masks[i] != 0 {
            solved_wire[i] = Some(mat.row_masks[i].trailing_zeros() as u16);
            rem[i] = 0;
        }
    }

    let commit = |u: usize,
                  v: usize,
                  base: &mut Vec<u128>,
                  b_depth: &mut Vec<usize>,
                  gates: &mut Vec<(u16, u16)>,
                  in_base: &mut FlatSet128,
                  pair_set: &mut FlatSet128,
                  dist: &mut [usize],
                  used: &mut [Vec<u16>],
                  rem: &mut [u128],
                  solved_wire: &mut [Option<u16>]| {
        let s = base[u] ^ base[v];
        let nid = base.len() as u16;
        let nd = b_depth[u].max(b_depth[v]) + 1;
        gates.push(if u < v { (u as u16, v as u16) } else { (v as u16, u as u16) });
        for &b in base.iter() { pair_set.insert(s ^ b); }
        base.push(s);
        b_depth.push(nd);
        in_base.insert(s);
        for i in 0..m {
            if dist[i] == 0 { continue; }
            if mat.row_masks[i] == s {
                dist[i] = 0;
                solved_wire[i] = Some(nid);
                used[i].clear();
                used[i].push(nid);
                rem[i] = 0;
            } else {
                apply_target_cancel(mat.row_masks[i], &mut dist[i], &mut used[i], &mut rem[i], nid, s, base, in_base, pair_set);
                if dist[i] == 0 { solved_wire[i] = Some(nid); }
            }
        }
    };

    let mut step = 0usize;
    let mut active_t: Vec<usize> = Vec::with_capacity(m);
    let mut cand_uv: Vec<(usize, usize)> = Vec::with_capacity(4096);
    let mut best_pairs: Vec<(i64, usize, usize)> = Vec::with_capacity(64);

    while dist.iter().any(|&d| d > 0) {
        step += 1;
        if step > m * 14 { return None; }

        // 1) Immediate free target solve (`dist[i] == 1`)!
        let mut free_op: Option<(usize, usize)> = None;
        for i in 0..m {
            if dist[i] == 1 {
                let ti = mat.row_masks[i];
                let mut best_d = usize::MAX;
                for u in 0..base.len() {
                    if b_depth[u] >= depth_cap { continue; }
                    let need = ti ^ base[u];
                    if in_base.contains(need) {
                        if let Some(v) = base.iter().position(|&b| b == need) {
                            let d = b_depth[u].max(b_depth[v]) + 1;
                            if d <= depth_cap && d < best_d {
                                best_d = d;
                                free_op = Some((u, v));
                            }
                        }
                    }
                }
                if free_op.is_some() { break; }
            }
        }
        if let Some((u, v)) = free_op {
            commit(u, v, &mut base, &mut b_depth, &mut gates, &mut in_base, &mut pair_set, &mut dist, &mut used, &mut rem, &mut solved_wire);
            continue;
        }

        // 2) Candidate pair selection (ALL pairs of active supports + recent cancellation pairs; full scan when |B| <= 180!)
        active_t.clear();
        for i in 0..m { if dist[i] > 0 { active_t.push(i); } }
        let blen = base.len();
        cand_uv.clear();
        let mut seen_s = FlatSet128::new(8192);

        if blen <= 150 {
            for u in 0..blen {
                if b_depth[u] + 1 >= depth_cap { continue; }
                for v in (u + 1)..blen {
                    if b_depth[v] + 1 >= depth_cap { continue; }
                    let s = base[u] ^ base[v];
                    if s != 0 && !in_base.contains(s) && seen_s.insert(s) {
                        cand_uv.push((u, v));
                    }
                }
            }
        } else {
            // Collect all pairs within every active target's `(used[i] U rem_bits[i])`!
            let mut terms: Vec<usize> = Vec::with_capacity(32);
            for &i in &active_t {
                terms.clear();
                for &g in &used[i] { terms.push(g as usize); }
                let mut x = rem[i];
                while x != 0 {
                    terms.push(x.trailing_zeros() as usize);
                    x &= x - 1;
                }
                for a in 0..terms.len() {
                    let u = terms[a];
                    if b_depth[u] + 1 >= depth_cap { continue; }
                    for b in (a + 1)..terms.len() {
                        let v = terms[b];
                        if b_depth[v] + 1 >= depth_cap { continue; }
                        let s = base[u] ^ base[v];
                        if s != 0 && !in_base.contains(s) && seen_s.insert(s) {
                            cand_uv.push((u, v));
                        }
                    }
                }
            }
            // Also sample 1000 recent cross-pairs for global cancellation discovery!
            let recent_start = blen.saturating_sub(96);
            for _ in 0..1000 {
                let u = recent_start + rng.usize(blen - recent_start);
                let v = rng.usize(blen);
                if u == v || b_depth[u].max(b_depth[v]) + 1 >= depth_cap { continue; }
                let s = base[u] ^ base[v];
                if s != 0 && !in_base.contains(s) && seen_s.insert(s) {
                    cand_uv.push((u, v));
                }
            }
        }

        best_pairs.clear();
        let mut min_top = i64::MIN;
        let keep_k = top_k.max(4);
        for &(u, v) in &cand_uv {
            let nd = b_depth[u].max(b_depth[v]) + 1;
            let s = base[u] ^ base[v];
            let mut delta = 0i64;
            let mut norm_sq = 0i64;
            let mut close_b = 0i64;
            for &i in &active_t {
                let di = dist[i];
                let ndi = eval_target_cancel(mat.row_masks[i], di, &used[i], rem[i], s, &base, &in_base, &pair_set);
                if ndi < di {
                    delta += (di - ndi) as i64;
                    if ndi == 1 { close_b += 40; }
                    else if ndi == 2 { close_b += 10; }
                }
                norm_sq += (ndi as i64) * (ndi as i64);
            }
            if delta == 0 { continue; }
            let depth_pen = if depth_cap <= 10 { -(nd as i64) * 5000 } else { -(nd as i64) * 5 };
            let sc = match norm_mode {
                0 => delta * 10_000_000 + norm_sq * 10 + depth_pen,
                1 => delta * 10_000_000 + close_b * 10_000 + norm_sq * 10 + depth_pen,
                _ => delta * 10_000_000 - norm_sq * 10 + depth_pen,
            };
            if sc > min_top || best_pairs.len() < keep_k {
                best_pairs.push((sc, u, v));
                if best_pairs.len() > keep_k * 3 {
                    best_pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                    best_pairs.truncate(keep_k);
                    min_top = best_pairs.last().unwrap().0;
                }
            }
        }

        if best_pairs.is_empty() {
            // Depth-safe fallback: pair two lowest-depth terms of highest-dist target!
            let ti = *active_t.iter().max_by_key(|&&i| dist[i]).unwrap();
            let mut terms: Vec<usize> = used[ti].iter().map(|&g| g as usize).collect();
            let mut x = rem[ti];
            while x != 0 { terms.push(x.trailing_zeros() as usize); x &= x - 1; }
            terms.sort_unstable_by_key(|&w| b_depth[w]);
            if terms.len() < 2 { return None; }
            let (u, v) = (terms[0], terms[1]);
            if b_depth[u].max(b_depth[v]) + 1 > depth_cap { return None; }
            commit(u, v, &mut base, &mut b_depth, &mut gates, &mut in_base, &mut pair_set, &mut dist, &mut used, &mut rem, &mut solved_wire);
        } else {
            best_pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
            let top_delta = best_pairs[0].0 / 10_000_000;
            let k = best_pairs.len().min(top_k.max(1));
            let valid_k = (0..k).take_while(|&idx| best_pairs[idx].0 / 10_000_000 >= top_delta).count().max(1);
            let (_, u, v) = best_pairs[rng.usize(valid_k)];
            commit(u, v, &mut base, &mut b_depth, &mut gates, &mut in_base, &mut pair_set, &mut dist, &mut used, &mut rem, &mut solved_wire);
        }
    }

    let outs: Vec<u16> = solved_wire.iter().map(|o| o.unwrap_or(0)).collect();
    let cc = Circuit::compact_and_verify(n, mat, &gates, &outs)?;
    if cc.depth > depth_cap { return None; }
    Some(cc)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("Usage: xiang_bp <mat.txt> <out.slp> [--mode both|xiang|rnbp] [--runs 40] [--cap 32] [--threads 4] [--seed 42] [--dump-dir dir]");
        std::process::exit(1);
    }
    let mat_p = Path::new(&args[1]);
    let out_p = Path::new(&args[2]);
    let mut mode = "both".to_string();
    let mut runs = 40usize;
    let mut cap = 32usize;
    let mut threads = 4usize;
    let mut seed = 20261215u64;
    let mut dump_dir: Option<PathBuf> = None;

    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" => { mode = args[i + 1].clone(); i += 2; }
            "--runs" => { runs = args[i + 1].parse().unwrap(); i += 2; }
            "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            "--dump-dir" => { dump_dir = Some(PathBuf::from(&args[i + 1])); i += 2; }
            _ => { i += 1; }
        }
    }

    let mat = Arc::new(Matrix128::load(mat_p));
    let mat_t = Arc::new(mat.transpose());
    let mat_inv = Arc::new(mat.invert());
    let mat_inv_t = Arc::new(mat_inv.as_ref().as_ref().and_then(|im| im.transpose()));
    let t0 = Instant::now();
    if let Some(ref d) = dump_dir { fs::create_dir_all(d).ok(); }

    let best: Arc<Mutex<Option<(usize, usize, String, Circuit)>>> = Arc::new(Mutex::new(None));
    let top_pool: Arc<Mutex<Vec<(usize, usize, String, Circuit)>>> = Arc::new(Mutex::new(Vec::new()));
    let next_idx = Arc::new(AtomicUsize::new(0));

    let mut handles = Vec::new();
    for tid in 0..threads {
        let mat_c = Arc::clone(&mat);
        let mat_tc = Arc::clone(&mat_t);
        let mat_ic = Arc::clone(&mat_inv);
        let mat_itc = Arc::clone(&mat_inv_t);
        let best_c = Arc::clone(&best);
        let pool_c = Arc::clone(&top_pool);
        let idx_c = Arc::clone(&next_idx);
        let mode_c = mode.clone();
        handles.push(thread::spawn(move || {
            loop {
                let job = idx_c.fetch_add(1, Ordering::Relaxed);
                if job >= runs { break; }
                let mut rng = Rng::new(seed ^ ((job as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)) ^ (tid as u64));
                let invertible = mat_ic.is_some();
                let do_xiang = (mode_c == "xiang" || (mode_c == "both" && (job % 2 == 0))) && invertible && cap >= 12;

                let (tag, res_opt) = if do_xiang {
                    let la = (job % 3) != 2;
                    match (job / 2) % 4 {
                        0 => ("xiang_M", run_xiang_forward(&mat_c, &mut rng, la)),
                        1 => {
                            let mt = mat_tc.as_ref().as_ref().unwrap();
                            ("xiang_Mt", run_xiang_forward(mt, &mut rng, la).and_then(|dc| dc.dualize(&mat_c)))
                        }
                        2 => {
                            let mi = mat_ic.as_ref().as_ref().unwrap();
                            ("xiang_Minv", run_xiang_inverse(&mat_c, mi, &mut rng, la))
                        }
                        _ => {
                            let mt = mat_tc.as_ref().as_ref().unwrap();
                            let mit = mat_itc.as_ref().as_ref().unwrap();
                            ("xiang_Minvt", run_xiang_inverse(mt, mit, &mut rng, la).and_then(|dc| dc.dualize(&mat_c)))
                        }
                    }
                } else {
                    let tk = match job % 4 { 0 => 1, 1 => 2, 2 => 3, _ => 4 };
                    let nm = (job / 4) as u8 % 3;
                    let use_dual = mat_tc.is_some() && ((job / 2) % 2 == 1);
                    if use_dual {
                        let mt = mat_tc.as_ref().as_ref().unwrap();
                        ("rnbp_dual", run_rnbp_v2(mt, &mut rng, cap, tk, nm).and_then(|dc| dc.dualize(&mat_c)))
                    } else {
                        ("rnbp_primal", run_rnbp_v2(&mat_c, &mut rng, cap, tk, nm))
                    }
                };

                if let Some(cc) = res_opt {
                    if cc.depth <= cap {
                        let g = cc.gates.len();
                        let d = cc.depth;
                        {
                            let mut guard = best_c.lock().unwrap();
                            if guard.as_ref().map_or(true, |b| (g, d) < (b.0, b.1)) {
                                *guard = Some((g, d, tag.to_string(), cc.clone()));
                            }
                        }
                        {
                            let mut pool = pool_c.lock().unwrap();
                            pool.push((g, d, tag.to_string(), cc));
                            if pool.len() > 24 {
                                pool.sort_by_key(|x| (x.0, x.1));
                                pool.truncate(12);
                            }
                        }
                    }
                }
            }
        }));
    }

    for h in handles { h.join().unwrap(); }
    let elapsed = t0.elapsed().as_secs_f64();

    let best_opt = best.lock().unwrap().clone();
    if let Some((bg, bd, btag, bcc)) = best_opt {
        bcc.save_slp(out_p, &format!("G16-v2 xiang_bp {} {}@{}", btag, bg, bd));
        if let Some(ref d) = dump_dir {
            let mut pool = top_pool.lock().unwrap().clone();
            pool.sort_by_key(|x| (x.0, x.1));
            for (k, (g, dp, tg, cc)) in pool.into_iter().take(8).enumerate() {
                cc.save_slp(&d.join(format!("g16_{:02}_{}_g{}_d{}.slp", k, tg, g, dp)), &format!("{} {}@{}", tg, g, dp));
            }
        }
        println!(
            "[G16-v2 XIANG_BP DONE] mat={}x{} runs={} cap={} | best={}@{} ({}) elapsed={:.2}s",
            mat.rows, mat.cols, runs, cap, bg, bd, btag, elapsed
        );
    } else {
        println!("[G16-v2 XIANG_BP DONE] mat={}x{} NO FEASIBLE CIRCUIT at cap={} elapsed={:.2}s", mat.rows, mat.cols, cap, elapsed);
    }
}
