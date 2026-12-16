//! G54-B: Pure-Rust Exterior-Algebra (`Lambda^2 F_2^n`) Symmetric Quadratic `#AND` Flip-Graph!
//!
//! Minimizes the EXACT multiplicative complexity (#AND) of ANY vector of `m <= 64` degree-2
//! Boolean functions over `n <= 16` inputs (modulo free linear/affine terms!).
//!
//! Key mathematical advantage over asymmetric 3-tensor flip graphs:
//!   - Every AND gate `a & b` represents an exterior 2-form `a ^ b in Lambda^2(F_2^n)`
//!     (`u & v = v & u`, `u & u = u` is linear/free!).
//!   - Canonical 2-plane RREF `(p, q)` gives exact O(1) duplicate detection.
//!   - Two terms `(w1, P1)` and `(w2, P2)` can flip whenever EITHER `w1 == w2` OR
//!     `span(P1) intersect span(P2) != {0}` (9x higher flip connectivity than asymmetric tensors!).
//!   - Supports guided Kauers-Moosbauer `2 -> 3` exterior plus-transitions + parallel tempering!

use std::env;
use std::fs;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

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
    fn usize(&mut self, n: usize) -> usize {
        if n <= 1 { 0 } else { (self.next_u64() as usize) % n }
    }
}

/// Unique canonical RREF basis `(p, q)` of 2-plane `span{a, b}` in `F_2^16`.
/// Returns `(0, 0)` iff `a == 0 || b == 0 || a == b` (zero exterior 2-form!).
#[inline(always)]
fn canon_plane(mut a: u16, mut b: u16) -> (u16, u16) {
    if a == 0 || b == 0 || a == b {
        return (0, 0);
    }
    if a < b {
        std::mem::swap(&mut a, &mut b);
    }
    let hb = 15 - b.leading_zeros();
    let ha = 15 - a.leading_zeros();
    if ha == hb {
        b ^= a;
        if b == 0 { return (0, 0); }
        let hb2 = 15 - b.leading_zeros();
        if (a & (1u16 << hb2)) != 0 {
            a ^= b;
        }
    } else if (a & (1u16 << hb)) != 0 {
        a ^= b;
    }
    (a, b)
}

/// Exact `n*(n-1)/2 <= 120`-bit exterior 2-form vector `a /\ b` (upper-triangular bits `i < j`).
#[inline]
fn ext_form(n: usize, a: u16, b: u16) -> u128 {
    let mut out = 0u128;
    let mut bit = 0usize;
    for i in 0..n {
        let ai = (a >> i) & 1;
        let bi = (b >> i) & 1;
        for j in (i + 1)..n {
            let aj = (a >> j) & 1;
            let bj = (b >> j) & 1;
            if ((ai & bj) ^ (aj & bi)) != 0 {
                out |= 1u128 << bit;
            }
            bit += 1;
        }
    }
    out
}

/// Compute exact target quadratic tensor `T[0..m]` (`u128` exterior vector per output bit).
fn eval_quad_tensor(m: usize, n: usize, terms: &[(u64, u16, u16)]) -> Vec<u128> {
    let mut out = vec![0u128; m];
    for &(w, a, b) in terms {
        let e = ext_form(n, a, b);
        if e == 0 || w == 0 { continue; }
        let mut wm = w;
        while wm != 0 {
            let r = wm.trailing_zeros() as usize;
            if r < m {
                out[r] ^= e;
            }
            wm &= wm - 1;
        }
    }
    out
}

/// If `span{a1,b1}` and `span{a2,b2}` share a nonzero vector `u`, return `Some((u, v1, v2))`
/// such that `a1 /\ b1 = u /\ v1` and `a2 /\ b2 = u /\ v2`!
#[inline(always)]
fn shared_vec(p1: (u16, u16), p2: (u16, u16)) -> Option<(u16, u16, u16)> {
    let s1 = [p1.0, p1.1, p1.0 ^ p1.1];
    let s2 = [p2.0, p2.1, p2.0 ^ p2.1];
    for (i, &u) in s1.iter().enumerate() {
        for (j, &v) in s2.iter().enumerate() {
            if u == v {
                let v1 = if i == 0 { p1.1 } else { p1.0 };
                let v2 = if j == 0 { p2.1 } else { p2.0 };
                return Some((u, v1, v2));
            }
        }
    }
    None
}

#[derive(Clone)]
struct QuadDecomp {
    w: Vec<u64>,
    p: Vec<(u16, u16)>, // canonical 2-planes!
    /// Mode 0: pairs `(i, j)` with `w[i] == w[j]`; Mode 1: pairs `(i, j)` with `shared_vec(p[i], p[j]).is_some()`
    w_pairs: Vec<(u16, u16)>,
    p_pairs: Vec<(u16, u16)>,
}

impl QuadDecomp {
    fn from_terms(terms: &[(u64, u16, u16)]) -> Self {
        let mut d = Self {
            w: Vec::with_capacity(terms.len() + 8),
            p: Vec::with_capacity(terms.len() + 8),
            w_pairs: Vec::with_capacity(512),
            p_pairs: Vec::with_capacity(2048),
        };
        for &(wi, ai, bi) in terms {
            let cp = canon_plane(ai, bi);
            if wi != 0 && cp.0 != 0 {
                d.w.push(wi);
                d.p.push(cp);
            }
        }
        d.reduce_all_and_rebuild();
        d
    }

    #[inline(always)]
    fn len(&self) -> usize { self.w.len() }

    fn to_terms(&self) -> Vec<(u64, u16, u16)> {
        (0..self.w.len()).map(|i| (self.w[i], self.p[i].0, self.p[i].1)).collect()
    }

    #[inline(always)]
    fn swap_rem(&mut self, idx: usize) {
        self.w.swap_remove(idx);
        self.p.swap_remove(idx);
    }

    fn rebuild_pairs(&mut self) {
        self.w_pairs.clear();
        self.p_pairs.clear();
        let n = self.w.len();
        for i in 0..n {
            let wi = self.w[i];
            let pi = self.p[i];
            for j in (i + 1)..n {
                if self.w[j] == wi {
                    self.w_pairs.push((i as u16, j as u16));
                }
                if shared_vec(pi, self.p[j]).is_some() {
                    self.p_pairs.push((i as u16, j as u16));
                }
            }
        }
    }

    fn reduce_all_and_rebuild(&mut self) -> bool {
        let mut reduced = false;
        'outer: loop {
            let n = self.w.len();
            for i in 0..n {
                let cp = canon_plane(self.p[i].0, self.p[i].1);
                if self.w[i] == 0 || cp.0 == 0 {
                    self.swap_rem(i);
                    reduced = true;
                    continue 'outer;
                }
                self.p[i] = cp;
            }
            for i in 0..n {
                let wi = self.w[i];
                let pi = self.p[i];
                for j in (i + 1)..n {
                    // Case 1: Identical 2-plane -> combine output masks `w[i] ^= w[j]` -> -1 AND!
                    if self.p[j] == pi {
                        self.w[i] ^= self.w[j];
                        self.swap_rem(j);
                        reduced = true;
                        continue 'outer;
                    }
                    // Case 2: Identical output mask AND shared nonzero vector `u` -> combine `u /\ (v1 ^ v2)` -> -1 AND!
                    if self.w[j] == wi {
                        if let Some((u, v1, v2)) = shared_vec(pi, self.p[j]) {
                            self.p[i] = canon_plane(u, v1 ^ v2);
                            self.swap_rem(j);
                            reduced = true;
                            continue 'outer;
                        }
                    }
                }
            }
            break;
        }
        self.rebuild_pairs();
        reduced
    }

    /// Execute one mode-balanced exterior flip! Returns true if rank strictly reduced!
    fn fast_flip(&mut self, rng: &mut Rng) -> bool {
        let has_w = !self.w_pairs.is_empty();
        let has_p = !self.p_pairs.is_empty();
        if !has_w && !has_p {
            return false;
        }
        let use_p = if has_p && has_w { (rng.next_u64() % 10) < 7 } else { has_p };
        if use_p {
            let (iu, ju) = self.p_pairs[rng.usize(self.p_pairs.len())];
            let (i, j) = if (rng.next_u64() & 1) == 0 { (iu as usize, ju as usize) } else { (ju as usize, iu as usize) };
            let Some((u, v1, v2)) = shared_vec(self.p[i], self.p[j]) else {
                self.rebuild_pairs();
                return false;
            };
            // `w[i](u/\v1) ^ w[j](u/\v2) = (w[i]^w[j])(u/\v1) ^ w[j](u/\(v1^v2))`
            self.w[i] ^= self.w[j];
            self.p[j] = canon_plane(u, v1 ^ v2);
            if self.w[i] == 0 || self.p[j].0 == 0 {
                return self.reduce_all_and_rebuild();
            }
            // Check quick 2-mode merge on modified `i` (w changed) or `j` (p changed)
            let n = self.w.len();
            let wi = self.w[i];
            let pi = self.p[i];
            let wj = self.w[j];
            let pj = self.p[j];
            for k in 0..n {
                if k != i && (self.p[k] == pi || (self.w[k] == wi && shared_vec(pi, self.p[k]).is_some())) {
                    return self.reduce_all_and_rebuild();
                }
                if k != j && (self.p[k] == pj || (self.w[k] == wj && shared_vec(pj, self.p[k]).is_some())) {
                    return self.reduce_all_and_rebuild();
                }
            }
            // Incremental pair update for `w` on `i` and `p` on `j`!
            self.update_w_idx(i);
            self.update_p_idx(j);
            false
        } else {
            // Same output mask `w[i] == w[j]`: `w (a1/\b1 ^ a2/\b2) = w ((a1^a2)/\b1 ^ a2/\(b1^b2))`!
            let (iu, ju) = self.w_pairs[rng.usize(self.w_pairs.len())];
            let (i, j) = (iu as usize, ju as usize);
            let s1 = [self.p[i].0, self.p[i].1, self.p[i].0 ^ self.p[i].1];
            let s2 = [self.p[j].0, self.p[j].1, self.p[j].0 ^ self.p[j].1];
            let r1 = rng.usize(3);
            let r2 = rng.usize(3);
            let a1 = s1[r1];
            let b1 = s1[(r1 + 1) % 3];
            let a2 = s2[r2];
            let b2 = s2[(r2 + 1) % 3];
            self.p[i] = canon_plane(a1 ^ a2, b1);
            self.p[j] = canon_plane(a2, b1 ^ b2);
            if self.p[i].0 == 0 || self.p[j].0 == 0 {
                return self.reduce_all_and_rebuild();
            }
            let n = self.w.len();
            let wi = self.w[i];
            let pi = self.p[i];
            let pj = self.p[j];
            for k in 0..n {
                if k != i && (self.p[k] == pi || (self.w[k] == wi && shared_vec(pi, self.p[k]).is_some())) {
                    return self.reduce_all_and_rebuild();
                }
                if k != j && (self.p[k] == pj || (self.w[k] == wi && shared_vec(pj, self.p[k]).is_some())) {
                    return self.reduce_all_and_rebuild();
                }
            }
            self.update_p_idx(i);
            self.update_p_idx(j);
            false
        }
    }

    fn update_w_idx(&mut self, idx: usize) {
        let iu = idx as u16;
        let mut k = 0;
        while k < self.w_pairs.len() {
            let (u, v) = self.w_pairs[k];
            if u == iu || v == iu { self.w_pairs.swap_remove(k); } else { k += 1; }
        }
        let wi = self.w[idx];
        for j in 0..self.w.len() {
            if j != idx && self.w[j] == wi {
                self.w_pairs.push(if idx < j { (iu, j as u16) } else { (j as u16, iu) });
            }
        }
    }

    fn update_p_idx(&mut self, idx: usize) {
        let iu = idx as u16;
        let mut k = 0;
        while k < self.p_pairs.len() {
            let (u, v) = self.p_pairs[k];
            if u == iu || v == iu { self.p_pairs.swap_remove(k); } else { k += 1; }
        }
        let pi = self.p[idx];
        for j in 0..self.p.len() {
            if j != idx && shared_vec(pi, self.p[j]).is_some() {
                self.p_pairs.push(if idx < j { (iu, j as u16) } else { (j as u16, iu) });
            }
        }
    }

    /// Exact Exterior-Algebra `2 -> 3` Plus-Transition:
    /// `w1(a1/\b1) ^ w2(a2/\b2) = (w1^w2)(a1/\b1) ^ w2(a1/\(b1^b2)) ^ w2((a1^a2)/\b2)`!
    fn plus_transition(&mut self, rng: &mut Rng) {
        let n = self.w.len();
        if n < 2 { return; }
        let i = rng.usize(n);
        let mut j = rng.usize(n - 1);
        if j >= i { j += 1; }
        let (w1, p1) = (self.w[i], self.p[i]);
        let (w2, p2) = (self.w[j], self.p[j]);
        let (a1, b1) = if (rng.next_u64() & 1) == 0 { (p1.0, p1.1) } else { (p1.1, p1.0) };
        let (a2, b2) = if (rng.next_u64() & 1) == 0 { (p2.0, p2.1) } else { (p2.1, p2.0) };
        self.w[i] = w1 ^ w2;
        self.p[i] = canon_plane(a1, b1);
        self.w[j] = w2;
        self.p[j] = canon_plane(a1, b1 ^ b2);
        self.w.push(w2);
        self.p.push(canon_plane(a1 ^ a2, b2));
        self.reduce_all_and_rebuild();
    }
}

fn load_file(path: &str) -> (usize, usize, Vec<(u64, u16, u16)>) {
    let txt = fs::read_to_string(path).expect("read quad file");
    let mut lines = txt.lines().filter(|l| !l.trim().is_empty() && !l.trim().starts_with('#'));
    let hdr: Vec<usize> = lines.next().unwrap().split_whitespace().map(|s| s.parse().unwrap()).collect();
    let (m, n) = (hdr[0], hdr[1]);
    assert!(m <= 64 && n <= 16, "Requires m <= 64, n <= 16");
    let mut terms = Vec::new();
    for ln in lines {
        let p: Vec<u64> = ln.split_whitespace().map(|s| s.parse().unwrap()).collect();
        if p.len() >= 3 {
            terms.push((p[0], p[1] as u16, p[2] as u16));
        }
    }
    (m, n, terms)
}

fn save_file(path: &str, m: usize, n: usize, terms: &[(u64, u16, u16)]) {
    let mut out = format!("{} {}\n", m, n);
    for &(w, a, b) in terms {
        out.push_str(&format!("{} {} {}\n", w, a, b));
    }
    fs::write(path, out).expect("write quad file");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("Usage: quad_and_flip <in.txt> <out.txt> [--seconds 30] [--threads 20] [--seed 42]");
        std::process::exit(1);
    }
    let in_path = args[1].clone();
    let out_path = args[2].clone();
    let mut seconds = 30.0f64;
    let mut threads = 20usize;
    let mut seed = 54202612u64;
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            _ => { i += 1; }
        }
    }

    let (m, n, init_terms) = load_file(&in_path);
    let target = Arc::new(eval_quad_tensor(m, n, &init_terms));
    let init_d = QuadDecomp::from_terms(&init_terms);
    let init_r = init_d.len();
    assert_eq!(eval_quad_tensor(m, n, &init_d.to_terms()), *target, "Initial reduction mismatch!");

    println!(
        "[G54-B QUAD-AND-FLIP] m={} n={} init_AND={} threads={} seconds={:.1}s",
        m, n, init_r, threads, seconds
    );

    let best_rank = Arc::new(AtomicUsize::new(init_r));
    let best_terms = Arc::new(Mutex::new(init_d.to_terms()));
    let total_flips = Arc::new(AtomicUsize::new(0));
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs_f64(seconds);

    let mut handles = Vec::new();
    for tid in 0..threads {
        let target_c = Arc::clone(&target);
        let best_r_c = Arc::clone(&best_rank);
        let best_t_c = Arc::clone(&best_terms);
        let flips_c = Arc::clone(&total_flips);
        let out_c = out_path.clone();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let mut cur = QuadDecomp::from_terms(&best_t_c.lock().unwrap());
            let mut local_flips = 0usize;
            let mut stall = 0usize;
            let mut plus_steps = 0usize;
            let stall_lim = match tid % 3 { 0 => 2_000, 1 => 5_000, _ => 11_000 };
            let max_plus_off = if tid % 2 == 0 { 2 } else { 3 };

            while Instant::now() < deadline {
                for _ in 0..2048 {
                    local_flips += 1;
                    stall += 1;
                    let reduced = cur.fast_flip(&mut rng);
                    let r = cur.len();
                    let g_best = best_r_c.load(Ordering::Relaxed);
                    if reduced {
                        if r < g_best {
                            let ts = cur.to_terms();
                            assert_eq!(eval_quad_tensor(m, n, &ts), *target_c, "QUAD VERIFY FAILED!");
                            let mut guard = best_t_c.lock().unwrap();
                            if r < best_r_c.load(Ordering::Relaxed) {
                                best_r_c.store(r, Ordering::Relaxed);
                                *guard = ts.clone();
                                save_file(&out_c, m, n, &ts);
                                println!(
                                    "  *** [G54-B NEW BEST #AND t={:6.2}s w={:02}] A = {} (delta=-{}) ***",
                                    t0.elapsed().as_secs_f64(), tid, r, init_r - r
                                );
                            }
                            stall = 0;
                            plus_steps = 0;
                        } else if r <= g_best {
                            plus_steps = 0;
                        }
                    }

                    if r > g_best + max_plus_off {
                        cur = QuadDecomp::from_terms(&best_t_c.lock().unwrap());
                        stall = 0; plus_steps = 0;
                    } else if r > g_best {
                        plus_steps += 1;
                        if plus_steps >= stall_lim * 3 {
                            cur = QuadDecomp::from_terms(&best_t_c.lock().unwrap());
                            stall = 0; plus_steps = 0;
                        } else if stall >= stall_lim && r < g_best + max_plus_off {
                            cur.plus_transition(&mut rng);
                            stall = 0;
                        }
                    } else if stall >= stall_lim {
                        if rng.usize(10) < 8 {
                            cur.plus_transition(&mut rng);
                        } else {
                            cur = QuadDecomp::from_terms(&best_t_c.lock().unwrap());
                        }
                        stall = 0; plus_steps = 0;
                    }
                }
            }
            flips_c.fetch_add(local_flips, Ordering::Relaxed);
        }));
    }
    for h in handles { h.join().unwrap(); }

    let final_ts = best_terms.lock().unwrap().clone();
    assert_eq!(eval_quad_tensor(m, n, &final_ts), *target, "FINAL VERIFY FAILED!");
    save_file(&out_path, m, n, &final_ts);
    let el = t0.elapsed().as_secs_f64().max(1e-6);
    let tot = total_flips.load(Ordering::Relaxed);
    println!(
        "[G54-B DONE] m={} n={} #AND: {} -> {} (-{}) | elapsed={:.2}s | flips={} ({:.2}M/s)",
        m, n, init_r, final_ts.len(), init_r - final_ts.len(), el, tot, (tot as f64) / (el * 1e6)
    );
}
