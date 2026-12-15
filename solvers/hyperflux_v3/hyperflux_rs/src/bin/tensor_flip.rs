//! G14: Ultra-Fast Pure-Rust F_2 Bilinear Tensor Flip-Graph Engine (`tensor_flip.rs`).
//!
//! Finds ultra-low-rank F_2 decompositions T = sum_{r=0}^{R-1} w_r (x) a_r (x) b_r
//! for arbitrary 3D binary tensors T in F_2^{D0 x D1 x D2} (up to 32 x 32 x 32):
//!   - (4+4) Kronecker Tensor (8 x 15 x 15) -> exact AD = 3 S-box synthesis (A = 22 + R)!
//!   - (5+3) Kronecker Tensor (8 x 31 x 7)  -> exact AD = 4 S-box synthesis (A = 30 + R)!
//!
//! Uses Kauers-Moosbauer (2022) exact F_2 flip-graph + instant 2-mode merge reduction +
//! controlled Plus-transition (+1 split) saddle escapes + parallel multi-start search +
//! 100% exact tensor equality verification before saving!

use std::env;
use std::fs;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Copy)]
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }
    #[inline(always)]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline(always)]
    fn usize(&mut self, n: usize) -> usize {
        (self.next_u64() as usize) % n
    }
}

/// Exact 3D binary tensor represented as flat bit-slices: `slice[i * d1 + a]` has bit `b` set iff T[i, a, b] == 1.
#[derive(Clone, PartialEq, Eq, Debug)]
struct Tensor3 {
    d0: usize,
    d1: usize,
    d2: usize,
    data: Vec<u32>,
}

impl Tensor3 {
    fn zeros(d0: usize, d1: usize, d2: usize) -> Self {
        Self {
            d0,
            d1,
            d2,
            data: vec![0u32; d0 * d1],
        }
    }
    fn add_term(&mut self, w: u32, a: u32, b: u32) {
        let mut wm = w;
        while wm != 0 {
            let i = wm.trailing_zeros() as usize;
            wm &= wm - 1;
            let row_off = i * self.d1;
            let mut am = a;
            while am != 0 {
                let j = am.trailing_zeros() as usize;
                am &= am - 1;
                self.data[row_off + j] ^= b;
            }
        }
    }
    fn from_terms(d0: usize, d1: usize, d2: usize, terms: &[(u32, u32, u32)]) -> Self {
        let mut t = Self::zeros(d0, d1, d2);
        for &(w, a, b) in terms {
            t.add_term(w, a, b);
        }
        t
    }
}

/// Compact SoA decomposition state (fits entirely in L1 cache for R <= 140!).
#[derive(Clone)]
struct Decomp {
    w: Vec<u32>,
    a: Vec<u32>,
    b: Vec<u32>,
}

impl Decomp {
    fn from_terms(terms: &[(u32, u32, u32)]) -> Self {
        let mut d = Self {
            w: Vec::with_capacity(terms.len() + 4),
            a: Vec::with_capacity(terms.len() + 4),
            b: Vec::with_capacity(terms.len() + 4),
        };
        for &(wi, ai, bi) in terms {
            if wi != 0 && ai != 0 && bi != 0 {
                d.w.push(wi);
                d.a.push(ai);
                d.b.push(bi);
            }
        }
        d.reduce_all();
        d
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.w.len()
    }

    fn to_terms(&self) -> Vec<(u32, u32, u32)> {
        (0..self.w.len())
            .map(|i| (self.w[i], self.a[i], self.b[i]))
            .collect()
    }

    #[inline(always)]
    fn swap_rem(&mut self, idx: usize) {
        self.w.swap_remove(idx);
        self.a.swap_remove(idx);
        self.b.swap_remove(idx);
    }

    /// Exhaustively collapse any zero term or 2-mode duplicate pair `(i, j)`.
    #[inline]
    fn reduce_all(&mut self) -> bool {
        let mut reduced = false;
        'outer: loop {
            let n = self.w.len();
            for i in 0..n {
                if self.w[i] == 0 || self.a[i] == 0 || self.b[i] == 0 {
                    self.swap_rem(i);
                    reduced = true;
                    continue 'outer;
                }
            }
            for i in 0..n {
                let (wi, ai, bi) = (self.w[i], self.a[i], self.b[i]);
                for j in (i + 1)..n {
                    let mw = wi == self.w[j];
                    let ma = ai == self.a[j];
                    let mb = bi == self.b[j];
                    let eq = (mw as u8) + (ma as u8) + (mb as u8);
                    if eq >= 2 {
                        if !mw {
                            self.w[i] ^= self.w[j];
                        } else if !ma {
                            self.a[i] ^= self.a[j];
                        } else {
                            self.b[i] ^= self.b[j];
                        }
                        self.swap_rem(j);
                        reduced = true;
                        continue 'outer;
                    }
                }
            }
            break;
        }
        reduced
    }

    /// Targeted fast check after modifying indices `p` and `q` (avoids O(R^2) scan on non-reducing flips!).
    #[inline]
    fn reduce_after_flip(&mut self, p: usize, q: usize) -> bool {
        if self.w[p] == 0
            || self.a[p] == 0
            || self.b[p] == 0
            || self.w[q] == 0
            || self.a[q] == 0
            || self.b[q] == 0
        {
            return self.reduce_all();
        }
        let n = self.w.len();
        for &idx in &[p, q] {
            let (wi, ai, bi) = (self.w[idx], self.a[idx], self.b[idx]);
            for j in 0..n {
                if j == idx {
                    continue;
                }
                let eq = ((wi == self.w[j]) as u8)
                    + ((ai == self.a[j]) as u8)
                    + ((bi == self.b[j]) as u8);
                if eq >= 2 {
                    return self.reduce_all();
                }
            }
        }
        false
    }

    /// Execute one random flip move along a randomly chosen shared mode (fast L1 scan).
    #[inline]
    fn random_flip(&mut self, rng: &mut Rng, pairs_buf: &mut Vec<(u16, u16, u8)>) -> bool {
        let n = self.w.len();
        if n < 2 {
            return false;
        }
        // Pick a random mode first (0=w, 1=a, 2=b) and scan all matching pairs on that mode!
        // If empty, scan all 3 modes.
        let m0 = rng.usize(3) as u8;
        pairs_buf.clear();
        for off in 0..3u8 {
            let mode = (m0 + off) % 3;
            let arr: &[u32] = match mode {
                0 => &self.w,
                1 => &self.a,
                _ => &self.b,
            };
            for i in 0..n {
                let vi = unsafe { *arr.get_unchecked(i) };
                for j in (i + 1)..n {
                    if unsafe { *arr.get_unchecked(j) } == vi {
                        pairs_buf.push((i as u16, j as u16, mode));
                    }
                }
            }
            if !pairs_buf.is_empty() {
                break;
            }
        }
        if pairs_buf.is_empty() {
            return false;
        }
        let (iu, ju, mode) = pairs_buf[rng.usize(pairs_buf.len())];
        let (i, j) = if (rng.next_u64() & 1) == 0 {
            (iu as usize, ju as usize)
        } else {
            (ju as usize, iu as usize)
        };
        let orient = (rng.next_u64() & 1) == 0;
        match mode {
            0 => {
                // w[i] == w[j]: (a[i], b[i]) + (a[j], b[j])
                if orient {
                    self.a[i] ^= self.a[j];
                    self.b[j] ^= self.b[i];
                } else {
                    self.b[i] ^= self.b[j];
                    self.a[j] ^= self.a[i];
                }
            }
            1 => {
                // a[i] == a[j]
                if orient {
                    self.w[i] ^= self.w[j];
                    self.b[j] ^= self.b[i];
                } else {
                    self.b[i] ^= self.b[j];
                    self.w[j] ^= self.w[i];
                }
            }
            _ => {
                // b[i] == b[j]
                if orient {
                    self.w[i] ^= self.w[j];
                    self.a[j] ^= self.a[i];
                } else {
                    self.a[i] ^= self.a[j];
                    self.w[j] ^= self.w[i];
                }
            }
        }
        self.reduce_after_flip(i, j)
    }

    /// Exact Kauers-Moosbauer Plus-Transition (+1 term split):
    /// Replaces (wi,ai,bi) + (wj,aj,bj) with 3 equivalent terms creating 3 new shared factors!
    fn plus_transition(&mut self, rng: &mut Rng) {
        let n = self.w.len();
        if n < 2 {
            return;
        }
        let i = rng.usize(n);
        let mut j = rng.usize(n - 1);
        if j >= i {
            j += 1;
        }
        let (wi, ai, bi) = (self.w[i], self.a[i], self.b[i]);
        let (wj, aj, bj) = (self.w[j], self.a[j], self.b[j]);
        // 6 exact identities (permutations of modes):
        let perm = rng.usize(6);
        let (t1, t2, t3) = match perm {
            0 => ((wi ^ wj, ai, bi), (wj, ai ^ aj, bi), (wj, aj, bi ^ bj)),
            1 => ((wi ^ wj, ai, bi), (wj, ai, bi ^ bj), (wj, ai ^ aj, bj)),
            2 => ((wi, ai ^ aj, bi), (wi ^ wj, aj, bi), (wj, aj, bi ^ bj)),
            3 => ((wi, ai ^ aj, bi), (wi, aj, bi ^ bj), (wi ^ wj, aj, bj)),
            4 => ((wi, ai, bi ^ bj), (wi ^ wj, ai, bj), (wj, ai ^ aj, bj)),
            _ => ((wi, ai, bi ^ bj), (wi, ai ^ aj, bj), (wi ^ wj, aj, bj)),
        };
        self.w[i] = t1.0;
        self.a[i] = t1.1;
        self.b[i] = t1.2;
        self.w[j] = t2.0;
        self.a[j] = t2.1;
        self.b[j] = t2.2;
        self.w.push(t3.0);
        self.a.push(t3.1);
        self.b.push(t3.2);
        self.reduce_all();
    }
}

fn load_tensor_file(path: &str) -> (usize, usize, usize, Vec<(u32, u32, u32)>) {
    let txt = fs::read_to_string(path).expect("read input tensor");
    let mut lines = txt.lines().filter(|l| !l.trim().is_empty() && !l.trim().starts_with('#'));
    let hdr: Vec<usize> = lines
        .next()
        .expect("header")
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let (d0, d1, d2) = (hdr[0], hdr[1], hdr[2]);
    let mut terms = Vec::new();
    for ln in lines {
        let p: Vec<u32> = ln.split_whitespace().map(|s| s.parse().unwrap()).collect();
        if p.len() >= 3 {
            terms.push((p[0], p[1], p[2]));
        }
    }
    (d0, d1, d2, terms)
}

fn save_decomp(path: &str, d0: usize, d1: usize, d2: usize, terms: &[(u32, u32, u32)]) {
    let mut out = format!("{} {} {}\n", d0, d1, d2);
    for &(w, a, b) in terms {
        out.push_str(&format!("{} {} {}\n", w, a, b));
    }
    fs::write(path, out).expect("write output decomp");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("Usage: tensor_flip <in.txt> <out.txt> [--seconds 30] [--threads 4] [--seed 42]");
        std::process::exit(1);
    }
    let in_path = args[1].clone();
    let out_path = args[2].clone();
    let mut seconds = 30.0f64;
    let mut threads = 4usize;
    let mut seed = 20261215u64;
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            _ => { i += 1; }
        }
    }

    let (d0, d1, d2, init_terms) = load_tensor_file(&in_path);
    let target = Arc::new(Tensor3::from_terms(d0, d1, d2, &init_terms));
    let init_d = Decomp::from_terms(&init_terms);
    let init_r = init_d.len();
    assert_eq!(Tensor3::from_terms(d0, d1, d2, &init_d.to_terms()), *target, "Initial reduction mismatch!");

    println!(
        "[G14 TENSOR-FLIP] dim=({}x{}x{}) init_rank={} threads={} seconds={:.1}s",
        d0, d1, d2, init_r, threads, seconds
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
            let mut cur = Decomp::from_terms(&best_t_c.lock().unwrap());
            let mut pairs_buf: Vec<(u16, u16, u8)> = Vec::with_capacity(512);
            let mut local_flips: usize = 0;
            let mut stall: usize = 0;
            let mut plus_budget: usize = 0;
            let mut cur_best_local = cur.len();

            while Instant::now() < deadline {
                // Burst of 4096 flips before clock check
                for _ in 0..4096 {
                    local_flips += 1;
                    stall += 1;
                    let reduced = cur.random_flip(&mut rng, &mut pairs_buf);
                    if reduced {
                        let r = cur.len();
                        if r < cur_best_local {
                            cur_best_local = r;
                            stall = 0;
                            plus_budget = 0;
                            let prev_g = best_r_c.load(Ordering::Relaxed);
                            if r < prev_g {
                                let ts = cur.to_terms();
                                assert_eq!(Tensor3::from_terms(d0, d1, d2, &ts), *target_c, "EXACT VERIFY FAILED!");
                                let mut guard = best_t_c.lock().unwrap();
                                if r < best_r_c.load(Ordering::Relaxed) {
                                    best_r_c.store(r, Ordering::Relaxed);
                                    *guard = ts.clone();
                                    save_decomp(&out_c, d0, d1, d2, &ts);
                                    println!(
                                        "  *** [G14 NEW BEST RANK t={:6.2}s w={:02}] R = {} (delta=-{}) ***",
                                        t0.elapsed().as_secs_f64(),
                                        tid,
                                        r,
                                        init_r - r
                                    );
                                }
                            }
                        } else if r <= cur_best_local {
                            // Returned cleanly from Plus-transition!
                            plus_budget = 0;
                        }
                    }

                    // If stuck on a plateau, apply Plus-transition (+1) or reload global best!
                    let g_best = best_r_c.load(Ordering::Relaxed);
                    if cur.len() > g_best + 2 {
                        let ts = best_t_c.lock().unwrap().clone();
                        cur = Decomp::from_terms(&ts);
                        cur_best_local = cur.len();
                        stall = 0;
                        plus_budget = 0;
                    } else if cur.len() > cur_best_local {
                        plus_budget += 1;
                        if plus_budget >= 35_000 {
                            let ts = best_t_c.lock().unwrap().clone();
                            cur = Decomp::from_terms(&ts);
                            cur_best_local = cur.len();
                            stall = 0;
                            plus_budget = 0;
                        }
                    } else if stall >= 60_000 {
                        if rng.usize(10) < 7 && cur.len() <= g_best + 1 {
                            cur.plus_transition(&mut rng);
                            stall = 0;
                            plus_budget = 0;
                        } else {
                            let ts = best_t_c.lock().unwrap().clone();
                            cur = Decomp::from_terms(&ts);
                            cur_best_local = cur.len();
                            stall = 0;
                            plus_budget = 0;
                        }
                    }
                }
            }
            flips_c.fetch_add(local_flips, Ordering::Relaxed);
        }));
    }

    for h in handles {
        h.join().unwrap();
    }

    let final_ts = best_terms.lock().unwrap().clone();
    assert_eq!(Tensor3::from_terms(d0, d1, d2, &final_ts), *target, "FINAL VERIFY FAILED!");
    save_decomp(&out_path, d0, d1, d2, &final_ts);
    let el = t0.elapsed().as_secs_f64().max(1e-6);
    let tot = total_flips.load(Ordering::Relaxed);
    println!(
        "[G14 DONE] dim=({}x{}x{}) rank: {} -> {} (-{}) | elapsed={:.2}s | flips={} ({:.2}M/s total)",
        d0, d1, d2, init_r, final_ts.len(), init_r - final_ts.len(), el, tot, (tot as f64) / (el * 1e6)
    );
}
