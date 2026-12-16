//! G55-v2 `tensor_flip_v3`: High-Speed F_2 Bilinear Tensor Flip-Graph with:
//!   1. `u64` support for all 3 modes (supports up to 64x64x64 tensors!)
//!   2. O(1) `u128` Bitset 2-Step Triangle Lookahead when d1 <= 7 or d2 <= 7:
//!      immediately detects `a[i]^a[j] == a[k]` / `b[i]^b[j] == b[k]` to trigger instant bridge merges!
//!   3. Dual-Objective Sparsity Annealing `(R, weight_score)` where `weight_score = 4*sum(pop(w)) + sum(pop(a)) + sum(pop(b))`:
//!      reduces both bilinear tensor rank R (AND gates) AND output-matrix density (XOR gates in M_mid)!
//!   4. Parallel Tempering across 22 threads with diverse plus-horizons + periodic elite migration!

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

#[derive(Clone, PartialEq, Eq, Debug)]
struct Tensor3 {
    d0: usize,
    d1: usize,
    d2: usize,
    data: Vec<u64>,
}

impl Tensor3 {
    fn zeros(d0: usize, d1: usize, d2: usize) -> Self {
        Self { d0, d1, d2, data: vec![0u64; d0 * d1] }
    }
    fn add_term(&mut self, w: u64, a: u64, b: u64) {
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
    fn from_terms(d0: usize, d1: usize, d2: usize, terms: &[(u64, u64, u64)]) -> Self {
        let mut t = Self::zeros(d0, d1, d2);
        for &(w, a, b) in terms {
            t.add_term(w, a, b);
        }
        t
    }
}

#[derive(Clone)]
struct Decomp {
    w: Vec<u64>,
    a: Vec<u64>,
    b: Vec<u64>,
    pairs: [Vec<(u16, u16)>; 3],
    a_mask128: u128,
    b_mask128: u128,
    small_a: bool,
    small_b: bool,
    w_weight: usize,
}

impl Decomp {
    fn from_terms(terms: &[(u64, u64, u64)], d1: usize, d2: usize) -> Self {
        let mut d = Self {
            w: Vec::with_capacity(terms.len() + 8),
            a: Vec::with_capacity(terms.len() + 8),
            b: Vec::with_capacity(terms.len() + 8),
            pairs: [Vec::with_capacity(512), Vec::with_capacity(512), Vec::with_capacity(512)],
            a_mask128: 0,
            b_mask128: 0,
            small_a: d1 <= 7,
            small_b: d2 <= 7,
            w_weight: 0,
        };
        for &(wi, ai, bi) in terms {
            if wi != 0 && ai != 0 && bi != 0 {
                d.w.push(wi);
                d.a.push(ai);
                d.b.push(bi);
            }
        }
        d.reduce_all_and_rebuild();
        d
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.w.len()
    }

    fn sparsity_score(&self) -> usize {
        let mut s = 0usize;
        for i in 0..self.w.len() {
            s += 4 * (self.w[i].count_ones() as usize)
                + (self.a[i].count_ones() as usize)
                + (self.b[i].count_ones() as usize);
        }
        s
    }

    fn to_terms(&self) -> Vec<(u64, u64, u64)> {
        (0..self.w.len()).map(|i| (self.w[i], self.a[i], self.b[i])).collect()
    }

    #[inline(always)]
    fn swap_rem(&mut self, idx: usize) {
        self.w.swap_remove(idx);
        self.a.swap_remove(idx);
        self.b.swap_remove(idx);
    }

    fn rebuild_pairs(&mut self) {
        self.pairs[0].clear();
        self.pairs[1].clear();
        self.pairs[2].clear();
        self.a_mask128 = 0;
        self.b_mask128 = 0;
        self.w_weight = 0;
        let n = self.w.len();
        for i in 0..n {
            let (wi, ai, bi) = (self.w[i], self.a[i], self.b[i]);
            self.w_weight += wi.count_ones() as usize;
            if self.small_a && ai < 128 {
                self.a_mask128 |= 1u128 << ai;
            }
            if self.small_b && bi < 128 {
                self.b_mask128 |= 1u128 << bi;
            }
            for j in (i + 1)..n {
                if self.w[j] == wi {
                    self.pairs[0].push((i as u16, j as u16));
                }
                if self.a[j] == ai {
                    self.pairs[1].push((i as u16, j as u16));
                }
                if self.b[j] == bi {
                    self.pairs[2].push((i as u16, j as u16));
                }
            }
        }
    }

    fn reduce_all_and_rebuild(&mut self) -> bool {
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
                    if (mw as u8) + (ma as u8) + (mb as u8) >= 2 {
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
        self.rebuild_pairs();
        reduced
    }

    #[inline]
    fn update_mode_idx(&mut self, mode: usize, idx: usize) -> bool {
        let idx_u = idx as u16;
        let pv = &mut self.pairs[mode];
        let mut k = 0;
        while k < pv.len() {
            let (u, v) = unsafe { *pv.get_unchecked(k) };
            if u == idx_u || v == idx_u {
                pv.swap_remove(k);
            } else {
                k += 1;
            }
        }
        let n = self.w.len();
        let (wi, ai, bi) = (self.w[idx], self.a[idx], self.b[idx]);
        if self.small_a && mode == 1 && ai < 128 {
            self.a_mask128 |= 1u128 << ai;
        }
        if self.small_b && mode == 2 && bi < 128 {
            self.b_mask128 |= 1u128 << bi;
        }
        let mut merged = false;
        for j in 0..n {
            if j == idx {
                continue;
            }
            let mw = unsafe { *self.w.get_unchecked(j) } == wi;
            let ma = unsafe { *self.a.get_unchecked(j) } == ai;
            let mb = unsafe { *self.b.get_unchecked(j) } == bi;
            if (mw as u8) + (ma as u8) + (mb as u8) >= 2 {
                merged = true;
            }
            let hit = match mode {
                0 => mw,
                1 => ma,
                _ => mb,
            };
            if hit {
                let pair = if idx < j { (idx_u, j as u16) } else { (j as u16, idx_u) };
                self.pairs[mode].push(pair);
            }
        }
        merged
    }

    /// Targeted O(1)-filtered triangle lookahead flip: scans a small sample of matching pairs
    /// and prefers a flip whose resulting vector ALREADY exists in `a_mask128`/`b_mask128` OR reduces w_weight!
    #[inline]
    fn guided_flip(&mut self, rng: &mut Rng, sparse_bias: bool) -> bool {
        let mut avail = [0usize; 3];
        let mut na = 0usize;
        for m in 0..3 {
            if !self.pairs[m].is_empty() {
                avail[na] = m;
                na += 1;
            }
        }
        if na == 0 {
            return false;
        }
        let mode = avail[rng.usize(na)];
        let pv = &self.pairs[mode];
        let plen = pv.len();

        let trials = if sparse_bias || ((self.small_a || self.small_b) && plen > 4) { 4 } else { 1 };
        let mut best_choice = (0usize, 0usize, false);
        let mut best_sc = i32::MIN;

        for _ in 0..trials {
            let (iu, ju) = pv[rng.usize(plen)];
            let (i, j) = if (rng.next_u64() & 1) == 0 {
                (iu as usize, ju as usize)
            } else {
                (ju as usize, iu as usize)
            };
            let orient = (rng.next_u64() & 1) == 0;
            let mut sc = 0i32;

            match mode {
                0 => {
                    let (na_v, nb_v) = if orient {
                        (self.a[i] ^ self.a[j], self.b[j] ^ self.b[i])
                    } else {
                        (self.a[j] ^ self.a[i], self.b[i] ^ self.b[j])
                    };
                    if self.small_a && na_v < 128 && ((self.a_mask128 >> na_v) & 1) != 0 { sc += 8; }
                    if self.small_b && nb_v < 128 && ((self.b_mask128 >> nb_v) & 1) != 0 { sc += 8; }
                }
                1 => {
                    let (nw, nb_v, old_w) = if orient {
                        (self.w[i] ^ self.w[j], self.b[j] ^ self.b[i], self.w[i])
                    } else {
                        (self.w[j] ^ self.w[i], self.b[i] ^ self.b[j], self.w[j])
                    };
                    if self.small_b && nb_v < 128 && ((self.b_mask128 >> nb_v) & 1) != 0 { sc += 8; }
                    if sparse_bias {
                        sc += (old_w.count_ones() as i32) - (nw.count_ones() as i32);
                    }
                }
                _ => {
                    let (nw, na_v, old_w) = if orient {
                        (self.w[i] ^ self.w[j], self.a[j] ^ self.a[i], self.w[i])
                    } else {
                        (self.w[j] ^ self.w[i], self.a[i] ^ self.a[j], self.w[j])
                    };
                    if self.small_a && na_v < 128 && ((self.a_mask128 >> na_v) & 1) != 0 { sc += 8; }
                    if sparse_bias {
                        sc += (old_w.count_ones() as i32) - (nw.count_ones() as i32);
                    }
                }
            }
            if sc > best_sc {
                best_sc = sc;
                best_choice = (i, j, orient);
            }
        }

        let (i, j, orient) = best_choice;
        let old_wi = self.w[i].count_ones() as usize;
        let old_wj = self.w[j].count_ones() as usize;
        let (m1, m2) = match mode {
            0 => {
                if orient {
                    self.a[i] ^= self.a[j];
                    self.b[j] ^= self.b[i];
                    (1, 2)
                } else {
                    self.b[i] ^= self.b[j];
                    self.a[j] ^= self.a[i];
                    (2, 1)
                }
            }
            1 => {
                if orient {
                    self.w[i] ^= self.w[j];
                    self.b[j] ^= self.b[i];
                    (0, 2)
                } else {
                    self.b[i] ^= self.b[j];
                    self.w[j] ^= self.w[i];
                    (2, 0)
                }
            }
            _ => {
                if orient {
                    self.w[i] ^= self.w[j];
                    self.a[j] ^= self.a[i];
                    (0, 1)
                } else {
                    self.a[i] ^= self.a[j];
                    self.w[j] ^= self.w[i];
                    (1, 0)
                }
            }
        };
        let new_wi = self.w[i].count_ones() as usize;
        let new_wj = self.w[j].count_ones() as usize;
        self.w_weight = self.w_weight + new_wi + new_wj - old_wi - old_wj;

        if self.w[i] == 0
            || self.a[i] == 0
            || self.b[i] == 0
            || self.w[j] == 0
            || self.a[j] == 0
            || self.b[j] == 0
        {
            return self.reduce_all_and_rebuild();
        }
        let hit1 = self.update_mode_idx(m1, i);
        let hit2 = self.update_mode_idx(m2, j);
        if hit1 || hit2 {
            return self.reduce_all_and_rebuild();
        }
        false
    }

    /// Direct 3-Term Triangle Plus-Bridge (`a[i]^a[j] == a[k]` or `b[i]^b[j] == b[k]`):
    /// Actively searches for `(i, j)` whose XOR already hits an existing term `k` in `a` or `b`!
    fn triangle_plus_transition(&mut self, rng: &mut Rng) {
        let n = self.w.len();
        if n < 2 {
            return;
        }
        let mut best_ij = (0usize, 1usize, rng.usize(6));
        let mut best_sc = 0u32;
        for _ in 0..16 {
            let i = rng.usize(n);
            let mut j = rng.usize(n - 1);
            if j >= i {
                j += 1;
            }
            let wx = self.w[i] ^ self.w[j];
            let ax = self.a[i] ^ self.a[j];
            let bx = self.b[i] ^ self.b[j];
            let mut sc_w = 0u32;
            let mut sc_a = 0u32;
            let mut sc_b = 0u32;
            if self.small_a && ax < 128 && ((self.a_mask128 >> ax) & 1) != 0 {
                sc_a += 6;
            }
            if self.small_b && bx < 128 && ((self.b_mask128 >> bx) & 1) != 0 {
                sc_b += 6;
            }
            for k in 0..n {
                if self.w[k] == wx { sc_w += 5; }
                if self.a[k] == ax { sc_a += 4; }
                if self.b[k] == bx { sc_b += 4; }
                if self.a[k] == ax && self.b[k] == self.b[i] { sc_a += 25; }
                if self.b[k] == bx && self.a[k] == self.a[i] { sc_b += 25; }
            }
            let tot = sc_w + sc_a + sc_b + (64u32.saturating_sub(wx.count_ones() + ax.count_ones() + bx.count_ones()));
            if tot > best_sc {
                best_sc = tot;
                let perm = if sc_a >= sc_b && sc_a >= sc_w {
                    2 + rng.usize(2)
                } else if sc_b >= sc_w {
                    4 + rng.usize(2)
                } else {
                    rng.usize(2)
                };
                best_ij = (i, j, perm);
            }
        }
        let (i, j, perm) = best_ij;
        let (wi, ai, bi) = (self.w[i], self.a[i], self.b[i]);
        let (wj, aj, bj) = (self.w[j], self.a[j], self.b[j]);
        let (t1, t2, t3) = match perm {
            0 => ((wi ^ wj, ai, bi), (wj, ai ^ aj, bi), (wj, aj, bi ^ bj)),
            1 => ((wi ^ wj, ai, bi), (wj, ai, bi ^ bj), (wj, ai ^ aj, bj)),
            2 => ((wi, ai ^ aj, bi), (wi ^ wj, aj, bi), (wj, aj, bi ^ bj)),
            3 => ((wi, ai ^ aj, bi), (wi, aj, bi ^ bj), (wi ^ wj, aj, bj)),
            4 => ((wi, ai, bi ^ bj), (wi ^ wj, ai, bj), (wj, ai ^ aj, bj)),
            _ => ((wi, ai, bi ^ bj), (wi, ai ^ aj, bj), (wi ^ wj, aj, bj)),
        };
        self.w[i] = t1.0; self.a[i] = t1.1; self.b[i] = t1.2;
        self.w[j] = t2.0; self.a[j] = t2.1; self.b[j] = t2.2;
        self.w.push(t3.0); self.a.push(t3.1); self.b.push(t3.2);
        self.reduce_all_and_rebuild();
    }
}

fn load_tensor_file(path: &str) -> (usize, usize, usize, Vec<(u64, u64, u64)>) {
    let txt = fs::read_to_string(path).expect("read input tensor");
    let mut lines = txt.lines().filter(|l| !l.trim().is_empty() && !l.trim().starts_with('#'));
    let hdr: Vec<usize> = lines.next().unwrap().split_whitespace().map(|s| s.parse().unwrap()).collect();
    let (d0, d1, d2) = (hdr[0], hdr[1], hdr[2]);
    let mut terms = Vec::new();
    for ln in lines {
        let p: Vec<u64> = ln.split_whitespace().map(|s| s.parse().unwrap()).collect();
        if p.len() >= 3 {
            terms.push((p[0], p[1], p[2]));
        }
    }
    (d0, d1, d2, terms)
}

fn save_decomp(path: &str, d0: usize, d1: usize, d2: usize, terms: &[(u64, u64, u64)]) {
    let mut out = format!("{} {} {}\n", d0, d1, d2);
    for &(w, a, b) in terms {
        out.push_str(&format!("{} {} {}\n", w, a, b));
    }
    fs::write(path, out).expect("write output decomp");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("Usage: tensor_flip_v3 <in.txt> <out.txt> [--seconds 30] [--threads 4] [--seed 42] [--sparse]");
        std::process::exit(1);
    }
    let in_path = args[1].clone();
    let out_path = args[2].clone();
    let mut seconds = 30.0f64;
    let mut threads = 4usize;
    let mut seed = 20261215u64;
    let mut sparse_opt = false;
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            "--sparse" => { sparse_opt = true; i += 1; }
            _ => { i += 1; }
        }
    }

    let (d0, d1, d2, init_terms) = load_tensor_file(&in_path);
    let target = Arc::new(Tensor3::from_terms(d0, d1, d2, &init_terms));
    let init_d = Decomp::from_terms(&init_terms, d1, d2);
    let init_r = init_d.len();
    let init_sp = init_d.sparsity_score();
    assert_eq!(Tensor3::from_terms(d0, d1, d2, &init_d.to_terms()), *target, "Initial mismatch!");

    println!(
        "[G55-v3 TENSOR-FLIP] dim=({}x{}x{}) init_rank={} init_sp={} threads={} seconds={:.1}s sparse={}",
        d0, d1, d2, init_r, init_sp, threads, seconds, sparse_opt
    );

    let best_rank = Arc::new(AtomicUsize::new(init_r));
    let best_sp = Arc::new(AtomicUsize::new(init_sp));
    let best_terms = Arc::new(Mutex::new(init_d.to_terms()));
    let total_flips = Arc::new(AtomicUsize::new(0));
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs_f64(seconds);

    let mut handles = Vec::new();
    for tid in 0..threads {
        let target_c = Arc::clone(&target);
        let best_r_c = Arc::clone(&best_rank);
        let best_sp_c = Arc::clone(&best_sp);
        let best_t_c = Arc::clone(&best_terms);
        let flips_c = Arc::clone(&total_flips);
        let out_c = out_path.clone();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let mut cur = Decomp::from_terms(&best_t_c.lock().unwrap(), d1, d2);
            let mut local_flips: usize = 0;
            let mut stall: usize = 0;
            let mut plus_steps: usize = 0;
            // Half the workers focus on pure rank descent + triangle bridges; others include sparsity bias!
            let my_sparse = sparse_opt && (tid % 3 == 2);
            let stall_lim: usize = match tid % 4 {
                0 => 1_800,
                1 => 4_500,
                2 => 9_000,
                _ => 18_000,
            };
            let max_plus_off: usize = match tid % 3 {
                0 => 2,
                1 => 3,
                _ => 4,
            };

            while Instant::now() < deadline {
                for _ in 0..2048 {
                    local_flips += 1;
                    stall += 1;
                    let reduced = cur.guided_flip(&mut rng, my_sparse);
                    let r = cur.len();
                    let g_best = best_r_c.load(Ordering::Relaxed);
                    if reduced || (sparse_opt && r == g_best && (local_flips & 63) == 0) {
                        let sp = cur.sparsity_score();
                        let g_sp = best_sp_c.load(Ordering::Relaxed);
                        if r < g_best || (sparse_opt && r == g_best && sp + 8 < g_sp) {
                            let ts = cur.to_terms();
                            assert_eq!(Tensor3::from_terms(d0, d1, d2, &ts), *target_c, "EXACT VERIFY FAILED!");
                            let mut guard = best_t_c.lock().unwrap();
                            let cur_gr = best_r_c.load(Ordering::Relaxed);
                            let cur_gsp = best_sp_c.load(Ordering::Relaxed);
                            if r < cur_gr || (sparse_opt && r == cur_gr && sp < cur_gsp) {
                                let rank_drop = r < cur_gr;
                                best_r_c.store(r, Ordering::Relaxed);
                                best_sp_c.store(sp, Ordering::Relaxed);
                                *guard = ts.clone();
                                save_decomp(&out_c, d0, d1, d2, &ts);
                                if rank_drop {
                                    println!(
                                        "  *** [G55-v3 NEW BEST RANK t={:6.2}s w={:02}] R = {} (delta=-{}, sp={}) ***",
                                        t0.elapsed().as_secs_f64(),
                                        tid,
                                        r,
                                        init_r - r,
                                        sp
                                    );
                                }
                            }
                            if r < g_best {
                                stall = 0;
                                plus_steps = 0;
                            }
                        } else if r <= g_best {
                            plus_steps = 0;
                        }
                    }

                    if r > g_best + max_plus_off {
                        let ts = best_t_c.lock().unwrap().clone();
                        cur = Decomp::from_terms(&ts, d1, d2);
                        stall = 0;
                        plus_steps = 0;
                    } else if r > g_best {
                        plus_steps += 1;
                        if plus_steps >= stall_lim * 3 {
                            let ts = best_t_c.lock().unwrap().clone();
                            cur = Decomp::from_terms(&ts, d1, d2);
                            stall = 0;
                            plus_steps = 0;
                        } else if stall >= stall_lim && r < g_best + max_plus_off {
                            cur.triangle_plus_transition(&mut rng);
                            stall = 0;
                        }
                    } else if stall >= stall_lim {
                        if rng.usize(10) < 8 {
                            cur.triangle_plus_transition(&mut rng);
                        } else {
                            let ts = best_t_c.lock().unwrap().clone();
                            cur = Decomp::from_terms(&ts, d1, d2);
                        }
                        stall = 0;
                        plus_steps = 0;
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
    let final_sp = Decomp::from_terms(&final_ts, d1, d2).sparsity_score();
    println!(
        "[G55-v3 DONE] dim=({}x{}x{}) rank: {} -> {} (-{}) | sp: {} -> {} | elapsed={:.2}s | flips={} ({:.2}M/s total)",
        d0, d1, d2, init_r, final_ts.len(), init_r - final_ts.len(), init_sp, final_sp, el, tot, (tot as f64) / (el * 1e6)
    );
}
