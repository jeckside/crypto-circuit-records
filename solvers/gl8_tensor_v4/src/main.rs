//! G59 `gl8_tensor_v4`: Joint GL(8, F_2) Input-Basis Optimization + Generalized
//! `(3+3+2)` [32x7x7, AD<=4], `(4+2+2)` [32x15x3, AD<=4], and `(4+4)` [8x15x15, AD<=3]
//! Binary Tensor-Rank & Sparsity Synthesis Engine (Pure Rust, zero external crates).
//!
//! Algorithmic upgrades over v4 `tensor_flip_v3`:
//!   1. Joint GL(8, F_2) subspace decomposition explorer (`gl8-search`): screens thousands of
//!      invertible input bases A in GL(8, F_2) via 8-bit Fast Mobius Transform (<1 us) +
//!      evolutionary elementary row mutations + fast tensor-rank bursts + deep elite crush!
//!   2. Three exact hierarchical tensor architectures:
//!      - `332`: 32 x 7 x 7   -> AD <= 4, #AND = 33 + R
//!      - `422`: 32 x 15 x 3  -> AD <= 4, #AND = 37 + R  (tiny mode-2 dim=3!)
//!      - `44` :  8 x 15 x 15 -> AD <= 3, #AND = 22 + R  (ZERO c-mux -> direct AD=3!)
//!   3. Exact Deterministic 1-Flip-to-Merge Reduction Scanner (`try_direct_reduction`):
//!      exhaustively checks all matching pairs for instant `-1` rank collapses before random walks!
//!   4. Universal 256-bit `[u64; 4]` presence bitsets on ALL small modes (dim <= 8: covers
//!      mode-0 of 8x15x15, modes-1/2 of 32x7x7, mode-2 of 32x15x3) for O(1) triangle lookahead!
//!   5. Expanded 8-trial guided flips, 32-trial triangle plus-bridges, and `--sparse` output-matrix
//!      weight minimizer at fixed minimum rank R.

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

#[derive(Clone, Copy, Default)]
struct Bits256([u64; 4]);
impl Bits256 {
    #[inline(always)]
    fn clear(&mut self) {
        self.0 = [0; 4];
    }
    #[inline(always)]
    fn set(&mut self, v: u64) {
        if v < 256 {
            let idx = (v >> 6) as usize;
            self.0[idx] |= 1u64 << (v & 63);
        }
    }
    #[inline(always)]
    fn has(&self, v: u64) -> bool {
        if v < 256 {
            let idx = (v >> 6) as usize;
            ((self.0[idx] >> (v & 63)) & 1) != 0
        } else {
            false
        }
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
    masks: [Bits256; 3],
    small: [bool; 3],
    w_weight: usize,
}

impl Decomp {
    fn from_terms(terms: &[(u64, u64, u64)], d0: usize, d1: usize, d2: usize) -> Self {
        let mut d = Self {
            w: Vec::with_capacity(terms.len() + 10),
            a: Vec::with_capacity(terms.len() + 10),
            b: Vec::with_capacity(terms.len() + 10),
            pairs: [Vec::with_capacity(512), Vec::with_capacity(512), Vec::with_capacity(512)],
            masks: [Bits256::default(); 3],
            small: [d0 <= 8, d1 <= 8, d2 <= 8],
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
        self.masks[0].clear();
        self.masks[1].clear();
        self.masks[2].clear();
        self.w_weight = 0;
        let n = self.w.len();
        for i in 0..n {
            let (wi, ai, bi) = (self.w[i], self.a[i], self.b[i]);
            self.w_weight += wi.count_ones() as usize;
            if self.small[0] { self.masks[0].set(wi); }
            if self.small[1] { self.masks[1].set(ai); }
            if self.small[2] { self.masks[2].set(bi); }
            for j in (i + 1)..n {
                if self.w[j] == wi { self.pairs[0].push((i as u16, j as u16)); }
                if self.a[j] == ai { self.pairs[1].push((i as u16, j as u16)); }
                if self.b[j] == bi { self.pairs[2].push((i as u16, j as u16)); }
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
        if self.small[mode] {
            let v = match mode { 0 => wi, 1 => ai, _ => bi };
            self.masks[mode].set(v);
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
            let hit = match mode { 0 => mw, 1 => ma, _ => mb };
            if hit {
                let pair = if idx < j { (idx_u, j as u16) } else { (j as u16, idx_u) };
                self.pairs[mode].push(pair);
            }
        }
        merged
    }

    #[inline]
    fn apply_flip(&mut self, mode: usize, i: usize, j: usize, orient: bool) -> bool {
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

    /// G59 NEW: Exact Deterministic 1-Flip-to-Merge Scanner!
    /// Exhaustively inspects ALL matching pairs in all 3 modes; if ANY flip creates a term
    /// that collides on >=2 modes with an existing term `k` (guaranteed `-1` rank drop!), executes it immediately!
    fn try_direct_reduction(&mut self) -> bool {
        let n = self.w.len();
        for mode in 0..3 {
            let plen = self.pairs[mode].len();
            for pi in 0..plen {
                let (iu, ju) = self.pairs[mode][pi];
                let (i, j) = (iu as usize, ju as usize);
                match mode {
                    0 => {
                        let w0 = self.w[i];
                        let ax = self.a[i] ^ self.a[j];
                        let bx = self.b[i] ^ self.b[j];
                        let ha = !self.small[1] || self.masks[1].has(ax);
                        let hb = !self.small[2] || self.masks[2].has(bx);
                        if ha || hb {
                            for k in 0..n {
                                if k == i || k == j { continue; }
                                if ha && self.a[k] == ax {
                                    if self.w[k] == w0 || self.b[k] == self.b[i] {
                                        return self.apply_flip(0, i, j, true);
                                    }
                                    if self.b[k] == self.b[j] {
                                        return self.apply_flip(0, i, j, false);
                                    }
                                }
                                if hb && self.b[k] == bx {
                                    if self.w[k] == w0 || self.a[k] == self.a[j] {
                                        return self.apply_flip(0, i, j, true);
                                    }
                                    if self.a[k] == self.a[i] {
                                        return self.apply_flip(0, i, j, false);
                                    }
                                }
                            }
                        }
                    }
                    1 => {
                        let a0 = self.a[i];
                        let wx = self.w[i] ^ self.w[j];
                        let bx = self.b[i] ^ self.b[j];
                        let hw = !self.small[0] || self.masks[0].has(wx);
                        let hb = !self.small[2] || self.masks[2].has(bx);
                        if hw || hb {
                            for k in 0..n {
                                if k == i || k == j { continue; }
                                if hw && self.w[k] == wx {
                                    if self.a[k] == a0 || self.b[k] == self.b[i] {
                                        return self.apply_flip(1, i, j, true);
                                    }
                                    if self.b[k] == self.b[j] {
                                        return self.apply_flip(1, i, j, false);
                                    }
                                }
                                if hb && self.b[k] == bx {
                                    if self.a[k] == a0 || self.w[k] == self.w[j] {
                                        return self.apply_flip(1, i, j, true);
                                    }
                                    if self.w[k] == self.w[i] {
                                        return self.apply_flip(1, i, j, false);
                                    }
                                }
                            }
                        }
                    }
                    _ => {
                        let b0 = self.b[i];
                        let wx = self.w[i] ^ self.w[j];
                        let ax = self.a[i] ^ self.a[j];
                        let hw = !self.small[0] || self.masks[0].has(wx);
                        let ha = !self.small[1] || self.masks[1].has(ax);
                        if hw || ha {
                            for k in 0..n {
                                if k == i || k == j { continue; }
                                if hw && self.w[k] == wx {
                                    if self.b[k] == b0 || self.a[k] == self.a[i] {
                                        return self.apply_flip(2, i, j, true);
                                    }
                                    if self.a[k] == self.a[j] {
                                        return self.apply_flip(2, i, j, false);
                                    }
                                }
                                if ha && self.a[k] == ax {
                                    if self.b[k] == b0 || self.w[k] == self.w[j] {
                                        return self.apply_flip(2, i, j, true);
                                    }
                                    if self.w[k] == self.w[i] {
                                        return self.apply_flip(2, i, j, false);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        false
    }

    /// G67 NEW: Exhaustive 1-flip greedy `w`-weight reducer!
    /// Scans all `a`-matching and `b`-matching pairs for any flip that strictly lowers `popcount(w)`
    /// (directly slashing `M_mid` XOR gate count in `422` & `332` assemblies!).
    fn try_direct_w_drop(&mut self) -> bool {
        let mut best_gain = 0i32;
        let mut best_move: Option<(usize, usize, usize, bool)> = None;
        for mode in 1..=2 {
            for &(iu, ju) in &self.pairs[mode] {
                let i = iu as usize;
                let j = ju as usize;
                let wi = self.w[i];
                let wj = self.w[j];
                let wx = wi ^ wj;
                let cw = wx.count_ones() as i32;
                let g1 = (wi.count_ones() as i32) - cw;
                if g1 > best_gain {
                    best_gain = g1;
                    best_move = Some((mode, i, j, true));
                }
                let g2 = (wj.count_ones() as i32) - cw;
                if g2 > best_gain {
                    best_gain = g2;
                    best_move = Some((mode, i, j, false));
                }
            }
        }
        if let Some((mode, i, j, orient)) = best_move {
            self.apply_flip(mode, i, j, orient);
            return true;
        }
        false
    }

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
        // In sparse_bias mode, favor mode 1 & 2 (which directly modify `w`, dominating M_mid XORs!)
        let mode = if sparse_bias && (!self.pairs[2].is_empty() || !self.pairs[1].is_empty()) && rng.usize(100) < 82 {
            if !self.pairs[2].is_empty() && (self.pairs[1].is_empty() || rng.usize(100) < 70) {
                2
            } else {
                1
            }
        } else {
            avail[rng.usize(na)]
        };
        let pv = &self.pairs[mode];
        let plen = pv.len();

        let has_small = self.small[0] || self.small[1] || self.small[2];
        let trials = if sparse_bias { 14 } else if has_small && plen > 6 { 6 } else { 2 };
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
                    let ax = self.a[i] ^ self.a[j];
                    let bx = self.b[i] ^ self.b[j];
                    if self.small[1] && self.masks[1].has(ax) { sc += 10; }
                    if self.small[2] && self.masks[2].has(bx) { sc += 10; }
                    if sparse_bias {
                        let old_a = if orient { self.a[i] } else { self.a[j] };
                        sc += 2 * ((old_a.count_ones() as i32) - (ax.count_ones() as i32));
                    }
                }
                1 => {
                    let wx = self.w[i] ^ self.w[j];
                    let bx = self.b[i] ^ self.b[j];
                    if self.small[0] && self.masks[0].has(wx) { sc += 10; }
                    if self.small[2] && self.masks[2].has(bx) { sc += 10; }
                    if sparse_bias {
                        let old_w = if orient { self.w[i] } else { self.w[j] };
                        sc += 6 * ((old_w.count_ones() as i32) - (wx.count_ones() as i32));
                    }
                }
                _ => {
                    let wx = self.w[i] ^ self.w[j];
                    let ax = self.a[i] ^ self.a[j];
                    if self.small[0] && self.masks[0].has(wx) { sc += 10; }
                    if self.small[1] && self.masks[1].has(ax) { sc += 10; }
                    if sparse_bias {
                        let old_w = if orient { self.w[i] } else { self.w[j] };
                        let old_a = if orient { self.a[j] } else { self.a[i] };
                        sc += 6 * ((old_w.count_ones() as i32) - (wx.count_ones() as i32))
                            + ((old_a.count_ones() as i32) - (ax.count_ones() as i32));
                    }
                }
            }
            if sc > best_sc {
                best_sc = sc;
                best_choice = (i, j, orient);
            }
        }

        let (i, j, orient) = best_choice;
        self.apply_flip(mode, i, j, orient)
    }

    fn triangle_plus_transition(&mut self, rng: &mut Rng) {
        let n = self.w.len();
        if n < 2 {
            return;
        }
        let mut best_ij = (0usize, 1usize, rng.usize(6));
        let mut best_sc = 0u32;
        for _ in 0..28 {
            let i = rng.usize(n);
            let mut j = rng.usize(n - 1);
            if j >= i { j += 1; }
            let wx = self.w[i] ^ self.w[j];
            let ax = self.a[i] ^ self.a[j];
            let bx = self.b[i] ^ self.b[j];
            let mut sc_w = 0u32;
            let mut sc_a = 0u32;
            let mut sc_b = 0u32;
            if self.small[0] && self.masks[0].has(wx) { sc_w += 7; }
            if self.small[1] && self.masks[1].has(ax) { sc_a += 7; }
            if self.small[2] && self.masks[2].has(bx) { sc_b += 7; }
            for k in 0..n {
                if self.w[k] == wx { sc_w += 5; }
                if self.a[k] == ax { sc_a += 4; }
                if self.b[k] == bx { sc_b += 4; }
                if self.w[k] == wx && (self.a[k] == self.a[i] || self.b[k] == self.b[i]) { sc_w += 28; }
                if self.a[k] == ax && (self.b[k] == self.b[i] || self.w[k] == self.w[i]) { sc_a += 28; }
                if self.b[k] == bx && (self.a[k] == self.a[i] || self.w[k] == self.w[i]) { sc_b += 28; }
            }
            let tot = sc_w + sc_a + sc_b + 64u32.saturating_sub(wx.count_ones() + ax.count_ones() + bx.count_ones());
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

/// Fast single-thread flip-graph burst for scoring candidate GL(8, F_2) bases!
fn fast_crush_single(
    d0: usize,
    d1: usize,
    d2: usize,
    init_terms: &[(u64, u64, u64)],
    max_flips: usize,
    seed: u64,
) -> (usize, usize, Vec<(u64, u64, u64)>) {
    let mut rng = Rng::new(seed);
    let mut cur = Decomp::from_terms(init_terms, d0, d1, d2);
    while cur.try_direct_reduction() {}
    let mut best_r = cur.len();
    let mut best_sp = cur.sparsity_score();
    let mut best_ts = cur.to_terms();
    let mut stall = 0usize;
    let mut plus_steps = 0usize;
    let stall_lim = 1_400usize;

    for step in 0..max_flips {
        stall += 1;
        let reduced = cur.guided_flip(&mut rng, false);
        if reduced || (step & 255) == 0 {
            while cur.try_direct_reduction() {}
        }
        let r = cur.len();
        if r < best_r {
            best_r = r;
            best_sp = cur.sparsity_score();
            best_ts = cur.to_terms();
            stall = 0;
            plus_steps = 0;
        } else if r == best_r {
            let sp = cur.sparsity_score();
            if sp < best_sp {
                best_sp = sp;
                best_ts = cur.to_terms();
            }
            plus_steps = 0;
        } else if r > best_r + 3 {
            cur = Decomp::from_terms(&best_ts, d0, d1, d2);
            stall = 0;
            plus_steps = 0;
        } else {
            plus_steps += 1;
            if plus_steps >= stall_lim * 3 {
                cur = Decomp::from_terms(&best_ts, d0, d1, d2);
                stall = 0;
                plus_steps = 0;
            } else if stall >= stall_lim && r < best_r + 3 {
                cur.triangle_plus_transition(&mut rng);
                while cur.try_direct_reduction() {}
                stall = 0;
            }
        }
        if stall >= stall_lim && r == best_r {
            if rng.usize(10) < 8 {
                cur.triangle_plus_transition(&mut rng);
                while cur.try_direct_reduction() {}
            } else {
                cur = Decomp::from_terms(&best_ts, d0, d1, d2);
            }
            stall = 0;
            plus_steps = 0;
        }
    }
    (best_r, best_sp, best_ts)
}

/// Multi-threaded deep flip-graph solver (supports both pure rank crush and `--sparse` annealing).
fn solve_tensor_mt(
    d0: usize,
    d1: usize,
    d2: usize,
    init_terms: &[(u64, u64, u64)],
    seconds: f64,
    threads: usize,
    seed: u64,
    sparse_opt: bool,
    out_path: Option<&str>,
    verbose: bool,
) -> (Vec<(u64, u64, u64)>, usize, usize) {
    let target = Arc::new(Tensor3::from_terms(d0, d1, d2, init_terms));
    let mut init_d = Decomp::from_terms(init_terms, d0, d1, d2);
    while init_d.try_direct_reduction() {}
    let init_r = init_d.len();
    let init_sp = init_d.sparsity_score();
    assert_eq!(Tensor3::from_terms(d0, d1, d2, &init_d.to_terms()), *target, "Initial mismatch!");

    if verbose {
        println!(
            "[G59-v4 TENSOR-FLIP] dim=({}x{}x{}) init_rank={} init_sp={} threads={} seconds={:.1}s sparse={}",
            d0, d1, d2, init_r, init_sp, threads, seconds, sparse_opt
        );
    }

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
        let out_c = out_path.map(|s| s.to_string());

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let mut cur = Decomp::from_terms(&best_t_c.lock().unwrap(), d0, d1, d2);
            let mut local_flips: usize = 0;
            let mut stall: usize = 0;
            let mut plus_steps: usize = 0;
            let my_sparse = sparse_opt && (tid % 3 != 0);
            let stall_lim: usize = match tid % 4 {
                0 => 1_500,
                1 => 4_000,
                2 => 8_500,
                _ => 16_000,
            };
            let max_plus_off: usize = match tid % 3 {
                0 => 2,
                1 => 3,
                _ => 4,
            };

            while Instant::now() < deadline {
                for _ in 0..1024 {
                    local_flips += 1;
                    stall += 1;
                    let mut reduced = cur.guided_flip(&mut rng, my_sparse);
                    if reduced || (local_flips & 255) == 0 {
                        while cur.try_direct_reduction() {
                            reduced = true;
                        }
                    }
                    if my_sparse && (local_flips & 31) == 0 {
                        let mut drops = 0;
                        while drops < 4 && cur.try_direct_w_drop() {
                            drops += 1;
                        }
                    }
                    let r = cur.len();
                    let g_best = best_r_c.load(Ordering::Relaxed);
                    if reduced || (sparse_opt && r == g_best && (local_flips & 63) == 0) {
                        let sp = cur.sparsity_score();
                        let g_sp = best_sp_c.load(Ordering::Relaxed);
                        if r < g_best || (sparse_opt && r == g_best && sp + 4 < g_sp) {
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
                                if let Some(ref op) = out_c {
                                    save_decomp(op, d0, d1, d2, &ts);
                                }
                                if verbose && rank_drop {
                                    println!(
                                        "  *** [G59-v4 NEW BEST RANK t={:6.2}s w={:02}] R = {} (delta=-{}, sp={}) ***",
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
                        cur = Decomp::from_terms(&ts, d0, d1, d2);
                        stall = 0;
                        plus_steps = 0;
                    } else if r > g_best {
                        plus_steps += 1;
                        if plus_steps >= stall_lim * 3 {
                            let ts = best_t_c.lock().unwrap().clone();
                            cur = Decomp::from_terms(&ts, d0, d1, d2);
                            stall = 0;
                            plus_steps = 0;
                        } else if stall >= stall_lim && r < g_best + max_plus_off {
                            cur.triangle_plus_transition(&mut rng);
                            while cur.try_direct_reduction() {}
                            stall = 0;
                        }
                    } else if stall >= stall_lim {
                        if rng.usize(10) < 8 {
                            cur.triangle_plus_transition(&mut rng);
                            while cur.try_direct_reduction() {}
                        } else {
                            let ts = best_t_c.lock().unwrap().clone();
                            cur = Decomp::from_terms(&ts, d0, d1, d2);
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
    if let Some(op) = out_path {
        save_decomp(op, d0, d1, d2, &final_ts);
    }
    let el = t0.elapsed().as_secs_f64().max(1e-6);
    let tot = total_flips.load(Ordering::Relaxed);
    let final_sp = Decomp::from_terms(&final_ts, d0, d1, d2).sparsity_score();
    if verbose {
        println!(
            "[G59-v4 DONE] dim=({}x{}x{}) rank: {} -> {} (-{}) | sp: {} -> {} | elapsed={:.2}s | flips={} ({:.2}M/s total)",
            d0, d1, d2, init_r, final_ts.len(), init_r - final_ts.len(), init_sp, final_sp, el, tot, (tot as f64) / (el * 1e6)
        );
    }
    (final_ts, final_sp, tot)
}

// ==================== GL(8, F_2) + FAST MOBIUS + 3 ARCHITECTURES ====================

/// Apply 8x8 GF(2) matrix `m` (row i = bitmask of input bits in msb0: bit j = wire j) to msb0 vector `u` (bit 0 = u0 .. bit 7 = u7).
#[inline(always)]
fn apply_mat8_vec(m: &[u8; 8], v: u8) -> u8 {
    let mut out = 0u8;
    for i in 0..8 {
        if (m[i] & v).count_ones() & 1 != 0 {
            out |= 1u8 << i;
        }
    }
    out
}

/// Convert msb0-bit-order vector `v` (bit i = wire i = byte bit 7-i) <-> byte `x`.
#[inline(always)]
fn rev8(b: u8) -> u8 {
    b.reverse_bits()
}

fn mat8_identity() -> [u8; 8] {
    let mut m = [0u8; 8];
    for i in 0..8 { m[i] = 1u8 << i; }
    m
}

fn mat8_inv(a: &[u8; 8]) -> Option<[u8; 8]> {
    let mut l = *a;
    let mut r = mat8_identity();
    for col in 0..8 {
        let mut piv = None;
        for row in col..8 {
            if (l[row] >> col) & 1 != 0 {
                piv = Some(row);
                break;
            }
        }
        let p = piv?;
        l.swap(col, p);
        r.swap(col, p);
        for row in 0..8 {
            if row != col && ((l[row] >> col) & 1 != 0) {
                l[row] ^= l[col];
                r[row] ^= r[col];
            }
        }
    }
    Some(r)
}

fn random_gl8(rng: &mut Rng) -> [u8; 8] {
    let mut m = mat8_identity();
    for _ in 0..24 {
        let i = rng.usize(8);
        let mut j = rng.usize(7);
        if j >= i { j += 1; }
        if (rng.next_u64() & 3) == 0 {
            m.swap(i, j);
        } else {
            m[i] ^= m[j];
        }
    }
    m
}

fn mutate_gl8(a: &[u8; 8], rng: &mut Rng, steps: usize) -> [u8; 8] {
    let mut m = *a;
    for _ in 0..steps {
        let i = rng.usize(8);
        let mut j = rng.usize(7);
        if j >= i { j += 1; }
        if (rng.next_u64() & 3) == 0 {
            m.swap(i, j);
        } else {
            m[i] ^= m[j];
        }
    }
    m
}

/// Given S-box `sbox[0..256]` (standard byte->byte) and invertible `A` (u = A * x_msb0),
/// compute exact 8-bit ANF `anf[u_mask]` (byte where bit `7-i` = coeff of output wire `i`, i.e., raw byte bit!).
/// Here `u_mask` bit `k` (0..7) represents variable `u_k` (msb0 wire `k` of transformed input)!
fn sbox_anf_under_gl8(sbox: &[u8; 256], a: &[u8; 8]) -> [u8; 256] {
    let a_inv = mat8_inv(a).expect("A must be in GL(8,2)");
    let mut f = [0u8; 256];
    for u in 0..256usize {
        // u bit k = wire u_k. Compute x_msb0 = A_inv * u, then byte x = rev8(x_msb0)
        let x_msb0 = apply_mat8_vec(&a_inv, u as u8);
        let x_byte = rev8(x_msb0) as usize;
        f[u] = sbox[x_byte];
    }
    // 8-bit Fast Mobius Transform in-place (exact ANF over F_2^8 for all 8 output bits simultaneously!)
    for bit in 0..8 {
        let step = 1usize << bit;
        let mut i = 0usize;
        while i < 256 {
            for j in i..(i + step) {
                f[j + step] ^= f[j];
            }
            i += step << 1;
        }
    }
    f
}

/// Build exact cross-tensor for architecture:
///   - "332": u0..u2 (a, 3b -> 7 mons), u3..u5 (b, 3b -> 7 mons), u6..u7 (c, 2b -> 4 slices x 8 outs = 32)
///            dim = (32, 7, 7), #AND = 33 + R, AD <= 4
///   - "422": u0..u3 (a, 4b -> 15 mons), u4..u5 (b, 2b -> 3 mons), u6..u7 (c, 2b -> 32)
///            dim = (32, 15, 3), #AND = 37 + R, AD <= 4
///   - "44" : u0..u3 (a, 4b -> 15 mons), u4..u7 (b, 4b -> 15 mons), no c (8 outs)
///            dim = (8, 15, 15), #AND = 22 + R, AD <= 3!
fn build_arch_tensor(anf: &[u8; 256], arch: &str) -> (usize, usize, usize, Vec<(u64, u64, u64)>) {
    let mut terms = Vec::new();
    match arch {
        "332" => {
            for am in 1usize..8 {
                for bm in 1usize..8 {
                    let base = am | (bm << 3);
                    let mut wm = 0u64;
                    for i in 0..8 {
                        let out_bit_pos = 7 - i; // msb0 wire i
                        for cm in 0usize..4 {
                            let u = base | (cm << 6);
                            if (anf[u] >> out_bit_pos) & 1 != 0 {
                                wm |= 1u64 << (i * 4 + cm);
                            }
                        }
                    }
                    if wm != 0 {
                        terms.push((wm, 1u64 << (am - 1), 1u64 << (bm - 1)));
                    }
                }
            }
            (32, 7, 7, terms)
        }
        "422" => {
            for am in 1usize..16 {
                for bm in 1usize..4 {
                    let base = am | (bm << 4);
                    let mut wm = 0u64;
                    for i in 0..8 {
                        let out_bit_pos = 7 - i;
                        for cm in 0usize..4 {
                            let u = base | (cm << 6);
                            if (anf[u] >> out_bit_pos) & 1 != 0 {
                                wm |= 1u64 << (i * 4 + cm);
                            }
                        }
                    }
                    if wm != 0 {
                        terms.push((wm, 1u64 << (am - 1), 1u64 << (bm - 1)));
                    }
                }
            }
            (32, 15, 3, terms)
        }
        "44" => {
            // For 8x15x15, build each of the 8 output slices (15x15 binary matrix) and factor each slice
            // via exact GF(2) row-rank decomposition so init_R <= sum(rank(slice_i)) <= 120 instead of 225!
            for i in 0..8 {
                let out_bit_pos = 7 - i;
                let mut rows = [0u16; 15];
                for am in 1usize..16 {
                    let mut r = 0u16;
                    for bm in 1usize..16 {
                        let u = am | (bm << 4);
                        if (anf[u] >> out_bit_pos) & 1 != 0 {
                            r |= 1u16 << (bm - 1);
                        }
                    }
                    rows[am - 1] = r;
                }
                // Exact GF(2) rank decomposition M = sum_{k=1..rk} col_k * row_k^T (rank-minimal per slice!)
                let mut basis_row = Vec::<u16>::new();
                let mut basis_col = Vec::<u16>::new();
                for r_idx in 0..15 {
                    let mut cur = rows[r_idx];
                    let mut coeff = 0u16;
                    for b_idx in 0..basis_row.len() {
                        let piv = basis_row[b_idx].trailing_zeros();
                        if ((cur >> piv) & 1) != 0 {
                            cur ^= basis_row[b_idx];
                            coeff |= 1u16 << b_idx;
                        }
                    }
                    if cur != 0 {
                        let new_idx = basis_row.len();
                        basis_row.push(cur);
                        basis_col.push(1u16 << r_idx);
                        for b_idx in 0..new_idx {
                            if ((coeff >> b_idx) & 1) != 0 {
                                basis_col[b_idx] |= 1u16 << r_idx;
                            }
                        }
                    } else {
                        for b_idx in 0..basis_row.len() {
                            if ((coeff >> b_idx) & 1) != 0 {
                                basis_col[b_idx] |= 1u16 << r_idx;
                            }
                        }
                    }
                }
                let wi = 1u64 << i;
                for k in 0..basis_row.len() {
                    if basis_col[k] != 0 && basis_row[k] != 0 {
                        terms.push((wi, basis_col[k] as u64, basis_row[k] as u64));
                    }
                }
            }
            (8, 15, 15, terms)
        }
        _ => panic!("Unknown arch: {}", arch),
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

fn load_sbox_file(path: &str) -> [u8; 256] {
    let txt = fs::read_to_string(path).expect("read sbox file");
    let mut nums = Vec::new();
    let mut cur = String::new();
    // Parse either plain whitespace ints or JSON {"table": [...]}!
    let slice = if let Some(pos) = txt.find("\"table\"") { &txt[pos + 7..] } else { &txt[..] };
    for ch in slice.chars() {
        if ch.is_ascii_digit() {
            cur.push(ch);
        } else if !cur.is_empty() {
            nums.push(cur.parse::<u8>().expect("valid byte"));
            cur.clear();
            if nums.len() == 256 { break; }
        }
    }
    if !cur.is_empty() && nums.len() < 256 {
        nums.push(cur.parse::<u8>().expect("valid byte"));
    }
    assert_eq!(nums.len(), 256, "Expected 256 S-box entries in {}", path);
    let mut arr = [0u8; 256];
    arr.copy_from_slice(&nums);
    arr
}

fn save_decomp(path: &str, d0: usize, d1: usize, d2: usize, terms: &[(u64, u64, u64)]) {
    let mut out = format!("{} {} {}\n", d0, d1, d2);
    for &(w, a, b) in terms {
        out.push_str(&format!("{} {} {}\n", w, a, b));
    }
    fs::write(path, out).expect("write output decomp");
}

fn save_gl8_result(path: &str, arch: &str, a_mat: &[u8; 8], d0: usize, d1: usize, d2: usize, terms: &[(u64, u64, u64)]) {
    let mut out = format!("# arch={} rank={}\n# A_GL8", arch, terms.len());
    for &r in a_mat {
        out.push_str(&format!(" {}", r));
    }
    out.push('\n');
    out.push_str(&format!("{} {} {}\n", d0, d1, d2));
    for &(w, a, b) in terms {
        out.push_str(&format!("{} {} {}\n", w, a, b));
    }
    fs::write(path, out).expect("write gl8 result");
}

fn cmd_flip(args: &[String]) {
    if args.len() < 4 {
        eprintln!("Usage: gl8_tensor_v4 flip <in.txt> <out.txt> [--seconds 30] [--threads 4] [--seed 42] [--sparse]");
        std::process::exit(1);
    }
    let in_path = &args[2];
    let out_path = &args[3];
    let mut seconds = 30.0f64;
    let mut threads = 4usize;
    let mut seed = 20261217u64;
    let mut sparse_opt = false;
    let mut i = 4;
    while i < args.len() {
        match args[i].as_str() {
            "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            "--sparse" => { sparse_opt = true; i += 1; }
            _ => { i += 1; }
        }
    }
    let (d0, d1, d2, init_terms) = load_tensor_file(in_path);
    solve_tensor_mt(d0, d1, d2, &init_terms, seconds, threads, seed, sparse_opt, Some(out_path), true);
}

fn cmd_gl8_search(args: &[String]) {
    if args.len() < 5 {
        eprintln!("Usage: gl8_tensor_v4 gl8-search <sbox.json> <arch:332|422|44> <out.txt> [--explore-secs 45] [--crush-secs 45] [--sparse-secs 20] [--threads 20] [--burst 35000] [--seed 42]");
        std::process::exit(1);
    }
    let sbox_path = &args[2];
    let arch = args[3].clone();
    let out_path = args[4].clone();
    let mut explore_secs = 45.0f64;
    let mut crush_secs = 45.0f64;
    let mut sparse_secs = 20.0f64;
    let mut threads = 20usize;
    let mut burst_flips = 35_000usize;
    let mut seed = 20261217u64;
    let mut i = 5;
    while i < args.len() {
        match args[i].as_str() {
            "--explore-secs" => { explore_secs = args[i + 1].parse().unwrap(); i += 2; }
            "--crush-secs" => { crush_secs = args[i + 1].parse().unwrap(); i += 2; }
            "--sparse-secs" => { sparse_secs = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--burst" => { burst_flips = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            _ => { i += 1; }
        }
    }

    let sbox = Arc::new(load_sbox_file(sbox_path));
    let base_and_overhead = match arch.as_str() {
        "332" => 33usize,
        "422" => 37usize,
        "44" => 22usize,
        _ => panic!("Invalid arch {}", arch),
    };

    // Baseline identity A = I
    let id_a = mat8_identity();
    let id_anf = sbox_anf_under_gl8(&sbox, &id_a);
    let (d0, d1, d2, id_terms) = build_arch_tensor(&id_anf, &arch);
    let (id_r, id_sp, id_best_ts) = fast_crush_single(d0, d1, d2, &id_terms, burst_flips, seed);

    println!(
        "[G59 GL8-SEARCH] sbox={} arch={} dim=({}x{}x{}) base_AND={} | id_init_R={} -> burst_R={} (AND={}) | explore={:.0}s crush={:.0}s sparse={:.0}s @ {}T",
        sbox_path, arch, d0, d1, d2, base_and_overhead, id_terms.len(), id_r, base_and_overhead + id_r,
        explore_secs, crush_secs, sparse_secs, threads
    );

    // Global elite pool: Vec<(rank, sp, A, terms)>
    let best_rank = Arc::new(AtomicUsize::new(id_r));
    let eval_cnt = Arc::new(AtomicUsize::new(1));
    let elites: Arc<Mutex<Vec<(usize, usize, [u8; 8], Vec<(u64, u64, u64)>)>>> =
        Arc::new(Mutex::new(vec![(id_r, id_sp, id_a, id_best_ts.clone())]));

    let t0 = Instant::now();
    let explore_deadline = t0 + Duration::from_secs_f64(explore_secs);

    // Phase 1: Parallel Evolutionary + Random GL(8, F_2) Basis Exploration!
    let mut handles = Vec::new();
    for tid in 0..threads {
        let sb = Arc::clone(&sbox);
        let arch_c = arch.clone();
        let br_c = Arc::clone(&best_rank);
        let el_c = Arc::clone(&elites);
        let cnt_c = Arc::clone(&eval_cnt);
        let out_c = out_path.clone();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed ^ ((tid as u64 + 7).wrapping_mul(0xD1B54A32D192ED03)));
            let mut cur_a = if tid == 0 { mat8_identity() } else { random_gl8(&mut rng) };
            let mut cur_r = usize::MAX;
            let mut local_evals = 0usize;

            while Instant::now() < explore_deadline {
                // Mix: 55% local elementary mutation of current/elite A, 45% fresh random GL(8,2) restart!
                let cand_a = if local_evals == 0 {
                    cur_a
                } else if rng.usize(100) < 45 {
                    random_gl8(&mut rng)
                } else if rng.usize(100) < 50 {
                    let parent = {
                        let g = el_c.lock().unwrap();
                        g[rng.usize(g.len())].2
                    };
                    let steps = 1 + rng.usize(3);
                    mutate_gl8(&parent, &mut rng, steps)
                } else {
                    let steps = 1 + rng.usize(2);
                    mutate_gl8(&cur_a, &mut rng, steps)
                };

                let anf = sbox_anf_under_gl8(&sb, &cand_a);
                let (d0, d1, d2, terms) = build_arch_tensor(&anf, &arch_c);
                let (r, sp, ts) = fast_crush_single(d0, d1, d2, &terms, burst_flips, rng.next_u64());
                local_evals += 1;
                cnt_c.fetch_add(1, Ordering::Relaxed);

                if r <= cur_r || rng.usize(5) == 0 {
                    cur_a = cand_a;
                    cur_r = r;
                }

                let prev_best = br_c.load(Ordering::Relaxed);
                if r <= prev_best + 1 {
                    let mut g = el_c.lock().unwrap();
                    let cur_gb = br_c.load(Ordering::Relaxed);
                    if r < cur_gb {
                        br_c.store(r, Ordering::Relaxed);
                        save_gl8_result(&out_c, &arch_c, &cand_a, d0, d1, d2, &ts);
                        println!(
                            "  *** [G59 GL8-EXPLORE t={:5.1}s w={:02} evals={}] NEW BEST R={} (AND={}!) sp={} A={:?} ***",
                            t0.elapsed().as_secs_f64(),
                            tid,
                            cnt_c.load(Ordering::Relaxed),
                            r,
                            base_and_overhead + r,
                            sp,
                            cand_a
                        );
                    }
                    if !g.iter().any(|x| x.2 == cand_a) {
                        g.push((r, sp, cand_a, ts));
                        g.sort_by_key(|x| (x.0, x.1));
                        if g.len() > 16 {
                            g.truncate(16);
                        }
                    }
                }
            }
        }));
    }
    for h in handles { h.join().unwrap(); }

    let top_elites: Vec<(usize, usize, [u8; 8], Vec<(u64, u64, u64)>)> = {
        let g = elites.lock().unwrap();
        g.iter().take(4).cloned().collect()
    };
    println!(
        "[G59 PHASE 1 DONE] evaluated {} GL(8,2) bases in {:.1}s | top-4 ranks: {:?}",
        eval_cnt.load(Ordering::Relaxed),
        t0.elapsed().as_secs_f64(),
        top_elites.iter().map(|e| (e.0, e.1)).collect::<Vec<_>>()
    );

    // Phase 2: Deep Multi-Threaded Rank Crushing on top-3 diverse GL(8,2) elites!
    let mut champion = top_elites[0].clone();
    let per_elite_secs = (crush_secs / (top_elites.len().min(3) as f64)).max(10.0);
    for (ei, (er, _, ea, ets)) in top_elites.iter().take(3).enumerate() {
        println!(
            "  [G59 PHASE 2 CRUSH elite #{}] start_R={} (AND={}) secs={:.1}s A={:?}",
            ei, er, base_and_overhead + er, per_elite_secs, ea
        );
        let (ts2, sp2, _) = solve_tensor_mt(
            d0, d1, d2, ets, per_elite_secs, threads, seed ^ ((ei as u64 + 1) * 77777), false, None, true,
        );
        if (ts2.len(), sp2) < (champion.0, champion.1) {
            champion = (ts2.len(), sp2, *ea, ts2);
            save_gl8_result(&out_path, &arch, &champion.2, d0, d1, d2, &champion.3);
        }
    }

    // Phase 3: Deep Sparsity Annealing (`--sparse`) on the winning GL(8,2) champion!
    if sparse_secs > 1.0 {
        println!(
            "  [G59 PHASE 3 SPARSE] R={} (AND={}) sp={} secs={:.1}s A={:?}",
            champion.0, base_and_overhead + champion.0, champion.1, sparse_secs, champion.2
        );
        let (ts3, sp3, _) = solve_tensor_mt(
            d0, d1, d2, &champion.3, sparse_secs, threads, seed ^ 0xCAFEBABE, true, None, true,
        );
        if (ts3.len(), sp3) <= (champion.0, champion.1) {
            champion = (ts3.len(), sp3, champion.2, ts3);
        }
    }

    // Final exact verification against target tensor under A!
    let check_anf = sbox_anf_under_gl8(&sbox, &champion.2);
    let (_, _, _, check_init) = build_arch_tensor(&check_anf, &arch);
    assert_eq!(
        Tensor3::from_terms(d0, d1, d2, &champion.3),
        Tensor3::from_terms(d0, d1, d2, &check_init),
        "GL(8,2) FINAL TENSOR VERIFICATION FAILED!"
    );
    save_gl8_result(&out_path, &arch, &champion.2, d0, d1, d2, &champion.3);
    println!(
        "[G59 GL8-SEARCH COMPLETE] arch={} FINAL R={} (TOTAL #AND={}) sp={} A={:?} -> {}",
        arch, champion.0, base_and_overhead + champion.0, champion.1, champion.2, out_path
    );
}

// ==================== G59-v2 BIRTHDAY-COLLISION BILINEAR RANK-DROP ENGINE ====================

/// Invert a `d x d` binary matrix (`d <= 15`, row i = u16 bitmask of columns).
fn mat_d_inv(a: &[u16], d: usize) -> Option<Vec<u16>> {
    let mut l = a.to_vec();
    let mut r: Vec<u16> = (0..d).map(|i| 1u16 << i).collect();
    for col in 0..d {
        let mut piv = None;
        for row in col..d {
            if ((l[row] >> col) & 1) != 0 {
                piv = Some(row);
                break;
            }
        }
        let p = piv?;
        l.swap(col, p);
        r.swap(col, p);
        for row in 0..d {
            if row != col && (((l[row] >> col) & 1) != 0) {
                l[row] ^= l[col];
                r[row] ^= r[col];
            }
        }
    }
    Some(r)
}

/// Complete linearly independent seed rows `seeds` (1 or 2 nonzero u16 vectors) to a full `d x d` invertible matrix `P in GL(d, 2)`.
fn complete_basis(seeds: &[u16], d: usize) -> Vec<u16> {
    let mut basis: Vec<u16> = Vec::with_capacity(d);
    let mut ech: Vec<u16> = Vec::with_capacity(d);
    for &s in seeds {
        let mut cur = s;
        for &e in &ech {
            let piv = e.trailing_zeros();
            if ((cur >> piv) & 1) != 0 { cur ^= e; }
        }
        debug_assert!(cur != 0, "seed vectors must be linearly independent");
        basis.push(s);
        ech.push(cur);
    }
    for i in 0..d {
        if basis.len() == d { break; }
        let v = 1u16 << i;
        let mut cur = v;
        for &e in &ech {
            let piv = e.trailing_zeros();
            if ((cur >> piv) & 1) != 0 { cur ^= e; }
        }
        if cur != 0 {
            basis.push(v);
            ech.push(cur);
        }
    }
    basis
}

/// Helper: emit one 1-row zero block `(w_row_slice, row_a_mask, v0)` using its OWN `Q in GL(d2, 2)`.
fn emit_zero_row(
    row_slice: &[u32],
    row_a_mask: u64,
    col_b: &[u64],
    d2: usize,
    v0: u16,
    emitted: &mut Vec<(u64, u64, u64)>,
) {
    let q_mat = complete_basis(&[v0], d2);
    let q_inv = mat_d_inv(&q_mat, d2).unwrap();
    let mut new_col_b = vec![0u64; d2];
    for j in 0..d2 {
        let mut m = 0u64;
        for c in 0..d2 {
            if ((q_inv[c] >> j) & 1) != 0 {
                m ^= col_b[c];
            }
        }
        new_col_b[j] = m;
    }
    for j in 0..d2 {
        let mut acc = 0u32;
        for c in 0..d2 {
            if ((q_mat[j] >> c) & 1) != 0 {
                acc ^= row_slice[c];
            }
        }
        if j == 0 {
            debug_assert_eq!(acc, 0, "Zero row entry mismatch!");
        } else if acc != 0 {
            emitted.push((acc as u64, row_a_mask, new_col_b[j]));
        }
    }
}

/// Helper: emit one 2-row collision block `(row0, row1)` using its OWN `Q in GL(d2, 2)` (`v1 = vp ^ v2, v2`)!
/// Saves `-1` term (`3 + 2*(d2-2)` terms instead of `2*d2`; e.g., `5` instead of `6` for `d2=3`!).
fn emit_collision_2rows(
    row0: &[u32],
    row1: &[u32],
    e0: u64,
    e1: u64,
    col_b: &[u64],
    d2: usize,
    vp: u16,
    v2: u16,
    emitted: &mut Vec<(u64, u64, u64)>,
) {
    let v1 = vp ^ v2;
    let q_mat = complete_basis(&[v1, v2], d2);
    let q_inv = mat_d_inv(&q_mat, d2).unwrap();
    let mut new_col_b = vec![0u64; d2];
    for j in 0..d2 {
        let mut m = 0u64;
        for c in 0..d2 {
            if ((q_inv[c] >> j) & 1) != 0 {
                m ^= col_b[c];
            }
        }
        new_col_b[j] = m;
    }
    let mut w0 = vec![0u32; d2];
    let mut w1 = vec![0u32; d2];
    for j in 0..d2 {
        let mut a0 = 0u32;
        let mut a1 = 0u32;
        for c in 0..d2 {
            if ((q_mat[j] >> c) & 1) != 0 {
                a0 ^= row0[c];
                a1 ^= row1[c];
            }
        }
        w0[j] = a0;
        w1[j] = a1;
    }
    let x = w0[1];
    let z = w1[0];
    let y = w1[1];
    debug_assert_eq!(w0[0], x ^ y, "2-row collision block identity failed!");
    let (f0, f1) = (new_col_b[0], new_col_b[1]);
    if (x ^ y) != 0 { emitted.push(((x ^ y) as u64, e0, f0 ^ f1)); }
    if y != 0       { emitted.push((y as u64, e0 ^ e1, f1)); }
    if z != 0       { emitted.push((z as u64, e1, f0)); }
    for j in 2..d2 {
        if w0[j] != 0 { emitted.push((w0[j] as u64, e0, new_col_b[j])); }
        if w1[j] != 0 { emitted.push((w1[j] as u64, e1, new_col_b[j])); }
    }
}

/// G59-v2 BREAKTHROUGH: Multi-Block Simultaneous Birthday-Collision Packer (`birthday_peel_32`)!
/// Collects ALL zero entries and ALL bilinear collisions `w(u1, v') == w(u2, v2)` in ONE pass,
/// greedily packs a MAXIMUM linearly independent set of zero rows + collision pairs `(u1, u2)`
/// into a SINGLE `P in GL(cur_d1, 2)` (up to 7 simultaneous `-1` blocks on 15x3!!), emits each
/// block with its OWN optimal column basis `Q_m in GL(d2, 2)`, and recurses on the untouched residual rows!
fn birthday_peel_32(
    d1_orig: usize,
    d2_orig: usize,
    init_grid: &[u32],
    max_rounds: usize,
) -> Vec<(u64, u64, u64)> {
    let mut cur_d1 = d1_orig;
    let d2 = d2_orig;
    let mut grid = init_grid.to_vec();
    let mut row_a: Vec<u64> = (0..cur_d1).map(|i| 1u64 << i).collect();
    let col_b: Vec<u64> = (0..d2).map(|j| 1u64 << j).collect();
    let mut emitted: Vec<(u64, u64, u64)> = Vec::with_capacity(d1_orig * d2_orig);

    let mut ht_keys: Vec<u32> = Vec::new();
    let mut ht_vals: Vec<u32> = Vec::new();

    for _round in 0..max_rounds {
        if cur_d1 < 2 {
            break;
        }
        let n_u = (1usize << cur_d1) - 1;
        let n_v = (1usize << d2) - 1;
        let total_pairs = n_u * n_v;
        if total_pairs > 260_000 {
            break;
        }
        let ht_size = (total_pairs * 2 + 16).next_power_of_two();
        let ht_mask = ht_size - 1;
        ht_keys.clear();
        ht_keys.resize(ht_size, 0);
        ht_vals.clear();
        ht_vals.resize(ht_size, 0);

        let mut c_vec = vec![0u32; (n_v + 1) * cur_d1];
        for v in 1..=n_v {
            let lb = v.trailing_zeros() as usize;
            let prev = v & (v - 1);
            for r in 0..cur_d1 {
                c_vec[v * cur_d1 + r] = c_vec[prev * cur_d1 + r] ^ grid[r * d2 + lb];
            }
        }

        // Collect ALL zeros and ALL collisions in ONE complete pass!
        let mut zeros: Vec<(u16, u16)> = Vec::new();
        let mut cols: Vec<(u16, u16, u16, u16)> = Vec::new();
        let mut u_vals = vec![0u32; n_u + 1];

        for v in 1..=n_v {
            let cv = &c_vec[v * cur_d1..(v + 1) * cur_d1];
            u_vals[0] = 0;
            for u in 1..=n_u {
                let lb = u.trailing_zeros() as usize;
                let w = u_vals[u & (u - 1)] ^ cv[lb];
                u_vals[u] = w;
                if w == 0 {
                    if zeros.len() < 32 {
                        zeros.push((u as u16, v as u16));
                    }
                    continue;
                }
                let mut h = (w.wrapping_mul(0x9E37_79B1) as usize) & ht_mask;
                loop {
                    let k = unsafe { *ht_keys.get_unchecked(h) };
                    if k == 0 {
                        unsafe {
                            *ht_keys.get_unchecked_mut(h) = w;
                            *ht_vals.get_unchecked_mut(h) = ((u as u32) << 8) | (v as u32);
                        }
                        break;
                    }
                    if k == w {
                        let packed = unsafe { *ht_vals.get_unchecked(h) };
                        let u1 = (packed >> 8) as u16;
                        let vp = (packed & 0xFF) as u16;
                        let u2 = u as u16;
                        let v2 = v as u16;
                        if u1 != u2 && vp != v2 {
                            if cols.len() < 128 {
                                cols.push((u1, vp, u2, v2));
                            }
                        } else if u1 == u2 && vp != v2 {
                            if zeros.len() < 32 { zeros.push((u1, vp ^ v2)); }
                        } else if u1 != u2 && vp == v2 {
                            if zeros.len() < 32 { zeros.push((u1 ^ u2, v2)); }
                        }
                    }
                    h = (h + 1) & ht_mask;
                }
            }
        }

        if zeros.is_empty() && cols.is_empty() {
            break;
        }

        // Greedily pack MAXIMUM linearly independent set of zero rows (1 row -> -1) + collision pairs (2 rows -> -1)!
        let mut ech: Vec<u16> = Vec::with_capacity(cur_d1);
        let mut seeds: Vec<u16> = Vec::with_capacity(cur_d1);
        let mut packed_zeros: Vec<u16> = Vec::new();      // v0 per zero row
        let mut packed_cols: Vec<(u16, u16)> = Vec::new(); // (vp, v2) per collision pair

        let reduce_vec = |v: u16, ech: &[u16]| -> u16 {
            let mut cur = v;
            for &e in ech {
                let piv = e.trailing_zeros();
                if ((cur >> piv) & 1) != 0 { cur ^= e; }
            }
            cur
        };

        for &(u0, v0) in &zeros {
            if seeds.len() >= cur_d1 { break; }
            let r = reduce_vec(u0, &ech);
            if r != 0 {
                ech.push(r);
                seeds.push(u0);
                packed_zeros.push(v0);
            }
        }
        for &(u1, vp, u2, v2) in &cols {
            if seeds.len() + 2 > cur_d1 { break; }
            let r1 = reduce_vec(u1, &ech);
            if r1 == 0 { continue; }
            let mut r2 = reduce_vec(u2, &ech);
            let piv1 = r1.trailing_zeros();
            if ((r2 >> piv1) & 1) != 0 { r2 ^= r1; }
            if r2 != 0 {
                ech.push(r1);
                ech.push(r2);
                seeds.push(u1);
                seeds.push(u2);
                packed_cols.push((vp, v2));
            }
        }

        let n_packed_rows = seeds.len();
        if n_packed_rows == 0 {
            break;
        }

        // Complete packed rows to full invertible `P in GL(cur_d1, 2)` and compute `W_row = P * W`!
        let p_mat = complete_basis(&seeds, cur_d1);
        let p_inv = mat_d_inv(&p_mat, cur_d1).unwrap();

        let mut w_row = vec![0u32; cur_d1 * d2];
        for i in 0..cur_d1 {
            for c in 0..d2 {
                let mut acc = 0u32;
                for r in 0..cur_d1 {
                    if ((p_mat[i] >> r) & 1) != 0 {
                        acc ^= grid[r * d2 + c];
                    }
                }
                w_row[i * d2 + c] = acc;
            }
        }
        let mut new_row_a = vec![0u64; cur_d1];
        for i in 0..cur_d1 {
            let mut m = 0u64;
            for r in 0..cur_d1 {
                if ((p_inv[r] >> i) & 1) != 0 {
                    m ^= row_a[r];
                }
            }
            new_row_a[i] = m;
        }

        let mut idx = 0usize;
        for &v0 in &packed_zeros {
            emit_zero_row(&w_row[idx * d2..(idx + 1) * d2], new_row_a[idx], &col_b, d2, v0, &mut emitted);
            idx += 1;
        }
        for &(vp, v2) in &packed_cols {
            emit_collision_2rows(
                &w_row[idx * d2..(idx + 1) * d2],
                &w_row[(idx + 1) * d2..(idx + 2) * d2],
                new_row_a[idx],
                new_row_a[idx + 1],
                &col_b,
                d2,
                vp,
                v2,
                &mut emitted,
            );
            idx += 2;
        }

        // Recurse on untouched residual rows `n_packed_rows .. cur_d1`!
        cur_d1 -= n_packed_rows;
        grid = w_row[n_packed_rows * d2..].to_vec();
        row_a = new_row_a[n_packed_rows..].to_vec();
    }

    for r in 0..cur_d1 {
        for c in 0..d2 {
            let w = grid[r * d2 + c];
            if w != 0 {
                emitted.push((w as u64, row_a[r], col_b[c]));
            }
        }
    }
    emitted
}

/// Extract raw `d1 x d2` grid of u32 slice vectors from ANF for `332` (7x7) or `422` (15x3).
fn build_grid_32(anf: &[u8; 256], arch: &str) -> (usize, usize, Vec<u32>) {
    match arch {
        "332" => {
            let mut g = vec![0u32; 49];
            for am in 1usize..8 {
                for bm in 1usize..8 {
                    let base = am | (bm << 3);
                    let mut wm = 0u32;
                    for i in 0..8 {
                        let bp = 7 - i;
                        for cm in 0usize..4 {
                            if (anf[base | (cm << 6)] >> bp) & 1 != 0 {
                                wm |= 1u32 << (i * 4 + cm);
                            }
                        }
                    }
                    g[(am - 1) * 7 + (bm - 1)] = wm;
                }
            }
            (7, 7, g)
        }
        "422" => {
            let mut g = vec![0u32; 45];
            for am in 1usize..16 {
                for bm in 1usize..4 {
                    let base = am | (bm << 4);
                    let mut wm = 0u32;
                    for i in 0..8 {
                        let bp = 7 - i;
                        for cm in 0usize..4 {
                            if (anf[base | (cm << 6)] >> bp) & 1 != 0 {
                                wm |= 1u32 << (i * 4 + cm);
                            }
                        }
                    }
                    g[(am - 1) * 3 + (bm - 1)] = wm;
                }
            }
            (15, 3, g)
        }
        _ => panic!("build_grid_32 only supports 332 or 422"),
    }
}

fn rref_sig(rows: &[u8]) -> u64 {
    let mut b = rows.to_vec();
    let mut r = 0usize;
    for col in 0..8 {
        if let Some(p) = (r..b.len()).find(|&i| ((b[i] >> col) & 1) != 0) {
            b.swap(r, p);
            for i in 0..b.len() {
                if i != r && ((b[i] >> col) & 1) != 0 {
                    b[i] ^= b[r];
                }
            }
            r += 1;
        }
    }
    let mut h = 0u64;
    for (k, &v) in b.iter().enumerate() {
        h |= (v as u64) << (k * 8);
    }
    h
}

fn gl8_subspace_sig(a: &[u8; 8], arch: &str) -> (u64, u64) {
    if arch == "422" {
        (rref_sig(&a[0..4]), rref_sig(&a[4..6]))
    } else {
        (rref_sig(&a[0..3]), rref_sig(&a[3..6]))
    }
}

/// G59-v2 / G67 BREAKTHROUGH COMMAND: Massively Parallel `GL(8, F_2)` Birthday-Collision Hunter +
/// Subspace-Deduplicated Multi-Basin Crush + Direct `w`-Weight M_mid Sparsifier!
fn cmd_gl8_birthday(args: &[String]) {
    if args.len() < 5 {
        eprintln!("Usage: gl8_tensor_v4 gl8-birthday <sbox.json> <arch:332|422> <out.txt> [--scan-secs 30] [--crush-secs 60] [--sparse-secs 25] [--threads 20] [--seed 42]");
        std::process::exit(1);
    }
    let sbox_path = &args[2];
    let arch = args[3].clone();
    let out_path = args[4].clone();
    let mut scan_secs = 30.0f64;
    let mut crush_secs = 60.0f64;
    let mut sparse_secs = 25.0f64;
    let mut threads = 20usize;
    let mut seed = 20261217u64;
    let mut i = 5;
    while i < args.len() {
        match args[i].as_str() {
            "--scan-secs" => { scan_secs = args[i + 1].parse().unwrap(); i += 2; }
            "--crush-secs" => { crush_secs = args[i + 1].parse().unwrap(); i += 2; }
            "--sparse-secs" => { sparse_secs = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            _ => { i += 1; }
        }
    }

    let sbox = Arc::new(load_sbox_file(sbox_path));
    let base_and = if arch == "332" { 33usize } else { 37usize };
    let (d1, d2) = if arch == "332" { (7usize, 7usize) } else { (15usize, 3usize) };

    let id_a = mat8_identity();
    let id_anf = sbox_anf_under_gl8(&sbox, &id_a);
    let (_, _, id_grid) = build_grid_32(&id_anf, &arch);
    let id_terms = birthday_peel_32(d1, d2, &id_grid, 8);
    // Exact verification on identity!
    let (_, _, _, id_raw) = build_arch_tensor(&id_anf, &arch);
    assert_eq!(
        Tensor3::from_terms(32, d1, d2, &id_terms),
        Tensor3::from_terms(32, d1, d2, &id_raw),
        "BIRTHDAY PEEL EXACT VERIFY FAILED!"
    );

    println!(
        "[G59-v2 GL8-BIRTHDAY] sbox={} arch={} dim=(32x{}x{}) base_AND={} | id_peel_R={} (AND={}) | scan={:.0}s crush={:.0}s sparse={:.0}s @ {}T",
        sbox_path, arch, d1, d2, base_and, id_terms.len(), base_and + id_terms.len(),
        scan_secs, crush_secs, sparse_secs, threads
    );

    let best_rank = Arc::new(AtomicUsize::new(id_terms.len()));
    let eval_cnt = Arc::new(AtomicUsize::new(1));
    let id_sp = Decomp::from_terms(&id_terms, 32, d1, d2).sparsity_score();
    let elites: Arc<Mutex<Vec<(usize, usize, [u8; 8], Vec<(u64, u64, u64)>)>>> =
        Arc::new(Mutex::new(vec![(id_terms.len(), id_sp, id_a, id_terms)]));

    let t0 = Instant::now();
    let scan_deadline = t0 + Duration::from_secs_f64(scan_secs);

    let mut handles = Vec::new();
    for tid in 0..threads {
        let sb = Arc::clone(&sbox);
        let arch_c = arch.clone();
        let br_c = Arc::clone(&best_rank);
        let el_c = Arc::clone(&elites);
        let cnt_c = Arc::clone(&eval_cnt);
        let out_c = out_path.clone();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed ^ ((tid as u64 + 13).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut cur_a = random_gl8(&mut rng);
            let mut cur_r = usize::MAX;
            while Instant::now() < scan_deadline {
                let cand_a = if rng.usize(100) < 65 {
                    random_gl8(&mut rng)
                } else if rng.usize(100) < 55 {
                    let parent = {
                        let g = el_c.lock().unwrap();
                        g[rng.usize(g.len())].2
                    };
                    let st = 1 + rng.usize(3);
                    mutate_gl8(&parent, &mut rng, st)
                } else {
                    let st = 1 + rng.usize(2);
                    mutate_gl8(&cur_a, &mut rng, st)
                };

                let anf = sbox_anf_under_gl8(&sb, &cand_a);
                let (_, _, grid) = build_grid_32(&anf, &arch_c);
                let terms = birthday_peel_32(d1, d2, &grid, 8);
                let mut d = Decomp::from_terms(&terms, 32, d1, d2);
                while d.try_direct_reduction() {}
                let r = d.len();
                let sp = d.sparsity_score();
                cnt_c.fetch_add(1, Ordering::Relaxed);

                if r <= cur_r {
                    cur_a = cand_a;
                    cur_r = r;
                }
                let gb = br_c.load(Ordering::Relaxed);
                if r <= gb {
                    let ts = d.to_terms();
                    let mut g = el_c.lock().unwrap();
                    let cur_gb = br_c.load(Ordering::Relaxed);
                    if r < cur_gb {
                        br_c.store(r, Ordering::Relaxed);
                        save_gl8_result(&out_c, &arch_c, &cand_a, 32, d1, d2, &ts);
                        println!(
                            "  *** [G59-v2 BIRTHDAY t={:5.2}s w={:02} evals={}] INSTANT PEEL R={} (AND={}!) sp={} A={:?} ***",
                            t0.elapsed().as_secs_f64(),
                            tid,
                            cnt_c.load(Ordering::Relaxed),
                            r,
                            base_and + r,
                            sp,
                            cand_a
                        );
                    }
                    let sig_new = gl8_subspace_sig(&cand_a, &arch_c);
                    if let Some(pos) = g.iter().position(|x| gl8_subspace_sig(&x.2, &arch_c) == sig_new) {
                        if (r, sp) < (g[pos].0, g[pos].1) {
                            g[pos] = (r, sp, cand_a, ts);
                            g.sort_by_key(|x| (x.0, x.1));
                        }
                    } else {
                        g.push((r, sp, cand_a, ts));
                        g.sort_by_key(|x| (x.0, x.1));
                        if g.len() > 24 { g.truncate(24); }
                    }
                }
            }
        }));
    }
    for h in handles { h.join().unwrap(); }

    let top_elites: Vec<(usize, usize, [u8; 8], Vec<(u64, u64, u64)>)> = {
        let g = elites.lock().unwrap();
        g.iter().take(6).cloned().collect()
    };
    println!(
        "[G67 BIRTHDAY SCAN DONE] evaluated {} GL(8,2) bases in {:.1}s ({:.0}/s) | top-{} distinct-subspace peel ranks: {:?}",
        eval_cnt.load(Ordering::Relaxed),
        t0.elapsed().as_secs_f64(),
        (eval_cnt.load(Ordering::Relaxed) as f64) / t0.elapsed().as_secs_f64().max(1e-3),
        top_elites.len(),
        top_elites.iter().map(|e| (e.0, base_and + e.0, e.1)).collect::<Vec<_>>()
    );

    let mut champion = top_elites[0].clone();
    if crush_secs > 1.0 {
        let n_crush = top_elites.len().min(6);
        let per_s = (crush_secs / (n_crush as f64)).max(8.0);
        for (ei, (er, _, ea, ets)) in top_elites.iter().take(n_crush).enumerate() {
            println!(
                "  [G67 CRUSH distinct elite #{}] start_R={} (AND={}) secs={:.1}s A={:?}",
                ei, er, base_and + er, per_s, ea
            );
            let (ts2, sp2, _) = solve_tensor_mt(
                32, d1, d2, ets, per_s, threads, seed ^ ((ei as u64 + 1) * 55555), false, None, true,
            );
            if (ts2.len(), sp2) < (champion.0, champion.1) {
                champion = (ts2.len(), sp2, *ea, ts2);
                save_gl8_result(&out_path, &arch, &champion.2, 32, d1, d2, &champion.3);
            }
        }
    }

    if sparse_secs > 1.0 {
        println!(
            "  [G59-v2 SPARSE] R={} (AND={}) sp={} secs={:.1}s A={:?}",
            champion.0, base_and + champion.0, champion.1, sparse_secs, champion.2
        );
        let (ts3, sp3, _) = solve_tensor_mt(
            32, d1, d2, &champion.3, sparse_secs, threads, seed ^ 0xBEEF1234, true, None, true,
        );
        if (ts3.len(), sp3) <= (champion.0, champion.1) {
            champion = (ts3.len(), sp3, champion.2, ts3);
        }
    }

    let check_anf = sbox_anf_under_gl8(&sbox, &champion.2);
    let (_, _, _, check_init) = build_arch_tensor(&check_anf, &arch);
    assert_eq!(
        Tensor3::from_terms(32, d1, d2, &champion.3),
        Tensor3::from_terms(32, d1, d2, &check_init),
        "G59-v2 BIRTHDAY FINAL VERIFY FAILED!"
    );
    save_gl8_result(&out_path, &arch, &champion.2, 32, d1, d2, &champion.3);
    println!(
        "[G59-v2 GL8-BIRTHDAY COMPLETE] arch={} FINAL R={} (TOTAL #AND={}) sp={} A={:?} -> {}",
        arch, champion.0, base_and + champion.0, champion.1, champion.2, out_path
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage:\n  gl8_tensor_v4 flip <in.txt> <out.txt> [...]\n  gl8_tensor_v4 gl8-search <sbox.json> <332|422|44> <out.txt> [...]\n  gl8_tensor_v4 gl8-birthday <sbox.json> <332|422> <out.txt> [...]");
        std::process::exit(1);
    }
    match args[1].as_str() {
        "flip" => cmd_flip(&args),
        "gl8-search" => cmd_gl8_search(&args),
        "gl8-birthday" => cmd_gl8_birthday(&args),
        _ => {
            eprintln!("Unknown subcommand: {}", args[1]);
            std::process::exit(1);
        }
    }
}
