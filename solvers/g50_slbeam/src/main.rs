//! G50: Depth-Bounded Rectangular & Square Two-Sided `SL(m, F_2) x SL(n, F_2)` Beam Search (`g50_slbeam`).
//!
//! Principally generalizes G34-v2 (`sl_reduce_beam.rs`) in TWO fundamental mathematical directions:
//!   1) **Arbitrary Rectangular `m x n` Matrices** (`m, n <= 128`, including `64x32` Combined AES
//!      and `8x128` Kuznyechik L-step!):
//!      Finds `L_k ... L_1 * M * R_1 ... R_l = C` where every nonzero row/col of `C` has weight 1
//!      (so `total_wt == rank(M)`!) by permitting exact duplicate row/column cancellation (`wn == 0`),
//!      reconstructing `M = L_1 ... L_k * C * R_l ... R_1` with 0-gate handling of zero rows/cols!
//!   2) **Exact O(1) Two-Sided Depth-Bounded Pruning (`--cap D`)**:
//!      Maintains exact `r_depth[0..n]` (right-side arrival depths) and `l_tail[0..m]` (left-side
//!      required output tails) in O(1) per shear:
//!        - Right shear `col[a] ^= col[b]` => `r_depth[b] = max(r_depth[b], r_depth[a]) + 1`
//!        - Left shear  `row[i] ^= row[j]` => `l_tail[j] = max(l_tail[j], l_tail[i] + 1); l_tail[i] += 1`
//!      Enforces `r_depth[c] + l_tail[r] <= cap` on every active entry `C[r, c] = 1` (plus depth-aware
//!      scoring!) so G50 generates brand-new algebraically diverse `d <= 4..8` AND unbounded `g-XOR`
//!      circuits for downstream `HyperFlux v24` + `G18` CP-SAT!

use std::collections::HashSet;
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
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
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline(always)]
    fn usize(&mut self, n: usize) -> usize {
        if n <= 1 { 0 } else { (self.next_u64() as usize) % n }
    }
}

#[derive(Clone)]
struct Matrix128 {
    rows: usize,
    cols: usize,
    row_masks: Vec<u128>,
    rank: usize,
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
        assert!(n <= 128 && m <= 128, "n,m > 128");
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
        let rank = Self::compute_rank(&row_masks, n);
        Self { rows: m, cols: n, row_masks, rank }
    }

    fn compute_rank(rows: &[u128], cols: usize) -> usize {
        let mut a = rows.to_vec();
        let mut r = 0usize;
        for c in 0..cols {
            let bit = 1u128 << c;
            if let Some(p) = (r..a.len()).find(|&i| (a[i] & bit) != 0) {
                a.swap(r, p);
                let piv = a[r];
                for i in (r + 1)..a.len() {
                    if (a[i] & bit) != 0 {
                        a[i] ^= piv;
                    }
                }
                r += 1;
            }
        }
        r
    }

    fn col_masks(&self) -> Vec<u128> {
        let mut cols = vec![0u128; self.cols];
        for (r, &rm) in self.row_masks.iter().enumerate() {
            let mut x = rm;
            while x != 0 {
                let c = x.trailing_zeros() as usize;
                cols[c] |= 1u128 << r;
                x &= x - 1;
            }
        }
        cols
    }

    fn invert(&self) -> Option<Self> {
        if self.rows != self.cols || self.rank != self.rows { return None; }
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
        Some(Self { rows: n, cols: n, row_masks: inv, rank: n })
    }
}

#[derive(Clone)]
struct Circuit {
    n: usize,
    gates: Vec<(u16, u16)>,
    outs: Vec<u16>,
    depth: usize,
    sig: u64,
}

impl Circuit {
    fn compact_and_verify(n: usize, mat: &Matrix128, gates: &[(u16, u16)], outs: &[u16]) -> Option<Self> {
        if outs.len() != mat.rows { return None; }
        let ng = gates.len();
        let mut alive = vec![false; n + ng];
        let mut stack: Vec<usize> = outs.iter().map(|&w| w as usize).collect();
        while let Some(w) = stack.pop() {
            if w >= n && !alive[w] {
                alive[w] = true;
                let (u, v) = gates[w - n];
                stack.push(u as usize);
                stack.push(v as usize);
            }
        }
        let mut remap = vec![u16::MAX; n + ng];
        for i in 0..n { remap[i] = i as u16; }
        let mut cg: Vec<(u16, u16)> = Vec::with_capacity(ng);
        for g in 0..ng {
            if alive[n + g] {
                let (u, v) = gates[g];
                let ru = remap[u as usize];
                let rv = remap[v as usize];
                if ru == rv || ru == u16::MAX || rv == u16::MAX { return None; }
                remap[n + g] = (n + cg.len()) as u16;
                cg.push(if ru < rv { (ru, rv) } else { (rv, ru) });
            }
        }
        let co: Vec<u16> = outs.iter().map(|&w| remap[w as usize]).collect();

        let mut masks = vec![0u128; n + cg.len()];
        let mut depths = vec![0usize; n + cg.len()];
        for i in 0..n { masks[i] = 1u128 << i; }
        let mut sig = 0u64;
        for (gi, &(u, v)) in cg.iter().enumerate() {
            let m = masks[u as usize] ^ masks[v as usize];
            masks[n + gi] = m;
            depths[n + gi] = depths[u as usize].max(depths[v as usize]) + 1;
            let h = ((m as u64) ^ ((m >> 64) as u64)).wrapping_mul(0x9E3779B97F4A7C15);
            sig ^= h ^ (h >> 29);
        }
        let mut max_d = 0usize;
        for (i, &ow) in co.iter().enumerate() {
            if ow == u16::MAX || masks[ow as usize] != mat.row_masks[i] { return None; }
            if depths[ow as usize] > max_d { max_d = depths[ow as usize]; }
        }
        Some(Self { n, gates: cg, outs: co, depth: max_d, sig })
    }

    fn save_slp(&self, path: &Path, comment: &str) {
        let mut s = String::with_capacity(self.gates.len() * 24 + 512);
        s.push_str(&format!("# {}\n", comment));
        for (gi, &(u, v)) in self.gates.iter().enumerate() {
            let un = if (u as usize) < self.n { format!("x{}", u) } else { format!("t{}", (u as usize) - self.n) };
            let vn = if (v as usize) < self.n { format!("x{}", v) } else { format!("t{}", (v as usize) - self.n) };
            s.push_str(&format!("t{} = {} ^ {}\n", gi, un, vn));
        }
        for (i, &ow) in self.outs.iter().enumerate() {
            let on = if (ow as usize) < self.n { format!("x{}", ow) } else { format!("t{}", (ow as usize) - self.n) };
            s.push_str(&format!("y{} = {}\n", i, on));
        }
        if let Some(p) = path.parent() { let _ = fs::create_dir_all(p); }
        fs::write(path, s).expect("write slp");
    }
}

#[derive(Clone)]
struct TwoSidedState {
    rows: Vec<u128>,
    cols: Vec<u128>,
    r_depth: Vec<u16>, // len = cols (right-side arrival depths)
    l_tail: Vec<u16>,  // len = rows (left-side output tail depths)
    total_wt: u32,
    unit_lines: u16,
    max_est_d: u16,
    left_ops: Vec<(u8, u8)>,  // row[i] ^= row[j]
    right_ops: Vec<(u8, u8)>, // col[a] ^= col[b]
    hash: u64,
}

#[inline(always)]
fn mix_set_elem(v: u128) -> u64 {
    let h = ((v as u64) ^ ((v >> 64) as u64).wrapping_mul(0xBF58476D1CE4E5B9))
        .wrapping_mul(0x9E3779B97F4A7C15);
    h ^ (h >> 31)
}

fn state_hash(rows: &[u128], cols: &[u128]) -> u64 {
    let mut h = 0u64;
    for &r in rows { h = h.wrapping_add(mix_set_elem(r)); }
    for &c in cols { h ^= mix_set_elem(c).rotate_left(17); }
    h
}

/// Exact max depth lower bound across all active entries `C[r, c] = 1`: `max(r_depth[c] + l_tail[r])`!
#[inline]
fn compute_max_est_d(rows: &[u128], r_depth: &[u16], l_tail: &[u16]) -> u16 {
    let mut md = 0u16;
    for (r, &rm) in rows.iter().enumerate() {
        if rm == 0 { continue; }
        let lt = l_tail[r];
        let mut x = rm;
        let mut max_rd = 0u16;
        while x != 0 {
            let c = x.trailing_zeros() as usize;
            if r_depth[c] > max_rd { max_rd = r_depth[c]; }
            x &= x - 1;
        }
        let d = lt + max_rd;
        if d > md { md = d; }
    }
    md
}

/// Reconstruct exact verified circuit from arbitrary rectangular `L_k..L_1 * A * R_1..R_l = C`
/// where every row of `C` has weight <= 1!
fn build_two_sided_circuit(
    orig_mat: &Matrix128,
    left_ops: &[(u8, u8)],
    right_ops: &[(u8, u8)],
    final_rows: &[u128],
    is_inverse: bool,
) -> Option<Circuit> {
    let m = orig_mat.rows;
    let n = orig_mat.cols;

    if !is_inverse {
        // M = L_1 ... L_k * C * R_l ... R_1 (works for ANY rectangular m x n!)
        let mut gates: Vec<(u16, u16)> = Vec::with_capacity(left_ops.len() + right_ops.len());
        let mut cur_w: Vec<u16> = (0..n as u16).collect();
        for &(a, b) in right_ops {
            let wa = cur_w[b as usize];
            let wb = cur_w[a as usize];
            let nw = (n + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            cur_w[b as usize] = nw;
        }
        // Apply C (each row has weight 0 or 1)
        let mut wp: Vec<Option<u16>> = vec![None; m];
        for r in 0..m {
            let rm = final_rows[r];
            let wt = rm.count_ones();
            if wt > 1 { return None; }
            if wt == 1 {
                let c = rm.trailing_zeros() as usize;
                wp[r] = Some(cur_w[c]);
            }
        }
        // Apply reverse left_ops (L_k .. L_1): wp[i] ^= wp[j]
        for &(i, j) in left_ops.iter().rev() {
            let wi = wp[i as usize];
            let wj = wp[j as usize];
            wp[i as usize] = match (wi, wj) {
                (x, None) => x,
                (None, Some(b)) => Some(b),
                (Some(a), Some(b)) if a == b => None,
                (Some(a), Some(b)) => {
                    let nw = (n + gates.len()) as u16;
                    gates.push(if a < b { (a, b) } else { (b, a) });
                    Some(nw)
                }
            };
        }
        let mut outs = Vec::with_capacity(m);
        for r in 0..m {
            outs.push(wp[r]?);
        }
        Circuit::compact_and_verify(n, orig_mat, &gates, &outs)
    } else {
        // Square invertible M^{-1}: M = R_1 ... R_l * P^{-1} * L_k ... L_1
        assert_eq!(m, n);
        let mut p_col = vec![0usize; n];
        for r in 0..n {
            if final_rows[r].count_ones() != 1 { return None; }
            p_col[r] = final_rows[r].trailing_zeros() as usize;
        }
        let mut gates: Vec<(u16, u16)> = Vec::with_capacity(left_ops.len() + right_ops.len());
        let mut cur_w: Vec<u16> = (0..n as u16).collect();
        for &(i, j) in left_ops {
            let wa = cur_w[i as usize];
            let wb = cur_w[j as usize];
            let nw = (n + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            cur_w[i as usize] = nw;
        }
        let mut wp = vec![0u16; n];
        for r in 0..n { wp[p_col[r]] = cur_w[r]; }
        for &(a, b) in right_ops.iter().rev() {
            let wa = wp[b as usize];
            let wb = wp[a as usize];
            let nw = (n + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            wp[b as usize] = nw;
        }
        Circuit::compact_and_verify(n, orig_mat, &gates, &wp)
    }
}

fn apply_move(
    parent: &TwoSidedState,
    is_col: bool,
    i: usize,
    j: usize,
    new_tw: u32,
    is_inverse: bool,
) -> TwoSidedState {
    let mut rows = parent.rows.clone();
    let mut cols = parent.cols.clone();
    let mut r_depth = parent.r_depth.clone();
    let mut l_tail = parent.l_tail.clone();
    let mut left_ops = parent.left_ops.clone();
    let mut right_ops = parent.right_ops.clone();

    if !is_col {
        let rj = rows[j];
        rows[i] ^= rj;
        let bit_i = 1u128 << i;
        let mut x = rj;
        while x != 0 {
            let c = x.trailing_zeros() as usize;
            cols[c] ^= bit_i;
            x &= x - 1;
        }
        if !is_inverse {
            let li_next = l_tail[i] + 1;
            if li_next > l_tail[j] { l_tail[j] = li_next; }
            l_tail[i] = li_next;
        } else {
            // In inverse mode, left_ops run forward on inputs (arrival depth on row index!)
            l_tail[i] = l_tail[i].max(l_tail[j]) + 1;
        }
        left_ops.push((i as u8, j as u8));
    } else {
        let cb = cols[j];
        cols[i] ^= cb;
        let bit_a = 1u128 << i;
        let mut x = cb;
        while x != 0 {
            let r = x.trailing_zeros() as usize;
            rows[r] ^= bit_a;
            x &= x - 1;
        }
        if !is_inverse {
            r_depth[j] = r_depth[j].max(r_depth[i]) + 1;
        } else {
            // In inverse mode, right_ops run in reverse on outputs!
            let rj_next = r_depth[j] + 1;
            if rj_next > r_depth[i] { r_depth[i] = rj_next; }
            r_depth[j] = rj_next;
        }
        right_ops.push((i as u8, j as u8));
    }

    let mut unit_lines = 0u16;
    for &r in &rows { if r.count_ones() <= 1 { unit_lines += 1; } }
    for &c in &cols { if c.count_ones() <= 1 { unit_lines += 1; } }
    let max_est_d = compute_max_est_d(&rows, &r_depth, &l_tail);
    let hash = state_hash(&rows, &cols);
    TwoSidedState { rows, cols, r_depth, l_tail, total_wt: new_tw, unit_lines, max_est_d, left_ops, right_ops, hash }
}

/// Predict resulting max depth bound of candidate shear `(is_col, i, j)` in O(wt)!
#[inline]
fn move_depth_ok(
    st: &TwoSidedState,
    is_col: bool,
    i: usize,
    j: usize,
    cap: u16,
    is_inverse: bool,
) -> (bool, u16) {
    if cap >= 99 {
        return (true, 0);
    }
    if !is_col {
        let new_ri = st.rows[i] ^ st.rows[j];
        if !is_inverse {
            let new_li = st.l_tail[i] + 1;
            let new_lj = st.l_tail[j].max(new_li);
            if new_li > cap || new_lj > cap { return (false, cap + 1); }
            let mut max_d = 0u16;
            let mut x = new_ri;
            while x != 0 {
                let c = x.trailing_zeros() as usize;
                let d = new_li + st.r_depth[c];
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                x &= x - 1;
            }
            let mut y = st.rows[j];
            while y != 0 {
                let c = y.trailing_zeros() as usize;
                let d = new_lj + st.r_depth[c];
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                y &= y - 1;
            }
            (true, max_d)
        } else {
            let new_li = st.l_tail[i].max(st.l_tail[j]) + 1;
            if new_li > cap { return (false, cap + 1); }
            let mut max_d = 0u16;
            let mut x = new_ri;
            while x != 0 {
                let c = x.trailing_zeros() as usize;
                let d = new_li + st.r_depth[c];
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                x &= x - 1;
            }
            (true, max_d)
        }
    } else {
        let new_ci = st.cols[i] ^ st.cols[j];
        if !is_inverse {
            let new_rj = st.r_depth[j].max(st.r_depth[i]) + 1;
            if new_rj > cap { return (false, cap + 1); }
            let mut max_d = 0u16;
            let mut x = st.cols[j];
            while x != 0 {
                let r = x.trailing_zeros() as usize;
                let d = st.l_tail[r] + new_rj;
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                x &= x - 1;
            }
            let mut y = new_ci;
            while y != 0 {
                let r = y.trailing_zeros() as usize;
                let d = st.l_tail[r] + st.r_depth[i];
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                y &= y - 1;
            }
            (true, max_d)
        } else {
            let new_rj = st.r_depth[j] + 1;
            let new_ri = st.r_depth[i].max(new_rj);
            if new_rj > cap || new_ri > cap { return (false, cap + 1); }
            let mut max_d = 0u16;
            let mut x = new_ci;
            while x != 0 {
                let r = x.trailing_zeros() as usize;
                let d = st.l_tail[r] + new_ri;
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                x &= x - 1;
            }
            let mut y = st.cols[j];
            while y != 0 {
                let r = y.trailing_zeros() as usize;
                let d = st.l_tail[r] + new_rj;
                if d > cap { return (false, d); }
                if d > max_d { max_d = d; }
                y &= y - 1;
            }
            (true, max_d)
        }
    }
}

fn run_g50_beam(
    mat_a: &Matrix128,
    orig_mat: &Matrix128,
    is_inverse: bool,
    cap: u16,
    beam_w: usize,
    seed: u64,
    mode: u8,
) -> Option<Circuit> {
    let m = mat_a.rows;
    let n = mat_a.cols;
    let init_cols = mat_a.col_masks();
    let init_wt: u32 = mat_a.row_masks.iter().map(|r| r.count_ones()).sum();
    let mut init_u = 0u16;
    for &r in &mat_a.row_masks { if r.count_ones() <= 1 { init_u += 1; } }
    for &c in &init_cols { if c.count_ones() <= 1 { init_u += 1; } }
    let max_steps = (init_wt as usize).saturating_mul(2).max((m + n) * 5);

    let mut rng = Rng::new(seed);
    let mut beam: Vec<TwoSidedState> = vec![TwoSidedState {
        rows: mat_a.row_masks.clone(),
        cols: init_cols,
        r_depth: vec![0u16; n],
        l_tail: vec![0u16; m],
        total_wt: init_wt,
        unit_lines: init_u,
        max_est_d: 0,
        left_ops: Vec::with_capacity(m * 4),
        right_ops: Vec::with_capacity(n * 4),
        hash: state_hash(&mat_a.row_masks, &mat_a.col_masks()),
    }];

    let allow_row = mode != 4;
    let allow_col = mode != 3;
    let is_rect = m != n;
    let mut best_circ: Option<Circuit> = None;

    for _step in 0..max_steps {
        if beam.is_empty() { break; }
        for st in &beam {
            if st.rows.iter().all(|&r| r.count_ones() <= 1) {
                if let Some(c) = build_two_sided_circuit(orig_mat, &st.left_ops, &st.right_ops, &st.rows, is_inverse) {
                    if c.depth <= cap as usize {
                        if best_circ.as_ref().map_or(true, |b| (c.gates.len(), c.depth) < (b.gates.len(), b.depth)) {
                            best_circ = Some(c);
                        }
                    }
                }
            }
        }
        if best_circ.is_some() { return best_circ; }

        let mut next_cands: Vec<(i64, usize, bool, u8, u8, u32)> = Vec::with_capacity(beam.len() * 12);

        for (b_idx, st) in beam.iter().enumerate() {
            let mut rw = [0u32; 128];
            let mut cw = [0u32; 128];
            for r in 0..m { rw[r] = st.rows[r].count_ones(); }
            for c in 0..n { cw[c] = st.cols[c].count_ones(); }

            let mut max_drop: i32 = i32::MIN;
            let mut raw: Vec<(i32, bool, u8, u8, u32, u16)> = Vec::with_capacity(256);

            let mut scan_axis = |lines: &[u128], wts: &[u32; 128], len_ax: usize, is_col: bool| {
                for i in 0..len_ax {
                    let wi = wts[i];
                    if wi == 0 || (!is_rect && wi <= 1) { continue; }
                    // For rectangular matrices, allow wi == 1 only if canceling an identical unit line (`wn == 0`)
                    let li = lines[i];
                    for j in 0..len_ax {
                        if i == j || wts[j] == 0 { continue; }
                        let lj = lines[j];
                        let wn = (li ^ lj).count_ones();
                        if !is_rect && wn == 0 { continue; }
                        if wi == 1 && wn != 0 { continue; }
                        let drop = (wi as i32) - (wn as i32);
                        if drop < -1 { continue; }
                        let (dok, d_est) = move_depth_ok(st, is_col, i, j, cap, is_inverse);
                        if !dok { continue; }
                        if drop > max_drop { max_drop = drop; }
                        if drop >= (max_drop - 1).max(0) {
                            raw.push((drop, is_col, i as u8, j as u8, wn, d_est));
                        }
                    }
                }
            };

            if allow_row { scan_axis(&st.rows, &rw, m, false); }
            if allow_col { scan_axis(&st.cols, &cw, n, true); }

            let drop_floor = if max_drop >= 2 {
                max_drop - 1
            } else if max_drop >= 1 {
                if mode == 2 { 0 } else { 1 }
            } else {
                0
            };

            let mut local_moves: Vec<(i64, bool, u8, u8, u32)> = Vec::with_capacity(64);
            for &(drop, is_col, iu, ju, wn, d_est) in &raw {
                if drop < drop_floor { continue; }
                let i = iu as usize;
                let j = ju as usize;
                let (lines, wts, len_ax) = if is_col { (&st.cols, &cw, n) } else { (&st.rows, &rw, m) };
                let ln = lines[i] ^ lines[j];

                let mut la_self: i32 = 0;
                let mut la_other_max: i32 = 0;
                let mut la_other_cnt: i32 = 0;
                let mut la_new_units: i32 = 0;
                if ln != 0 {
                    for k in 0..len_ax {
                        if k == i || k == j || wts[k] == 0 { continue; }
                        let wk = wts[k];
                        let wc = (ln ^ lines[k]).count_ones();
                        if wc < wn {
                            let d1 = (wn - wc) as i32;
                            if d1 > la_self { la_self = d1; }
                            if wc <= 1 { la_new_units += 1; }
                        }
                        if wk > 1 && wc < wk {
                            let d2 = (wk - wc) as i32;
                            if d2 > la_other_max { la_other_max = d2; }
                            if d2 >= 2 { la_other_cnt += d2; }
                            if wc <= 1 { la_new_units += 1; }
                        }
                    }
                }

                let mut cross_units: i32 = 0;
                let mut x = lines[j];
                let other_wts = if is_col { &rw } else { &cw };
                let other_lines = if is_col { &st.rows } else { &st.cols };
                let bit_i = 1u128 << i;
                while x != 0 {
                    let c = x.trailing_zeros() as usize;
                    let had = (other_lines[c] & bit_i) != 0;
                    if had && other_wts[c] == 2 {
                        cross_units += 1;
                    } else if !had && other_wts[c] == 1 {
                        cross_units -= 1;
                    }
                    x &= x - 1;
                }

                if drop == 0 && max_drop >= 1 && la_other_max < 2 && la_self < 2 {
                    continue;
                }

                let mut sc: i64 = (drop as i64) * 140_000;
                if wn == 0 {
                    sc += 550_000;
                } else if wn == 1 {
                    sc += 480_000;
                } else if wn == 2 {
                    sc += if mode == 1 { 75_000 } else { 40_000 };
                } else if wn == 3 {
                    sc += if mode == 1 { 24_000 } else { 10_000 };
                }
                sc += (cross_units as i64) * 95_000;
                sc += (la_new_units as i64) * 55_000;
                sc += (la_self as i64) * 24_000 + (la_other_max as i64) * 30_000 + (la_other_cnt as i64) * 4_000;
                if cap < 99 {
                    // Depth-bounded pressure: strongly reward shallower active depth!
                    sc -= (d_est as i64) * 45_000;
                }
                sc += (rng.usize(997) as i64) * if mode == 2 { 35 } else { 8 };
                let new_tw = (st.total_wt as i32 - drop) as u32;
                local_moves.push((sc, is_col, iu, ju, new_tw));
            }

            if local_moves.is_empty() {
                // Depth-legal minimum-increase fallback
                let mut best_inc = i32::MAX;
                let mut best_mv: Option<(bool, u8, u8, u32)> = None;
                let mut fb = |lines: &[u128], wts: &[u32; 128], len_ax: usize, is_col: bool| {
                    for i in 0..len_ax {
                        if wts[i] <= 1 { continue; }
                        for j in 0..len_ax {
                            if i == j || (lines[i] & lines[j]) == 0 { continue; }
                            let wn = (lines[i] ^ lines[j]).count_ones();
                            if !is_rect && wn == 0 { continue; }
                            let (dok, _) = move_depth_ok(st, is_col, i, j, cap, is_inverse);
                            if !dok { continue; }
                            let inc = (wn as i32) - (wts[i] as i32);
                            if inc < best_inc {
                                best_inc = inc;
                                best_mv = Some((is_col, i as u8, j as u8, (st.total_wt as i32 + inc) as u32));
                            }
                        }
                    }
                };
                if allow_row { fb(&st.rows, &rw, m, false); }
                if allow_col { fb(&st.cols, &cw, n, true); }
                if let Some((ic, iu, ju, ntw)) = best_mv {
                    local_moves.push((-500_000 - (best_inc as i64) * 100_000, ic, iu, ju, ntw));
                }
            }

            local_moves.sort_unstable_by(|a, b| b.0.cmp(&a.0));
            let take_k = if beam_w <= 1 { 1 } else { 4.min(local_moves.len()) };
            for &(lsc, is_col, iu, ju, new_tw) in local_moves.iter().take(take_k) {
                let gsc = -((new_tw as i64) * 180_000) + (st.unit_lines as i64) * 30_000
                    - if cap < 99 { (st.max_est_d as i64) * 60_000 } else { 0 }
                    + lsc / 4;
                next_cands.push((gsc, b_idx, is_col, iu, ju, new_tw));
            }
        }

        next_cands.sort_unstable_by(|a, b| b.0.cmp(&a.0));
        let mut new_beam: Vec<TwoSidedState> = Vec::with_capacity(beam_w);
        let mut seen_h: HashSet<u64> = HashSet::with_capacity(beam_w * 4);
        for (_gsc, b_idx, is_col, iu, ju, new_tw) in next_cands {
            if new_beam.len() >= beam_w { break; }
            let child = apply_move(&beam[b_idx], is_col, iu as usize, ju as usize, new_tw, is_inverse);
            if cap < 99 && child.max_est_d > cap { continue; }
            if !seen_h.insert(child.hash) { continue; }
            new_beam.push(child);
        }
        beam = new_beam;
    }
    best_circ
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("Usage: g50_slbeam <mat.txt> <out.slp> [--cap D] [--runs R] [--beam B] [--threads T] [--seed S] [--dump-bank DIR]");
        std::process::exit(1);
    }
    let mat_p = PathBuf::from(&args[1]);
    let out_p = PathBuf::from(&args[2]);
    let mut cap = 99u16;
    let mut runs = 40usize;
    let mut beam_w = 8usize;
    let mut threads = 20usize;
    let mut seed = 50202612u64;
    let mut dump_bank: Option<PathBuf> = None;

    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
            "--runs" => { runs = args[i + 1].parse().unwrap(); i += 2; }
            "--beam" => { beam_w = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            "--dump-bank" => { dump_bank = Some(PathBuf::from(&args[i + 1])); i += 2; }
            other => panic!("Unknown arg: {}", other),
        }
    }

    let t0 = Instant::now();
    let mat = Arc::new(Matrix128::load(&mat_p));
    let mat_inv = mat.invert().map(Arc::new);
    println!(
        "[G50-SLBEAM] {}x{} rank={} invertible={} cap={} runs={} beam={} threads={}",
        mat.rows, mat.cols, mat.rank, mat_inv.is_some(), cap, runs, beam_w, threads
    );

    let results: Arc<Mutex<Vec<Circuit>>> = Arc::new(Mutex::new(Vec::new()));
    let next_job = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let mut handles = Vec::new();

    for _ in 0..threads.min(runs.max(1)) {
        let mat_c = Arc::clone(&mat);
        let inv_c = mat_inv.clone();
        let res_c = Arc::clone(&results);
        let job_c = Arc::clone(&next_job);
        handles.push(thread::spawn(move || {
            loop {
                let r = job_c.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if r >= runs { break; }
                let use_inv = inv_c.is_some() && (r % 2 == 1);
                let mode = (r / 2 % 5) as u8;
                let a = if use_inv { inv_c.as_ref().unwrap().as_ref() } else { mat_c.as_ref() };
                let rseed = seed ^ ((r as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15));
                if let Some(c) = run_g50_beam(a, &mat_c, use_inv, cap, beam_w, rseed, mode) {
                    res_c.lock().unwrap().push(c);
                }
            }
        }));
    }
    for h in handles { h.join().unwrap(); }

    let mut all = results.lock().unwrap().clone();
    all.sort_by_key(|c| (c.gates.len(), c.depth));
    let mut uniq: Vec<Circuit> = Vec::new();
    let mut seen_s = HashSet::new();
    for c in all {
        if seen_s.insert(c.sig) {
            uniq.push(c);
        }
    }
    let elapsed = t0.elapsed().as_secs_f64();
    if let Some(best) = uniq.first() {
        best.save_slp(&out_p, &format!("G50-SLBeam {}@{}", best.gates.len(), best.depth));
        if let Some(ref bdir) = dump_bank {
            let _ = fs::create_dir_all(bdir);
            for (idx, c) in uniq.iter().take(16).enumerate() {
                let fp = bdir.join(format!("g50_{:02}_xor{}_d{}.slp", idx, c.gates.len(), c.depth));
                c.save_slp(&fp, &format!("G50-SLBeam bank {}@{}", c.gates.len(), c.depth));
            }
        }
        println!(
            "[G50-SLBEAM DONE] elapsed={:.2}s feasible={}/{} best={}@{} (unique={})",
            elapsed, uniq.len(), runs, best.gates.len(), best.depth, uniq.len()
        );
    } else {
        println!("[G50-SLBEAM DONE] elapsed={:.2}s feasible=0/{} at cap={}", elapsed, runs, cap);
    }
}
