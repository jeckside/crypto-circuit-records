//! G34-v2: Pure-Rust Two-Sided `SL(n, F_2) x SL(n, F_2)` Row+Column Lookahead Beam-Search (`sl_reduce_beam.rs`).
//!
//! Unifies and generalizes Xiang (CRYPTO 2020) & Lin (ASIACRYPT 2021) into a true TWO-SIDED
//! middle-meet invertible factorization engine:
//!     L_k ... L_1 * A * R_1 ... R_l = P   (for BOTH A = M and A = M^{-1}!)
//! yielding:
//!   - A = M      =>  M = L_1 ... L_k * P     * R_l ... R_1
//!   - A = M^{-1} =>  M = R_1 ... R_l * P^{-1} * L_k ... L_1
//!
//! Key mathematical breakthroughs over 1-sided row reduction:
//!   1) Joint Row + Column Search Space (`2*n*(n-1)` elementary shears per step):
//!      Maintains BOTH `rows[0..n]` and `cols[0..n]` in exact lockstep (`O(wt)` update),
//!      immediately spotting cross-axis cancellations (when row ops align two columns or vice versa!).
//!   2) Exact Order-Independent 2-Step Cascade Lookahead:
//!      Pass 1 scans all `2*n*(n-1)` moves in microseconds to find exact `max_drop`;
//!      Pass 2 computes exact 2-step cascade gain (`la_self`, `la_other_max`, `la_other_sum`)
//!      plus newly created unit rows & unit columns!
//!   3) Smart Zero-Drop & Minimum-Increase Bridge Pivots:
//!      When `max_drop == 0`, scores zero-drop moves by exact 2-step lookahead (`>= +2` cascade);
//!      if even zero-drop is empty, selects the minimum-weight-increase pivot across both axes.
//!   4) Multi-Mode Beam Diversity (`mode 0..3`: max-drop+cascade, light-line creation, zero-drop pivots,
//!      balanced row/col) producing a rich bank of algebraically distinct `s-XOR` basins for
//!      downstream `HyperFlux v20b` (`--dual`) + `G18` Super-Bank CP-SAT!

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
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        self.0 = x; x
    }
    #[inline(always)]
    fn usize(&mut self, n: usize) -> usize { (self.next_u64() as usize) % n }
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
        Self { rows: m, cols: n, row_masks }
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
    n: usize,
    gates: Vec<(u16, u16)>,
    outs: Vec<u16>,
    depth: usize,
    sig: u64,
}

impl Circuit {
    fn compact_and_verify(n: usize, mat: &Matrix128, gates: &[(u16, u16)], outs: &[u16]) -> Option<Self> {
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
            if masks[ow as usize] != mat.row_masks[i] { return None; }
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
    total_wt: u32,
    unit_lines: u16,
    left_ops: Vec<(u8, u8)>,  // row[i] ^= row[j]
    right_ops: Vec<(u8, u8)>, // col[a] ^= col[b]
    hash: u64,
}

#[inline(always)]
fn mix_row(v: u128, idx: usize) -> u64 {
    let h = ((v as u64)
        ^ ((v >> 64) as u64).wrapping_mul(0xBF58476D1CE4E5B9)
        ^ ((idx as u64).wrapping_mul(0x94D049BB133111EB)))
        .wrapping_mul(0x9E3779B97F4A7C15);
    h ^ (h >> 31)
}

#[inline(always)]
fn mix_set_elem(v: u128) -> u64 {
    let h = ((v as u64) ^ ((v >> 64) as u64).wrapping_mul(0xBF58476D1CE4E5B9))
        .wrapping_mul(0x9E3779B97F4A7C15);
    h ^ (h >> 31)
}

fn state_hash(rows: &[u128], cols: &[u128]) -> u64 {
    // Permutation-invariant hash over multiset of row masks + col masks!
    let mut h = 0u64;
    for &r in rows { h = h.wrapping_add(mix_set_elem(r)); }
    for &c in cols { h ^= mix_set_elem(c).rotate_left(17); }
    let _ = mix_row(0, 0);
    h
}

/// Convert two-sided reduction `L_k..L_1 * A * R_1..R_l = P` into exact verified circuit for `orig_mat`!
fn build_two_sided_circuit(
    n: usize,
    orig_mat: &Matrix128,
    left_ops: &[(u8, u8)],
    right_ops: &[(u8, u8)],
    final_rows: &[u128],
    is_inverse: bool,
) -> Option<Circuit> {
    let mut p_col = vec![0usize; n];
    for r in 0..n {
        if final_rows[r].count_ones() != 1 { return None; }
        p_col[r] = final_rows[r].trailing_zeros() as usize;
    }

    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(left_ops.len() + right_ops.len());
    let mut cur_w: Vec<u16> = (0..n as u16).collect();

    if !is_inverse {
        // M = L_1 ... L_k * P * R_l ... R_1
        // 1) Forward right_ops (R_1 .. R_l): col[a] ^= col[b] acts on x as w[b] ^= w[a]!
        for &(a, b) in right_ops {
            let wa = cur_w[b as usize];
            let wb = cur_w[a as usize];
            let nw = (n + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            cur_w[b as usize] = nw;
        }
        // 2) Apply permutation P: w_p[r] = w[p_col[r]]
        let mut wp = vec![0u16; n];
        for r in 0..n { wp[r] = cur_w[p_col[r]]; }
        // 3) Reverse left_ops (L_k .. L_1): row[i] ^= row[j] acts as wp[i] ^= wp[j]!
        for &(i, j) in left_ops.iter().rev() {
            let wa = wp[i as usize];
            let wb = wp[j as usize];
            let nw = (n + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            wp[i as usize] = nw;
        }
        Circuit::compact_and_verify(n, orig_mat, &gates, &wp)
    } else {
        // M = R_1 ... R_l * P^{-1} * L_k ... L_1
        // 1) Forward left_ops (L_1 .. L_k): wp[i] ^= wp[j]
        for &(i, j) in left_ops {
            let wa = cur_w[i as usize];
            let wb = cur_w[j as usize];
            let nw = (n + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
            cur_w[i as usize] = nw;
        }
        // 2) Apply P^{-1}: wp[p_col[r]] = cur_w[r]
        let mut wp = vec![0u16; n];
        for r in 0..n { wp[p_col[r]] = cur_w[r]; }
        // 3) Reverse right_ops (R_l .. R_1): col[a] ^= col[b] acts as wp[b] ^= wp[a]!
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

/// Apply either a row op (`is_col=false`: `rows[i] ^= rows[j]`) or col op (`is_col=true`: `cols[i] ^= cols[j]`)
/// keeping `rows` and `cols` in exact lockstep!
fn apply_move(parent: &TwoSidedState, is_col: bool, i: usize, j: usize, new_tw: u32) -> TwoSidedState {
    let mut rows = parent.rows.clone();
    let mut cols = parent.cols.clone();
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
        right_ops.push((i as u8, j as u8));
    }

    let mut unit_lines = 0u16;
    for &r in &rows { if r.count_ones() == 1 { unit_lines += 1; } }
    for &c in &cols { if c.count_ones() == 1 { unit_lines += 1; } }
    let hash = state_hash(&rows, &cols);
    TwoSidedState { rows, cols, total_wt: new_tw, unit_lines, left_ops, right_ops, hash }
}

/// Run ONE Two-Sided `SL(n, F_2) x SL(n, F_2)` Beam Search on `mat_a`!
fn run_two_sided_beam(
    mat_a: &Matrix128,
    orig_mat: &Matrix128,
    is_inverse: bool,
    beam_w: usize,
    seed: u64,
    mode: u8,
) -> Option<Circuit> {
    let n = mat_a.rows;
    let init_cols = mat_a.col_masks();
    let init_wt: u32 = mat_a.row_masks.iter().map(|r| r.count_ones()).sum();
    let mut init_u = 0u16;
    for &r in &mat_a.row_masks { if r.count_ones() == 1 { init_u += 1; } }
    for &c in &init_cols { if c.count_ones() == 1 { init_u += 1; } }
    let max_steps = (init_wt as usize).saturating_mul(2).max(n * 8);

    let mut rng = Rng::new(seed);
    let mut beam: Vec<TwoSidedState> = vec![TwoSidedState {
        rows: mat_a.row_masks.clone(),
        cols: init_cols,
        total_wt: init_wt,
        unit_lines: init_u,
        left_ops: Vec::with_capacity(n * 4),
        right_ops: Vec::with_capacity(n * 4),
        hash: state_hash(&mat_a.row_masks, &mat_a.col_masks()),
    }];

    // Allow pure-row (`axis_mode=1`), pure-col (`axis_mode=2`), or full two-sided (`axis_mode=0`)!
    let allow_row = mode != 4;
    let allow_col = mode != 3;

    let mut best_circ: Option<Circuit> = None;

    for _step in 0..max_steps {
        if beam.is_empty() { break; }
        for st in &beam {
            if st.total_wt == n as u32 {
                if let Some(c) = build_two_sided_circuit(n, orig_mat, &st.left_ops, &st.right_ops, &st.rows, is_inverse) {
                    if best_circ.as_ref().map_or(true, |b| (c.gates.len(), c.depth) < (b.gates.len(), b.depth)) {
                        best_circ = Some(c);
                    }
                }
            }
        }
        if best_circ.is_some() { return best_circ; }

        // Global candidate list: `(gsc, b_idx, is_col, i, j, new_tw)`
        let mut next_cands: Vec<(i64, usize, bool, u8, u8, u32)> = Vec::with_capacity(beam.len() * 12);

        for (b_idx, st) in beam.iter().enumerate() {
            let mut rw = [0u32; 128];
            let mut cw = [0u32; 128];
            for r in 0..n { rw[r] = st.rows[r].count_ones(); }
            for c in 0..n { cw[c] = st.cols[c].count_ones(); }

            // Pass 1: find exact `max_drop` across ALL `2 * n * (n - 1)` row + col moves!
            let mut max_drop: i32 = i32::MIN;
            let mut raw: Vec<(i32, bool, u8, u8, u32)> = Vec::with_capacity(256);

            let mut scan_axis = |lines: &[u128], wts: &[u32; 128], is_col: bool| {
                for i in 0..n {
                    let wi = wts[i];
                    if wi <= 1 { continue; }
                    let li = lines[i];
                    for j in 0..n {
                        if i == j { continue; }
                        let lj = lines[j];
                        // Quick lower-bound reject if popcount can't beat max_drop - 1!
                        let wn = (li ^ lj).count_ones();
                        if wn == 0 { continue; }
                        let drop = (wi as i32) - (wn as i32);
                        if drop < -1 { continue; }
                        if drop > max_drop { max_drop = drop; }
                        if drop >= (max_drop - 1).max(0) {
                            raw.push((drop, is_col, i as u8, j as u8, wn));
                        }
                    }
                }
            };

            if allow_row { scan_axis(&st.rows, &rw, false); }
            if allow_col { scan_axis(&st.cols, &cw, true); }

            // If `max_drop <= 0`, also gather best `drop == 0` (or `drop == -1` if none!) moves!
            let drop_floor = if max_drop >= 2 {
                max_drop - 1
            } else if max_drop >= 1 {
                if mode == 2 { 0 } else { 1 }
            } else {
                0
            };

            let mut local_moves: Vec<(i64, bool, u8, u8, u32)> = Vec::with_capacity(64);

            for &(drop, is_col, iu, ju, wn) in &raw {
                if drop < drop_floor { continue; }
                let i = iu as usize;
                let j = ju as usize;
                let (lines, wts) = if is_col { (&st.cols, &cw) } else { (&st.rows, &rw) };
                let ln = lines[i] ^ lines[j];

                // Exact 2-step lookahead on SAME axis (self-cancel + cascade-cancel on other lines!)
                let mut la_self: i32 = 0;
                let mut la_other_max: i32 = 0;
                let mut la_other_cnt: i32 = 0;
                let mut la_new_units: i32 = 0;
                for k in 0..n {
                    if k == i || k == j { continue; }
                    let wk = wts[k];
                    let wc = (ln ^ lines[k]).count_ones();
                    if wc < wn {
                        let d1 = (wn - wc) as i32;
                        if d1 > la_self { la_self = d1; }
                        if wc == 1 { la_new_units += 1; }
                    }
                    if wk > 1 && wc < wk {
                        let d2 = (wk - wc) as i32;
                        if d2 > la_other_max { la_other_max = d2; }
                        if d2 >= 2 { la_other_cnt += d2; }
                        if wc == 1 { la_new_units += 1; }
                    }
                }

                // ALSO check CROSS-AXIS unit-line bonus!
                // Flipping row `i` by `row[j]` changes column weights on `c in supp(row[j])`:
                // count how many columns drop from weight 2 -> weight 1 (instant free unit columns!)
                let mut cross_units: i32 = 0;
                let mut x = lines[j];
                let other_wts = if is_col { &rw } else { &cw };
                let bit_i = 1u128 << i;
                let other_lines = if is_col { &st.rows } else { &st.cols };
                while x != 0 {
                    let c = x.trailing_zeros() as usize;
                    let had = (other_lines[c] & bit_i) != 0;
                    if had && other_wts[c] == 2 {
                        cross_units += 1;
                    } else if !had && other_wts[c] == 1 {
                        cross_units -= 1; // broke a unit line on the cross axis!
                    }
                    x &= x - 1;
                }

                if drop == 0 && max_drop >= 1 && la_other_max < 2 && la_self < 2 {
                    continue;
                }

                let mut sc: i64 = (drop as i64) * 140_000;
                if wn == 1 {
                    sc += 480_000;
                } else if wn == 2 {
                    sc += if mode == 1 { 75_000 } else { 40_000 };
                } else if wn == 3 {
                    sc += if mode == 1 { 24_000 } else { 10_000 };
                }
                sc += (cross_units as i64) * 95_000;
                sc += (la_new_units as i64) * 55_000;
                if mode == 1 {
                    sc += (la_self as i64) * 28_000 + (la_other_max as i64) * 34_000 + (la_other_cnt as i64) * 5_000;
                    sc -= (wn as i64) * 2_800;
                } else {
                    sc += (la_self as i64) * 22_000 + (la_other_max as i64) * 28_000 + (la_other_cnt as i64) * 3_000;
                }
                // Slight tie-break jitter for beam diversity
                let jit = (rng.usize(997) as i64) * if mode == 2 { 35 } else { 8 };
                sc += jit;

                let new_tw = (st.total_wt as i32 - drop) as u32;
                local_moves.push((sc, is_col, iu, ju, new_tw));
            }

            if local_moves.is_empty() {
                // Smart Minimum-Increase Fallback across BOTH axes!
                let mut best_inc = i32::MAX;
                let mut best_mv: Option<(bool, u8, u8, u32)> = None;
                let mut fallback_axis = |lines: &[u128], wts: &[u32; 128], is_col: bool| {
                    for i in 0..n {
                        if wts[i] <= 1 { continue; }
                        for j in 0..n {
                            if i == j || (lines[i] & lines[j]) == 0 { continue; }
                            let wn = (lines[i] ^ lines[j]).count_ones();
                            if wn == 0 { continue; }
                            let inc = (wn as i32) - (wts[i] as i32);
                            if inc < best_inc {
                                best_inc = inc;
                                best_mv = Some((is_col, i as u8, j as u8, (st.total_wt as i32 + inc) as u32));
                            }
                        }
                    }
                };
                if allow_row { fallback_axis(&st.rows, &rw, false); }
                if allow_col { fallback_axis(&st.cols, &cw, true); }
                if let Some((ic, iu, ju, ntw)) = best_mv {
                    local_moves.push((-500_000 - (best_inc as i64) * 100_000, ic, iu, ju, ntw));
                }
            }

            local_moves.sort_unstable_by(|a, b| b.0.cmp(&a.0));
            let take_k = if beam_w <= 1 { 1 } else { 4.min(local_moves.len()) };
            for &(lsc, is_col, iu, ju, new_tw) in local_moves.iter().take(take_k) {
                let gsc = -((new_tw as i64) * 180_000) + (st.unit_lines as i64) * 30_000 + lsc / 4;
                next_cands.push((gsc, b_idx, is_col, iu, ju, new_tw));
            }
        }

        next_cands.sort_unstable_by(|a, b| b.0.cmp(&a.0));
        let mut new_beam: Vec<TwoSidedState> = Vec::with_capacity(beam_w);
        let mut seen_h: HashSet<u64> = HashSet::with_capacity(beam_w * 4);

        for (_gsc, b_idx, is_col, iu, ju, new_tw) in next_cands {
            if new_beam.len() >= beam_w { break; }
            let child = apply_move(&beam[b_idx], is_col, iu as usize, ju as usize, new_tw);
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
        eprintln!(
            "Usage: sl_reduce_beam <matrix.txt> <out.slp> [--beam B] [--runs N] [--threads T] [--seed S] [--dump-dir DIR]"
        );
        std::process::exit(1);
    }
    let mat_p = PathBuf::from(&args[1]);
    let out_p = PathBuf::from(&args[2]);
    let mut beam_w: usize = 16;
    let mut runs: usize = 24;
    let mut threads: usize = 4;
    let mut seed: u64 = 20261215;
    let mut dump_dir: Option<PathBuf> = None;

    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--beam" => { beam_w = args[i + 1].parse().unwrap(); i += 2; }
            "--runs" => { runs = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            "--dump-dir" => { dump_dir = Some(PathBuf::from(&args[i + 1])); i += 2; }
            other => panic!("Unknown arg: {}", other),
        }
    }

    let t0 = Instant::now();
    let mat = Arc::new(Matrix128::load(&mat_p));
    assert_eq!(mat.rows, mat.cols, "G34 Two-Sided SL-Beam requires invertible square matrix");
    let mat_inv = Arc::new(mat.invert().expect("matrix not invertible"));

    let variants: Arc<Vec<(Arc<Matrix128>, bool, &'static str)>> = Arc::new(vec![
        (Arc::clone(&mat), false, "M(2-sided)"),
        (Arc::clone(&mat_inv), true, "M^-1(2-sided)"),
    ]);

    let next_job = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let best: Arc<Mutex<Option<Circuit>>> = Arc::new(Mutex::new(None));
    let elites: Arc<Mutex<Vec<Circuit>>> = Arc::new(Mutex::new(Vec::new()));
    let seen_sigs: Arc<Mutex<HashSet<u64>>> = Arc::new(Mutex::new(HashSet::new()));

    let mut handles = Vec::new();
    for tid in 0..threads.max(1) {
        let mat_c = Arc::clone(&mat);
        let vars_c = Arc::clone(&variants);
        let nj_c = Arc::clone(&next_job);
        let best_c = Arc::clone(&best);
        let elites_c = Arc::clone(&elites);
        let sigs_c = Arc::clone(&seen_sigs);
        let out_pc = out_p.clone();

        handles.push(thread::spawn(move || {
            loop {
                let r = nj_c.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if r >= runs { break; }
                let (ref ma, is_inv, vname) = vars_c[r % 2];
                // Mix full 2-sided modes (0, 1, 2) predominantly + occasional 1-sided (3, 4) for diversity
                let mode = match (r / 2) % 5 {
                    0 => 0,
                    1 => 1,
                    2 => 2,
                    3 => 0,
                    _ => if (r % 4) < 2 { 1 } else { 2 },
                };
                let bw = if r < 2 { beam_w } else { (beam_w / 2).max(4) + (r % beam_w.max(1)) };
                let rseed = seed ^ ((r as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)) ^ ((tid as u64) << 40);

                if let Some(c) = run_two_sided_beam(ma, &mat_c, is_inv, bw, rseed, mode) {
                    {
                        let mut b = best_c.lock().unwrap();
                        let better = match &*b {
                            None => true,
                            Some(old) => (c.gates.len(), c.depth) < (old.gates.len(), old.depth),
                        };
                        if better {
                            println!(
                                "  [G34v2-SL2S r={:02} t={:5.2}s {} m={} B={}] NEW BEST {}@{}",
                                r, t0.elapsed().as_secs_f64(), vname, mode, bw, c.gates.len(), c.depth
                            );
                            c.save_slp(&out_pc, &format!("G34v2 Two-Sided SL-Beam {}@{} ({})", c.gates.len(), c.depth, vname));
                            *b = Some(c.clone());
                        }
                    }
                    if sigs_c.lock().unwrap().insert(c.sig) {
                        let mut el = elites_c.lock().unwrap();
                        el.push(c);
                        if el.len() > 24 {
                            el.sort_by_key(|x| (x.gates.len(), x.depth));
                            el.truncate(16);
                        }
                    }
                }
            }
        }));
    }
    for h in handles { h.join().unwrap(); }

    let elapsed = t0.elapsed().as_secs_f64();
    let b = best.lock().unwrap();
    let el = elites.lock().unwrap();
    if let Some(ref ddir) = dump_dir {
        let _ = fs::create_dir_all(ddir);
        let mut sorted = el.clone();
        sorted.sort_by_key(|x| (x.gates.len(), x.depth));
        for (idx, c) in sorted.iter().take(12).enumerate() {
            let fp = ddir.join(format!("sl2s_{:02}_xor{}_d{}.slp", idx, c.gates.len(), c.depth));
            c.save_slp(&fp, &format!("G34v2 Two-Sided SL-Beam elite {}@{}", c.gates.len(), c.depth));
        }
    }
    if let Some(ref c) = *b {
        println!(
            "[G34v2-SL2S DONE] best={}@{} | unique_elites={} runs={} beam={} elapsed={:.2}s",
            c.gates.len(), c.depth, el.len(), runs, beam_w, elapsed
        );
    } else {
        println!("[G34v2-SL2S DONE] NO SOLUTION (elapsed={:.2}s)", elapsed);
    }
}
