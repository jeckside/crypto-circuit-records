//! G37: Pure-Rust Two-Sided `g-XOR` Middle-Meet Beam Synthesizer (`gxor_beam.rs`).
//!
//! Lifts the in-place `s-XOR` bottleneck of G34 (`sl_reduce_beam.rs`) to FULL general `g-XOR`
//! circuits on arbitrary `m x n` GF(2) matrices (`m, n <= 128`, square OR rectangular!):
//!   - Move A (Input-Side Generalized Column-Pair Factoring, `g-XOR`):
//!       Pick ANY column pair `(u, v)` sharing `k = popcount(col[u] & col[v]) >= 2` rows.
//!       Create reusable wire `w_c = w_u ^ w_v` (`col[c] = col[u] & col[v]`), clearing `col[u], col[v]`
//!       on those `k` rows while keeping `w_u, w_v` alive for all remaining rows!
//!       Exact net gate saving: `k - 1` (`total_wt` drops by `k`, `+1` gate).
//!   - Move B (Output-Side Acyclic Row-Cancellation, `g-XOR`):
//!       Pick ANY acyclic row pair `(i, j)` with `drop = wt(r_i) - wt(r_i ^ r_j) >= 2`
//!       (or `wt(r_i ^ r_j) == 0` -> FREE duplicate-row alias, 0 gates!).
//!       Replace `r_i <- r_i ^ r_j` and record output-side `y_i = y_i_new ^ y_j` while keeping
//!       `y_j` intact for reuse by arbitrary other rows!
//!       Guaranteed 100% acyclic via exact transitive reachability bitmask `out_anc[0..m]`.
//!   - Joint Beam Search (`B = 8..32`) directly minimizing exact upper bound:
//!       `G_est = |col_ops| + |row_ops| + sum_{r: wt(r) > 0} (wt(r) - 1)`
//!     with 2-step cascade lookahead across BOTH axes AND Primal (`M`) + Tellegen-Dual (`M^T`)!

use std::collections::HashSet;
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Instant;

const MAX_WORDS: usize = 12; // up to 768 active columns (`n + col_ops <= 768`)
const MAX_COLS: usize = MAX_WORDS * 64;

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

    fn transpose(&self) -> Self {
        let mut t = vec![0u128; self.cols];
        for (r, &rm) in self.row_masks.iter().enumerate() {
            let mut x = rm;
            while x != 0 {
                let c = x.trailing_zeros() as usize;
                t[c] |= 1u128 << r;
                x &= x - 1;
            }
        }
        Self { rows: self.cols, cols: self.rows, row_masks: t }
    }
}

#[derive(Clone)]
struct Circuit {
    n_in: usize,
    gates: Vec<(u16, u16)>,
    outs: Vec<u16>,
    depth: usize,
    sig: u64,
}

impl Circuit {
    fn compact_and_verify(n_in: usize, mat: &Matrix128, gates: &[(u16, u16)], outs: &[u16]) -> Option<Self> {
        let ng = gates.len();
        let mut alive = vec![false; n_in + ng];
        let mut stack: Vec<usize> = outs.iter().map(|&w| w as usize).collect();
        while let Some(w) = stack.pop() {
            if w >= n_in && !alive[w] {
                alive[w] = true;
                let (u, v) = gates[w - n_in];
                stack.push(u as usize);
                stack.push(v as usize);
            }
        }
        let mut remap = vec![u16::MAX; n_in + ng];
        for i in 0..n_in { remap[i] = i as u16; }
        let mut cg: Vec<(u16, u16)> = Vec::with_capacity(ng);
        for g in 0..ng {
            if alive[n_in + g] {
                let (u, v) = gates[g];
                let ru = remap[u as usize];
                let rv = remap[v as usize];
                remap[n_in + g] = (n_in + cg.len()) as u16;
                cg.push(if ru < rv { (ru, rv) } else { (rv, ru) });
            }
        }
        let co: Vec<u16> = outs.iter().map(|&w| remap[w as usize]).collect();

        let mut masks = vec![0u128; n_in + cg.len()];
        let mut depths = vec![0usize; n_in + cg.len()];
        for i in 0..n_in { masks[i] = 1u128 << i; }
        let mut sig = 0u64;
        for (gi, &(u, v)) in cg.iter().enumerate() {
            let m = masks[u as usize] ^ masks[v as usize];
            masks[n_in + gi] = m;
            depths[n_in + gi] = depths[u as usize].max(depths[v as usize]) + 1;
            let h = ((m as u64) ^ ((m >> 64) as u64)).wrapping_mul(0x9E3779B97F4A7C15);
            sig ^= h ^ (h >> 29);
        }
        let mut max_d = 0usize;
        for (i, &ow) in co.iter().enumerate() {
            if masks[ow as usize] != mat.row_masks[i] { return None; }
            if depths[ow as usize] > max_d { max_d = depths[ow as usize]; }
        }
        Some(Self { n_in, gates: cg, outs: co, depth: max_d, sig })
    }

    fn dualize(&self, orig_mat: &Matrix128) -> Option<Self> {
        // Exact rectangular Tellegen dualization for circuit computing orig_mat^T -> orig_mat!
        let n_in = self.n_in; // = orig_mat.rows
        let m_out = self.outs.len(); // = orig_mat.cols
        let ng = self.gates.len();
        let n_tot = n_in + ng;

        // Adjacency list of consumers (wire -> list of output bits + gate slots reading it)
        let mut terms: Vec<Vec<u16>> = vec![Vec::new(); n_tot];
        // Dual inputs are the m_out outputs of `self` (IDs `0..m_out`)!
        for (o_idx, &ow) in self.outs.iter().enumerate() {
            terms[ow as usize].push(o_idx as u16);
        }

        let mut d_gates: Vec<(u16, u16)> = Vec::with_capacity(ng + m_out);
        let mut d_depths: Vec<usize> = vec![0; m_out];

        // Reverse topological pass: resolve wire `w = n_tot - 1 .. 0`
        let mut resolved_wire: Vec<Option<u16>> = vec![None; n_tot];
        for w in (0..n_tot).rev() {
            let ts = &terms[w];
            if ts.is_empty() { continue; }
            // Balanced min-depth XOR tree over `ts`
            let mut cur: Vec<(usize, u16)> = ts.iter().map(|&id| (d_depths[id as usize], id)).collect();
            while cur.len() > 1 {
                cur.sort_unstable_by_key(|x| x.0);
                let (da, wa) = cur.remove(0);
                let (db, wb) = cur.remove(0);
                let nw = (m_out + d_gates.len()) as u16;
                let nd = da.max(db) + 1;
                d_gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
                d_depths.push(nd);
                cur.push((nd, nw));
            }
            let rw = cur[0].1;
            resolved_wire[w] = Some(rw);
            if w >= n_in {
                let (u, v) = self.gates[w - n_in];
                terms[u as usize].push(rw);
                terms[v as usize].push(rw);
            }
        }
        let mut d_outs = Vec::with_capacity(n_in);
        for i in 0..n_in {
            d_outs.push(resolved_wire[i]?);
        }
        Self::compact_and_verify(m_out, orig_mat, &d_gates, &d_outs)
    }

    fn save_slp(&self, path: &Path, comment: &str) {
        let mut s = String::with_capacity(self.gates.len() * 24 + 512);
        s.push_str(&format!("# {}\n", comment));
        for (gi, &(u, v)) in self.gates.iter().enumerate() {
            let un = if (u as usize) < self.n_in { format!("x{}", u) } else { format!("t{}", (u as usize) - self.n_in) };
            let vn = if (v as usize) < self.n_in { format!("x{}", v) } else { format!("t{}", (v as usize) - self.n_in) };
            s.push_str(&format!("t{} = {} ^ {}\n", gi, un, vn));
        }
        for (i, &ow) in self.outs.iter().enumerate() {
            let on = if (ow as usize) < self.n_in { format!("x{}", ow) } else { format!("t{}", (ow as usize) - self.n_in) };
            s.push_str(&format!("y{} = {}\n", i, on));
        }
        if let Some(p) = path.parent() { let _ = fs::create_dir_all(p); }
        fs::write(path, s).expect("write slp");
    }
}

#[derive(Clone)]
struct GxorState {
    m: usize,
    n_in: usize,
    cols: Vec<u128>,             // cols[c] = bitmask of rows containing column c
    row_bits: Vec<[u64; MAX_WORDS]>,
    row_wt: Vec<u16>,
    out_anc: Vec<u128>,          // transitive dependencies for output-side row ops (acyclic guard!)
    col_ops: Vec<(u16, u16)>,    // wire (n_in + k) = XOR(u, v)
    row_ops: Vec<(u8, u8, bool)>, // (i, j, is_free_alias): if alias -> y_i = y_j, else y_i ^= y_j
    g_est: i32,                  // EXACT current gate upper bound!
    hash: u64,
}

#[inline(always)]
fn mix128(v: u128) -> u64 {
    let h = ((v as u64) ^ ((v >> 64) as u64).wrapping_mul(0xBF58476D1CE4E5B9))
        .wrapping_mul(0x9E3779B97F4A7C15);
    h ^ (h >> 31)
}

impl GxorState {
    fn new(mat: &Matrix128) -> Self {
        let m = mat.rows;
        let n_in = mat.cols;
        let mut cols = vec![0u128; n_in];
        let mut row_bits = vec![[0u64; MAX_WORDS]; m];
        let mut row_wt = vec![0u16; m];
        let mut g_est: i32 = 0;

        for r in 0..m {
            let rm = mat.row_masks[r];
            let mut x = rm;
            while x != 0 {
                let c = x.trailing_zeros() as usize;
                cols[c] |= 1u128 << r;
                row_bits[r][c >> 6] |= 1u64 << (c & 63);
                row_wt[r] += 1;
                x &= x - 1;
            }
            if row_wt[r] > 1 {
                g_est += (row_wt[r] as i32) - 1;
            }
        }
        let out_anc: Vec<u128> = (0..m).map(|r| 1u128 << r).collect();
        let mut hash = 0u64;
        for &c in &cols {
            if c != 0 { hash = hash.wrapping_add(mix128(c)); }
        }
        Self {
            m, n_in, cols, row_bits, row_wt, out_anc,
            col_ops: Vec::with_capacity(m * 4),
            row_ops: Vec::with_capacity(m * 2),
            g_est, hash,
        }
    }

    #[inline(always)]
    fn active_words(&self) -> usize {
        (self.cols.len() + 63) >> 6
    }

    fn apply_col_factor(&self, u: usize, v: usize) -> Self {
        let mut st = self.clone();
        let ov = st.cols[u] & st.cols[v];
        let k = ov.count_ones() as i32;
        let new_c = st.cols.len();
        st.cols[u] ^= ov;
        st.cols[v] ^= ov;
        st.cols.push(ov);

        let uw = u >> 6; let ub = 1u64 << (u & 63);
        let vw = v >> 6; let vb = 1u64 << (v & 63);
        let nw = new_c >> 6; let nb = 1u64 << (new_c & 63);
        let mut x = ov;
        while x != 0 {
            let r = x.trailing_zeros() as usize;
            st.row_bits[r][uw] ^= ub;
            st.row_bits[r][vw] ^= vb;
            st.row_bits[r][nw] |= nb;
            st.row_wt[r] -= 1;
            x &= x - 1;
        }
        st.col_ops.push((u as u16, v as u16));
        // Net gate bound drops by `(k - 1)`!
        st.g_est -= k - 1;
        // Recompute fast col-multiset hash delta
        let mut h = 0u64;
        for &c in &st.cols { if c != 0 { h = h.wrapping_add(mix128(c)); } }
        st.hash = h;
        st
    }

    fn apply_row_cancel(&self, i: usize, j: usize) -> Self {
        let mut st = self.clone();
        let nw = st.active_words();
        let old_wi = st.row_wt[i] as i32;
        let mut new_wi = 0u16;
        let bit_i = 1u128 << i;

        for w in 0..nw {
            let rj_w = st.row_bits[j][w];
            st.row_bits[i][w] ^= rj_w;
            new_wi += st.row_bits[i][w].count_ones() as u16;
            let mut x = rj_w;
            while x != 0 {
                let b = x.trailing_zeros() as usize;
                let c = (w << 6) + b;
                st.cols[c] ^= bit_i;
                x &= x - 1;
            }
        }
        st.row_wt[i] = new_wi;

        // Update transitive dependency closure `out_anc`
        let aj = st.out_anc[j];
        for q in 0..st.m {
            if (st.out_anc[q] & bit_i) != 0 {
                st.out_anc[q] |= aj;
            }
        }

        let is_free = new_wi == 0;
        st.row_ops.push((i as u8, j as u8, is_free));

        // Exact g_est delta:
        let old_cost = (old_wi - 1).max(0);
        let new_cost = ((new_wi as i32) - 1).max(0) + if is_free { 0 } else { 1 };
        st.g_est += new_cost - old_cost;

        let mut h = 0u64;
        for &c in &st.cols { if c != 0 { h = h.wrapping_add(mix128(c)); } }
        st.hash = h ^ ((st.row_ops.len() as u64).wrapping_mul(0x94D049BB133111EB));
        st
    }

    /// Build exact verified circuit for `mat_a` (and dualize if `is_dual`!).
    fn to_circuit(&self, mat_a: &Matrix128, orig_mat: &Matrix128, is_dual: bool) -> Option<Circuit> {
        let n_in = self.n_in;
        let mut gates: Vec<(u16, u16)> = Vec::with_capacity(self.g_est.max(0) as usize + 16);
        let mut depths: Vec<usize> = vec![0; n_in];

        // 1) Emit all input-side factored columns (Move A)
        for &(u, v) in &self.col_ops {
            let nd = depths[u as usize].max(depths[v as usize]) + 1;
            gates.push(if u < v { (u, v) } else { (v, u) });
            depths.push(nd);
        }

        // 2) Finish each non-zero residual row with a balanced min-depth XOR tree
        let nw = self.active_words();
        let mut row_wire: Vec<Option<u16>> = vec![None; self.m];
        for r in 0..self.m {
            if self.row_wt[r] == 0 { continue; }
            let mut cur: Vec<(usize, u16)> = Vec::with_capacity(self.row_wt[r] as usize);
            for w in 0..nw {
                let mut x = self.row_bits[r][w];
                while x != 0 {
                    let b = x.trailing_zeros() as usize;
                    let c = (w << 6) + b;
                    cur.push((depths[c], c as u16));
                    x &= x - 1;
                }
            }
            while cur.len() > 1 {
                cur.sort_unstable_by_key(|x| x.0);
                let (da, wa) = cur.remove(0);
                let (db, wb) = cur.remove(0);
                let nw_id = (n_in + gates.len()) as u16;
                let nd = da.max(db) + 1;
                gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
                depths.push(nd);
                cur.push((nd, nw_id));
            }
            row_wire[r] = Some(cur[0].1);
        }

        // 3) Replay output-side row ops (Move B) in REVERSE order!
        for &(iu, ju, is_free) in self.row_ops.iter().rev() {
            let i = iu as usize;
            let j = ju as usize;
            let wj = row_wire[j]?;
            if is_free {
                row_wire[i] = Some(wj);
            } else {
                let wi = row_wire[i]?;
                let nw_id = (n_in + gates.len()) as u16;
                let nd = depths[wi as usize].max(depths[wj as usize]) + 1;
                gates.push(if wi < wj { (wi, wj) } else { (wj, wi) });
                depths.push(nd);
                row_wire[i] = Some(nw_id);
            }
        }

        let mut outs = Vec::with_capacity(self.m);
        for r in 0..self.m {
            outs.push(row_wire[r]?);
        }
        let c_a = Circuit::compact_and_verify(n_in, mat_a, &gates, &outs)?;
        if is_dual {
            c_a.dualize(orig_mat)
        } else {
            Some(c_a)
        }
    }
}

/// Run ONE Two-Sided `g-XOR` Beam Search on `mat_a`!
fn run_gxor_beam(
    mat_a: &Matrix128,
    orig_mat: &Matrix128,
    is_dual: bool,
    beam_w: usize,
    seed: u64,
    mode: u8,
) -> Option<Circuit> {
    let mut rng = Rng::new(seed);
    let init = GxorState::new(mat_a);
    let mut best_state = init.clone();
    let mut beam: Vec<GxorState> = vec![init];

    // Mode 0: balanced Col+Row + 2-step lookahead
    // Mode 1: slight Row-Cancel boost (discovers deeper cancellations!)
    // Mode 2: pure Column-Pair Factoring (generalized Beam-Paar!)
    // Mode 3: randomized beam tie-breaks for fresh basins
    let allow_row = mode != 2;

    for _step in 0..480 {
        if beam.is_empty() { break; }
        for st in &beam {
            if st.g_est < best_state.g_est {
                best_state = st.clone();
            }
        }

        // Candidate tuple: `(global_score, b_idx, is_row_op, a, b, new_g_est)`
        let mut next_cands: Vec<(i64, usize, bool, u16, u16, i32)> = Vec::with_capacity(beam.len() * 12);

        for (b_idx, st) in beam.iter().enumerate() {
            let nc = st.cols.len();
            let mut local: Vec<(i64, bool, u16, u16, i32)> = Vec::with_capacity(48);

            // 1) Scan Move A: Input-Side Column-Pair Factoring (`ov = cols[u] & cols[v]`, saving = `k - 1`)
            if nc < MAX_COLS - 2 {
                // Collect active columns with weight >= 2
                let mut act_c: Vec<usize> = Vec::with_capacity(nc);
                for c in 0..nc {
                    if st.cols[c].count_ones() >= 2 { act_c.push(c); }
                }
                let mut max_k = 1u32;
                let mut raw_c: Vec<(u32, u16, u16)> = Vec::with_capacity(128);
                for ia in 0..act_c.len() {
                    let u = act_c[ia];
                    let cu = st.cols[u];
                    for ib in (ia + 1)..act_c.len() {
                        let v = act_c[ib];
                        let k = (cu & st.cols[v]).count_ones();
                        if k >= 2 && k + 1 >= max_k {
                            if k > max_k { max_k = k; }
                            raw_c.push((k, u as u16, v as u16));
                        }
                    }
                }
                let k_floor = if max_k >= 3 { max_k - 1 } else { 2 };
                for &(k, u, v) in &raw_c {
                    if k < k_floor { continue; }
                    let ov = st.cols[u as usize] & st.cols[v as usize];
                    // Fast 2-step cascade lookahead: how many OTHER active columns share >= 2 rows with `ov`?
                    let mut la_max = 0u32;
                    let mut la_sum = 0u32;
                    let mut freed_cols = 0i32;
                    if st.cols[u as usize] == ov { freed_cols += 1; }
                    if st.cols[v as usize] == ov { freed_cols += 1; }
                    for &w in &act_c {
                        if w == u as usize || w == v as usize { continue; }
                        let ok = (ov & st.cols[w]).count_ones();
                        if ok >= 2 {
                            if ok > la_max { la_max = ok; }
                            la_sum += ok - 1;
                        }
                    }
                    let saving = (k as i32) - 1;
                    let mut sc: i64 = (saving as i64) * 140_000
                        + (la_max as i64) * 24_000
                        + (la_sum as i64) * 3_500
                        + (freed_cols as i64) * 45_000;
                    sc += (rng.usize(997) as i64) * if mode == 3 { 90 } else { 10 };
                    local.push((sc, false, u, v, st.g_est - saving));
                }
            }

            // 2) Scan Move B: Output-Side Acyclic Row-Cancellation (`r_i ^= r_j`)
            if allow_row {
                let nw = st.active_words();
                let mut max_sav = 0i32;
                let mut raw_r: Vec<(i32, u8, u8, u16)> = Vec::with_capacity(64);
                for i in 0..st.m {
                    let wi = st.row_wt[i];
                    if wi <= 1 { continue; }
                    let bit_i = 1u128 << i;
                    let ri = &st.row_bits[i];
                    for j in 0..st.m {
                        if i == j || st.row_wt[j] == 0 { continue; }
                        // Strict cycle check: `i` must NOT be an ancestor of `j`!
                        if (st.out_anc[j] & bit_i) != 0 { continue; }
                        let rj = &st.row_bits[j];
                        let mut wn = 0u32;
                        for w in 0..nw {
                            wn += (ri[w] ^ rj[w]).count_ones();
                        }
                        let old_c = (wi as i32) - 1;
                        let new_c = ((wn as i32) - 1).max(0) + if wn == 0 { 0 } else { 1 };
                        let sav = old_c - new_c;
                        if sav >= 1 && sav + 1 >= max_sav {
                            if sav > max_sav { max_sav = sav; }
                            raw_r.push((sav, i as u8, j as u8, wn as u16));
                        }
                    }
                }
                let sav_floor = if max_sav >= 2 { max_sav - 1 } else { 1 };
                for &(sav, iu, ju, wn) in &raw_r {
                    if sav < sav_floor { continue; }
                    let mut sc: i64 = (sav as i64) * 140_000;
                    if wn == 0 {
                        sc += 400_000; // Free exact duplicate row!
                    } else if wn == 1 {
                        sc += 180_000; // Finishes row to weight 1!
                    } else if wn == 2 {
                        sc += 35_000;
                    }
                    if mode == 1 {
                        sc += 35_000; // Encourage deep row cancellations in mode 1
                    }
                    sc += (rng.usize(997) as i64) * if mode == 3 { 90 } else { 10 };
                    local.push((sc, true, iu as u16, ju as u16, st.g_est - sav));
                }
            }

            if local.is_empty() { continue; }
            local.sort_unstable_by(|a, b| b.0.cmp(&a.0));
            let take_k = if beam_w <= 1 { 1 } else { 4.min(local.len()) };
            for &(lsc, is_r, a, b, ng) in local.iter().take(take_k) {
                let gsc = -((ng as i64) * 200_000) + lsc / 4;
                next_cands.push((gsc, b_idx, is_r, a, b, ng));
            }
        }

        if next_cands.is_empty() { break; }
        next_cands.sort_unstable_by(|a, b| b.0.cmp(&a.0));

        let mut new_beam: Vec<GxorState> = Vec::with_capacity(beam_w);
        let mut seen_h: HashSet<u64> = HashSet::with_capacity(beam_w * 4);
        for (_gsc, b_idx, is_r, a, b, _ng) in next_cands {
            if new_beam.len() >= beam_w { break; }
            let child = if is_r {
                beam[b_idx].apply_row_cancel(a as usize, b as usize)
            } else {
                beam[b_idx].apply_col_factor(a as usize, b as usize)
            };
            if !seen_h.insert(child.hash) { continue; }
            new_beam.push(child);
        }
        beam = new_beam;
    }

    for st in &beam {
        if st.g_est < best_state.g_est {
            best_state = st.clone();
        }
    }
    best_state.to_circuit(mat_a, orig_mat, is_dual)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!(
            "Usage: gxor_beam <matrix.txt> <out.slp> [--beam B] [--runs N] [--threads T] [--seed S] [--dump-dir DIR]"
        );
        std::process::exit(1);
    }
    let mat_p = PathBuf::from(&args[1]);
    let out_p = PathBuf::from(&args[2]);
    let mut beam_w: usize = 12;
    let mut runs: usize = 16;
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
    let mat_t = Arc::new(mat.transpose());

    let variants: Arc<Vec<(Arc<Matrix128>, bool, &'static str)>> = Arc::new(vec![
        (Arc::clone(&mat), false, "Primal-M"),
        (Arc::clone(&mat_t), true, "Dual-M^T"),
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
                let (ref ma, is_dual, vname) = vars_c[r % 2];
                let mode = ((r / 2) % 4) as u8;
                let bw = if r < 2 { beam_w } else { (beam_w / 2).max(4) + (r % beam_w.max(1)) };
                let rseed = seed ^ ((r as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)) ^ ((tid as u64) << 40);

                if let Some(c) = run_gxor_beam(ma, &mat_c, is_dual, bw, rseed, mode) {
                    {
                        let mut b = best_c.lock().unwrap();
                        let better = match &*b {
                            None => true,
                            Some(old) => (c.gates.len(), c.depth) < (old.gates.len(), old.depth),
                        };
                        if better {
                            println!(
                                "  [G37-GXBEAM r={:02} t={:5.2}s {} m={} B={}] NEW BEST {}@{}",
                                r, t0.elapsed().as_secs_f64(), vname, mode, bw, c.gates.len(), c.depth
                            );
                            c.save_slp(&out_pc, &format!("G37 Two-Sided g-XOR Beam {}@{} ({})", c.gates.len(), c.depth, vname));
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
            let fp = ddir.join(format!("gxbeam_{:02}_xor{}_d{}.slp", idx, c.gates.len(), c.depth));
            c.save_slp(&fp, &format!("G37 Two-Sided g-XOR Beam elite {}@{}", c.gates.len(), c.depth));
        }
    }
    if let Some(ref c) = *b {
        println!(
            "[G37-GXBEAM DONE] best={}@{} | unique_elites={} runs={} beam={} elapsed={:.2}s",
            c.gates.len(), c.depth, el.len(), runs, beam_w, elapsed
        );
    } else {
        println!("[G37-GXBEAM DONE] NO SOLUTION (elapsed={:.2}s)", elapsed);
    }
}
