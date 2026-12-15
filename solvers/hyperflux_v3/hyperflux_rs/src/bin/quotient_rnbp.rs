//! G32: Pure-Rust Native Weighted Quotient-RNBP (`quotient_rnbp.rs`).
//!
//! Principally new constructive linear-circuit synthesis architecture over arbitrary symmetry subgroups
//! `G <= Aut(M)` (|G| <= 32, n <= 128, square or rectangular M):
//!   1. Collapses the `m` target rows of M into `q` canonical G-orbits (e.g., 64x64 -> only 8 target orbits;
//!      AES MC+InvMC 64x32 -> 16 target orbits; AES MC/InvMC 32x32 -> 8 target orbits!).
//!   2. Generates candidate orbits `O(a ^ b)` using orbit-representative pairing (|G|-fold speedup!)
//!      and evaluates EXACT multi-term residual-gate cancellation across ALL conjugates `s in O(a ^ b)`.
//!   3. Normalizes cancellation gain by EXACT orbit weight `w = |O(a ^ b)|`, automatically discovering
//!      and exploiting fixed-point (w=1) and half-orbit (w=|G|/2) algebraic pivots with zero hardcoding!
//!   4. Supports exact depth caps `--cap D` (for d-XOR) AND unbounded g-XOR, multi-threaded parallel
//!      multi-start (`--runs R --threads T`), diverse elite dumping (`--dump-dir`), and 100% exact
//!      concrete lifting + dead-gate compaction + full matrix verification!

use std::collections::HashSet;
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

struct FlatMap128 {
    keys: Vec<u128>,
    vals: Vec<u16>,
    mask: usize,
    used: Vec<usize>,
}
impl FlatMap128 {
    fn new(cap_pow2: usize) -> Self {
        let cap = cap_pow2.next_power_of_two().max(64);
        Self { keys: vec![0u128; cap], vals: vec![0u16; cap], mask: cap - 1, used: Vec::with_capacity(cap / 4) }
    }
    #[inline(always)]
    fn clear(&mut self) {
        for &idx in &self.used {
            unsafe { *self.keys.get_unchecked_mut(idx) = 0; }
        }
        self.used.clear();
    }
    #[inline(always)]
    fn hash(k: u128) -> usize {
        let h = ((k as u64) ^ ((k >> 64) as u64)).wrapping_mul(0x9E3779B97F4A7C15);
        (h ^ (h >> 30)) as usize
    }
    fn grow(&mut self) {
        let new_cap = self.keys.len() * 2;
        let old_used = std::mem::take(&mut self.used);
        let old_keys = std::mem::replace(&mut self.keys, vec![0u128; new_cap]);
        let old_vals = std::mem::replace(&mut self.vals, vec![0u16; new_cap]);
        self.mask = new_cap - 1;
        for idx in old_used {
            let k = old_keys[idx];
            if k != 0 { self.insert(k, old_vals[idx]); }
        }
    }
    #[inline(always)]
    fn insert(&mut self, k: u128, v: u16) -> bool {
        if k == 0 { return false; }
        if self.used.len() * 3 >= self.keys.len() { self.grow(); }
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == 0 {
                unsafe {
                    *self.keys.get_unchecked_mut(idx) = k;
                    *self.vals.get_unchecked_mut(idx) = v;
                }
                self.used.push(idx);
                return true;
            }
            if cur == k { return false; }
            idx = (idx + 1) & self.mask;
        }
    }
    #[inline(always)]
    fn get(&self, k: u128) -> Option<u16> {
        if k == 0 { return None; }
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == k { return Some(unsafe { *self.vals.get_unchecked(idx) }); }
            if cur == 0 { return None; }
            idx = (idx + 1) & self.mask;
        }
    }
}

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
}

struct GroupAction {
    g_len: usize,
    n_bytes: usize,
    lut: Vec<Vec<[u128; 256]>>,
}
impl GroupAction {
    fn load(path: &Path, n: usize) -> Self {
        let txt = fs::read_to_string(path).expect("read group file");
        let mut perms: Vec<Vec<usize>> = Vec::new();
        for ln in txt.lines() {
            let t = ln.trim();
            if t.is_empty() || t.starts_with('#') { continue; }
            let p: Vec<usize> = t.split_whitespace().map(|s| s.parse().unwrap()).collect();
            assert_eq!(p.len(), n, "group perm length mismatch");
            perms.push(p);
        }
        assert!(!perms.is_empty());
        let g_len = perms.len();
        let n_bytes = (n + 7) / 8;
        let mut lut = Vec::with_capacity(g_len);
        for q in &perms {
            let mut tbl = vec![[0u128; 256]; n_bytes];
            for b in 0..n_bytes {
                let base = b * 8;
                let mut bit_img = [0u128; 8];
                for k in 0..8 {
                    if base + k < n { bit_img[k] = 1u128 << q[base + k]; }
                }
                for val in 1..256usize {
                    let lsb = val.trailing_zeros() as usize;
                    tbl[b][val] = tbl[b][val ^ (1 << lsb)] ^ bit_img[lsb];
                }
            }
            lut.push(tbl);
        }
        Self { g_len, n_bytes, lut }
    }

    #[inline(always)]
    fn apply(&self, m: u128, g: usize) -> u128 {
        let tbl = &self.lut[g];
        let mut out = 0u128;
        let mut x = m;
        for b in 0..self.n_bytes {
            let byte = (x & 0xFF) as usize;
            if byte != 0 {
                out ^= unsafe { *tbl.get_unchecked(b).get_unchecked(byte) };
            }
            x >>= 8;
            if x == 0 { break; }
        }
        out
    }

    /// Fill `out_orb` with all unique conjugates of `m`, returning `(canon_rep, orbit_len)`.
    #[inline(always)]
    fn orbit_of(&self, m: u128, out_orb: &mut [u128; 32]) -> (u128, usize) {
        if m == 0 { return (0, 0); }
        let mut best = u128::MAX;
        let mut cnt = 0usize;
        for g in 0..self.g_len {
            let v = self.apply(m, g);
            if v < best { best = v; }
            let mut dup = false;
            for k in 0..cnt {
                if out_orb[k] == v { dup = true; break; }
            }
            if !dup {
                out_orb[cnt] = v;
                cnt += 1;
            }
        }
        (best, cnt)
    }
}

#[derive(Clone)]
struct Circuit {
    n_in: usize,
    gates: Vec<(u16, u16)>,
    outputs: Vec<u16>,
    depth: usize,
    sig: u64,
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
        let mut sig = 0u64;
        for gi in 0..gates.len() {
            if live[n_in + gi] {
                let (a, b) = gates[gi];
                let na = remap[a as usize];
                let nb = remap[b as usize];
                let nw = (n_in + ng.len()) as u16;
                remap[n_in + gi] = nw;
                ng.push(if na < nb { (na, nb) } else { (nb, na) });
                nd.push(nd[na as usize].max(nd[nb as usize]) + 1);
                let v = vals[n_in + gi];
                let h = ((v as u64) ^ ((v >> 64) as u64)).wrapping_mul(0x9E3779B97F4A7C15);
                sig ^= h ^ (h >> 29);
            }
        }
        let no: Vec<u16> = outputs.iter().map(|&o| remap[o as usize]).collect();
        let depth = no.iter().map(|&o| nd[o as usize]).max().unwrap_or(0);
        Some(Self { n_in, gates: ng, outputs: no, depth, sig })
    }

    fn save_slp(&self, path: &Path, header: &str) {
        let mut s = String::with_capacity(self.gates.len() * 24 + 512);
        s.push_str(&format!("# {}\n", header));
        s.push_str(&format!("# gates={} depth={}\n", self.gates.len(), self.depth));
        let wname = |w: u16| -> String {
            if (w as usize) < self.n_in { format!("x{}", w) } else { format!("t{}", (w as usize) - self.n_in) }
        };
        for (i, &(a, b)) in self.gates.iter().enumerate() {
            s.push_str(&format!("t{} = {} ^ {}\n", i, wname(a), wname(b)));
        }
        for (i, &ow) in self.outputs.iter().enumerate() {
            s.push_str(&format!("y{} = {}\n", i, wname(ow)));
        }
        if let Some(p) = path.parent() { let _ = fs::create_dir_all(p); }
        fs::write(path, s).expect("write slp");
    }
}

/// Evaluate exact minimum distance of target `ti` (currently `(di, used_i, rem_i)`) if `s` is added to `base`!
#[inline]
fn eval_delta_for_target(
    ti: u128,
    di: usize,
    used_i: &[u16],
    rem_i: u128,
    s: u128,
    base: &[u128],
    b_d: &[u16],
    base_map: &FlatMap128,
    cap: u16,
) -> usize {
    if ti == s {
        return 0;
    }
    let mut ndi = di;
    let x = ti ^ s;
    if let Some(pid) = base_map.get(x) {
        if b_d[pid as usize] < cap {
            return 1;
        }
    }
    if di <= 2 {
        return ndi;
    }
    let dr = x.count_ones() as usize;
    if dr < ndi { ndi = dr; }
    let ulen = used_i.len();
    let da = ulen + ((rem_i ^ s).count_ones() as usize);
    if da < ndi { ndi = da; }
    for &g in used_i {
        let drep = ulen + ((rem_i ^ base[g as usize] ^ s).count_ones() as usize) - 1;
        if drep < ndi { ndi = drep; }
    }
    if ulen >= 2 && ulen <= 8 {
        for a in 0..ulen {
            let r1 = rem_i ^ base[used_i[a] as usize] ^ s;
            for b in (a + 1)..ulen {
                let df = ulen - 1 + ((r1 ^ base[used_i[b] as usize]).count_ones() as usize) - 1;
                if df < ndi { ndi = df; }
            }
        }
    }
    ndi
}

/// Apply one newly added concrete mask `s` (at index `nid`, depth `nd`) to update target `i`'s witness!
fn update_target_with_mask(
    ti: u128,
    dist_i: &mut usize,
    used_i: &mut Vec<u16>,
    rem_i: &mut u128,
    s: u128,
    nid: u16,
    nd: u16,
    base: &[u128],
    b_d: &[u16],
    base_map: &FlatMap128,
    cap: u16,
) {
    if *dist_i == 0 {
        return;
    }
    if ti == s && nd <= cap {
        *dist_i = 0;
        used_i.clear();
        used_i.push(nid);
        *rem_i = 0;
        return;
    }
    if nd >= cap {
        return;
    }
    let x = ti ^ s;
    if let Some(pid) = base_map.get(x) {
        if (pid as usize) < (nid as usize) && b_d[pid as usize] < cap && 1 < *dist_i {
            *dist_i = 1;
            used_i.clear();
            used_i.push(nid);
            used_i.push(pid);
            *rem_i = 0;
            return;
        }
    }
    let ulen = used_i.len();
    let mut bd = *dist_i;
    let mut mode: (u8, usize, usize, u128) = (0, 0, 0, *rem_i);
    let dr = x.count_ones() as usize;
    if dr < bd {
        bd = dr;
        mode = (1, 0, 0, x);
    }
    let nr_add = *rem_i ^ s;
    let da = ulen + (nr_add.count_ones() as usize);
    if da < bd {
        bd = da;
        mode = (2, 0, 0, nr_add);
    }
    for (idx_g, &g) in used_i.iter().enumerate() {
        let nr = *rem_i ^ base[g as usize] ^ s;
        let drep = ulen + (nr.count_ones() as usize) - 1;
        if drep < bd {
            bd = drep;
            mode = (3, idx_g, 0, nr);
        }
    }
    if ulen >= 2 && ulen <= 8 {
        for a in 0..ulen {
            let r1 = *rem_i ^ base[used_i[a] as usize] ^ s;
            for b in (a + 1)..ulen {
                let nr = r1 ^ base[used_i[b] as usize];
                let df = ulen - 1 + (nr.count_ones() as usize) - 1;
                if df < bd {
                    bd = df;
                    mode = (4, a, b, nr);
                }
            }
        }
    }
    if mode.0 != 0 {
        *dist_i = bd;
        *rem_i = mode.3;
        match mode.0 {
            1 => { used_i.clear(); used_i.push(nid); }
            2 => { used_i.push(nid); }
            3 => { used_i[mode.1] = nid; }
            4 => { used_i.remove(mode.2); used_i[mode.1] = nid; }
            _ => {}
        }
    }
}

/// Run ONE randomized Weighted Quotient-RNBP synthesis trial!
fn run_quotient_rnbp_once(
    mat: &Matrix128,
    grp: &GroupAction,
    t_orbs: &[(u128, usize)],
    cap: u16,
    rng: &mut Rng,
    top_k: usize,
    norm_mode: u8,
    use_seq: bool,
    depth_wt: i64,
    max_concrete_gates: usize,
) -> Option<Circuit> {
    let n = mat.cols;
    let q = t_orbs.len();

    let mut base: Vec<u128> = (0..n).map(|j| 1u128 << j).collect();
    let mut b_d: Vec<u16> = vec![0; n];
    let mut base_map = FlatMap128::new(2048);
    for j in 0..n {
        base_map.insert(1u128 << j, j as u16);
    }
    // Track canonical orbit representatives (their concrete index in `base`)!
    let mut orb_reps: Vec<usize> = Vec::with_capacity(128);
    let mut seen_rep = FlatMap128::new(512);
    let mut orb_buf = [0u128; 32];
    for j in 0..n {
        let (rep, _) = grp.orbit_of(1u128 << j, &mut orb_buf);
        if seen_rep.insert(rep, j as u16) {
            orb_reps.push(j);
        }
    }

    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(max_concrete_gates + 32);
    let mut dist: Vec<usize> = t_orbs.iter().map(|&(t, _)| {
        let w = t.count_ones() as usize;
        if w <= 1 { 0 } else { w - 1 }
    }).collect();
    let mut used: Vec<Vec<u16>> = vec![Vec::new(); q];
    let mut rem: Vec<u128> = t_orbs.iter().map(|&(t, _)| if t.count_ones() <= 1 { 0 } else { t }).collect();

    let mut seen_cand = FlatMap128::new(4096);
    let mut cands: Vec<(i64, usize, usize, u128)> = Vec::with_capacity(256);

    while dist.iter().any(|&d| d > 0) {
        if gates.len() >= max_concrete_gates {
            return None;
        }
        let blen = base.len();

        // 1. Immediate 1-step free target orbit hit (`dist[i] == 1`)!
        let mut free_hit: Option<(usize, usize, u128)> = None;
        for i in 0..q {
            if dist[i] == 1 {
                let ti = t_orbs[i].0;
                let mut best_nd = u16::MAX;
                for u in 0..blen {
                    if b_d[u] >= cap { continue; }
                    if let Some(v) = base_map.get(ti ^ base[u]) {
                        let nd = b_d[u].max(b_d[v as usize]) + 1;
                        if nd <= cap && nd < best_nd {
                            best_nd = nd;
                            free_hit = Some((u, v as usize, ti));
                        }
                    }
                }
                if free_hit.is_some() { break; }
            }
        }

        let (pick_u, pick_v, _pick_s) = if let Some(fh) = free_hit {
            fh
        } else {
            seen_cand.clear();
            cands.clear();
            let mut best_sc = i64::MIN;

            // Orbit-representative pairing: only iterate `u` over canonical orbit reps!
            // Every pair `(g(u), g(v))` yields the SAME orbit as `(u, v)` -> exact |G|-fold speedup!
            for &u in &orb_reps {
                let du = b_d[u];
                if du + 1 >= cap { continue; }
                let bu = base[u];
                for v in 0..blen {
                    if v == u { continue; }
                    let dv = b_d[v];
                    let nd = du.max(dv) + 1;
                    if nd >= cap { continue; }
                    let s = bu ^ base[v];
                    if s == 0 || base_map.get(s).is_some() { continue; }
                    let (rep, w_orb) = grp.orbit_of(s, &mut orb_buf);
                    if w_orb == 0 || !seen_cand.insert(rep, 1) { continue; }

                    // Evaluate EXACT max distance reduction over ALL conjugates `orb_buf[0..w_orb]` for each target orbit!
                    let mut total_delta: i64 = 0;
                    let mut delta_sq: i64 = 0;
                    let mut hit_one: i64 = 0;
                    for i in 0..q {
                        let di = dist[i];
                        if di == 0 { continue; }
                        let ti = t_orbs[i].0;
                        let tw = t_orbs[i].1 as i64;
                        let mut best_ndi = di;
                        let mut r_seq = rem[i];
                        let mut u_seq = used[i].len();
                        for k in 0..w_orb {
                            let sk = orb_buf[k];
                            let ndi = eval_delta_for_target(
                                ti, di, &used[i], rem[i], sk, &base, &b_d, &base_map, cap
                            );
                            if ndi < best_ndi {
                                best_ndi = ndi;
                                if best_ndi == 0 { break; }
                            }
                            if use_seq {
                                let r_next = r_seq ^ sk;
                                if r_next.count_ones() + 1 < r_seq.count_ones() {
                                    r_seq = r_next;
                                    u_seq += 1;
                                }
                            }
                        }
                        if use_seq && u_seq > used[i].len() && best_ndi > 0 {
                            let d_seq = (u_seq + (r_seq.count_ones() as usize)).saturating_sub(1);
                            if d_seq < best_ndi {
                                best_ndi = d_seq;
                            }
                        }
                        if best_ndi < di {
                            total_delta += ((di - best_ndi) as i64) * tw;
                            delta_sq += ((di * di - best_ndi * best_ndi) as i64) * tw;
                            if best_ndi == 1 { hit_one += tw; }
                        }
                    }
                    if total_delta <= 0 { continue; }

                    // WEIGHT-NORMALIZED ORBIT SCORE (G32-v2 BREAKTHROUGH):
                    // Strictly positive `(delta + delta_sq + hit_one)` divided by exact orbit cost `w_orb`!
                    // Automatically rewards fixed-point (w=1) and half-orbits (w=|G|/2) by |G|/w!
                    let w64 = w_orb as i64;
                    let sc = match norm_mode {
                        0 => (total_delta * 100_000 + delta_sq * 2_000 + hit_one * 15_000) / w64 - (nd as i64) * depth_wt,
                        1 => (total_delta * 100_000 + delta_sq * 8_000) / w64 - (nd as i64) * depth_wt,
                        _ => (total_delta * 100_000 + hit_one * 25_000) / w64 - (nd as i64) * depth_wt - w64 * 1_500,
                    };
                    if sc >= best_sc.saturating_sub(80_000) {
                        if sc > best_sc { best_sc = sc; }
                        cands.push((sc, u, v, s));
                    }
                }
            }

            if cands.is_empty() {
                // Depth-safe fallback: shrink any already-present pairs inside target's decomposition, then add a fresh pair!
                let ti_idx = (0..q).filter(|&i| dist[i] > 0).max_by_key(|&i| dist[i])?;
                let mut terms: Vec<usize> = used[ti_idx].iter().map(|&g| g as usize).collect();
                let mut x = rem[ti_idx];
                while x != 0 {
                    let bit = x.trailing_zeros() as usize;
                    terms.push(bit);
                    x &= x - 1;
                }
                // Collapse any pair already in `base_map` until no pair is already present (or solved!)
                let mut collapsed = true;
                while collapsed && terms.len() >= 2 {
                    collapsed = false;
                    'outer: for a in 0..terms.len() {
                        for b in (a + 1)..terms.len() {
                            let s = base[terms[a]] ^ base[terms[b]];
                            if s == 0 {
                                terms.remove(b);
                                terms.remove(a);
                                collapsed = true;
                                break 'outer;
                            }
                            if let Some(pid) = base_map.get(s) {
                                if b_d[pid as usize] <= cap {
                                    terms.remove(b);
                                    terms[a] = pid as usize;
                                    collapsed = true;
                                    break 'outer;
                                }
                            }
                        }
                    }
                }
                if terms.len() == 1 {
                    let pid = terms[0] as u16;
                    if base[pid as usize] == t_orbs[ti_idx].0 && b_d[pid as usize] <= cap {
                        dist[ti_idx] = 0;
                        used[ti_idx].clear();
                        used[ti_idx].push(pid);
                        rem[ti_idx] = 0;
                        continue;
                    }
                    return None;
                }
                if terms.len() < 2 { return None; }
                // Sync shrunken decomposition back into `used/rem/dist`!
                used[ti_idx].clear();
                rem[ti_idx] = 0;
                for &tw in &terms {
                    if tw < n { rem[ti_idx] |= 1u128 << tw; } else { used[ti_idx].push(tw as u16); }
                }
                dist[ti_idx] = terms.len() - 1;
                terms.sort_unstable_by_key(|&w| b_d[w]);
                let mut chosen_pair: Option<(usize, usize, u128)> = None;
                'pick_fb: for a in 0..terms.len() {
                    for b in (a + 1)..terms.len() {
                        let u = terms[a];
                        let v = terms[b];
                        if b_d[u].max(b_d[v]) + 1 <= cap {
                            let s = base[u] ^ base[v];
                            if s != 0 && base_map.get(s).is_none() {
                                chosen_pair = Some((u, v, s));
                                break 'pick_fb;
                            }
                        }
                    }
                }
                chosen_pair?
            } else {
                cands.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                let top_sc = cands[0].0;
                let tol = if top_k <= 1 { 0 } else { (top_sc.abs() / 12).max(15_000) };
                let elig = cands.iter().take_while(|c| c.0 >= top_sc - tol).count().clamp(1, top_k.max(1));
                let pick = cands[rng.usize(elig)];
                (pick.1, pick.2, pick.3)
            }
        };

        // Add the ENTIRE concrete orbit `O(base[pick_u] ^ base[pick_v])` equivariantly!
        let bu = base[pick_u];
        let bv = base[pick_v];
        let mut added_any = false;
        let mut rep_idx_new: Option<usize> = None;
        let mut best_rep_mask = u128::MAX;
        for g in 0..grp.g_len {
            let ga = grp.apply(bu, g);
            let gb = grp.apply(bv, g);
            let gs = ga ^ gb;
            if gs == 0 || base_map.get(gs).is_some() { continue; }
            let Some(ia) = base_map.get(ga) else { continue; };
            let Some(ib) = base_map.get(gb) else { continue; };
            let nd = b_d[ia as usize].max(b_d[ib as usize]) + 1;
            if nd > cap { continue; }
            let nid = base.len() as u16;
            base.push(gs);
            b_d.push(nd);
            base_map.insert(gs, nid);
            gates.push(if ia < ib { (ia, ib) } else { (ib, ia) });
            added_any = true;
            if gs < best_rep_mask {
                best_rep_mask = gs;
                rep_idx_new = Some(nid as usize);
            }
            // Update all q target orbit distances with this newly added concrete conjugate!
            for i in 0..q {
                update_target_with_mask(
                    t_orbs[i].0,
                    &mut dist[i],
                    &mut used[i],
                    &mut rem[i],
                    gs,
                    nid,
                    nd,
                    &base,
                    &b_d,
                    &base_map,
                    cap,
                );
            }
        }
        if !added_any {
            return None;
        }
        if let Some(ri) = rep_idx_new {
            let (rep, _) = grp.orbit_of(base[ri], &mut orb_buf);
            if seen_rep.insert(rep, ri as u16) {
                orb_reps.push(ri);
            }
        }
    }

    // Map all m concrete matrix rows to their wire IDs in `base_map`!
    let mut outputs = Vec::with_capacity(mat.rows);
    for &rm in &mat.row_masks {
        let ow = base_map.get(rm)?;
        outputs.push(ow);
    }
    let circ = Circuit::compact_and_verify(n, mat, &gates, &outputs)?;
    if circ.depth <= cap as usize { Some(circ) } else { None }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        eprintln!(
            "Usage: quotient_rnbp <matrix.txt> <group.grp.txt> <out.slp> [--cap D] [--runs N] [--threads T] [--seed S] [--dump-dir DIR]"
        );
        std::process::exit(1);
    }
    let mat_p = PathBuf::from(&args[1]);
    let grp_p = PathBuf::from(&args[2]);
    let out_p = PathBuf::from(&args[3]);
    let mut cap: u16 = 64;
    let mut runs: usize = 64;
    let mut threads: usize = 4;
    let mut seed: u64 = 20261215;
    let mut dump_dir: Option<PathBuf> = None;

    let mut i = 4;
    while i < args.len() {
        match args[i].as_str() {
            "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
            "--runs" => { runs = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed = args[i + 1].parse().unwrap(); i += 2; }
            "--dump-dir" => { dump_dir = Some(PathBuf::from(&args[i + 1])); i += 2; }
            other => panic!("Unknown arg: {}", other),
        }
    }

    let t0 = Instant::now();
    let mat = Arc::new(Matrix128::load(&mat_p));
    let grp = Arc::new(GroupAction::load(&grp_p, mat.cols));

    // Collapse all m target rows into canonical target orbits!
    let mut t_seen: HashSet<u128> = HashSet::new();
    let mut t_orbs: Vec<(u128, usize)> = Vec::new();
    let mut orb_buf = [0u128; 32];
    for &rm in &mat.row_masks {
        if rm == 0 || rm.count_ones() <= 1 { continue; }
        let (rep, w) = grp.orbit_of(rm, &mut orb_buf);
        if t_seen.insert(rep) {
            t_orbs.push((rep, w));
        }
    }
    let t_orbs = Arc::new(t_orbs);
    let max_gates = (mat.rows * 16).max(300);

    let next_run = Arc::new(AtomicUsize::new(0));
    let best: Arc<Mutex<Option<Circuit>>> = Arc::new(Mutex::new(None));
    let elites: Arc<Mutex<Vec<Circuit>>> = Arc::new(Mutex::new(Vec::new()));
    let seen_sigs: Arc<Mutex<HashSet<u64>>> = Arc::new(Mutex::new(HashSet::new()));
    let feas_cnt = Arc::new(AtomicUsize::new(0));

    let mut handles = Vec::new();
    for tid in 0..threads.max(1) {
        let mat_c = Arc::clone(&mat);
        let grp_c = Arc::clone(&grp);
        let torb_c = Arc::clone(&t_orbs);
        let nr_c = Arc::clone(&next_run);
        let best_c = Arc::clone(&best);
        let elites_c = Arc::clone(&elites);
        let sigs_c = Arc::clone(&seen_sigs);
        let feas_c = Arc::clone(&feas_cnt);
        let out_pc = out_p.clone();

        handles.push(thread::spawn(move || {
            loop {
                let r = nr_c.fetch_add(1, Ordering::Relaxed);
                if r >= runs { break; }
                let mut rng = Rng::new(seed ^ ((r as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)) ^ ((tid as u64) << 40));
                let top_k = if r < 3 { 1 } else { 2 + (r % 5) };
                let norm_mode = (r % 3) as u8;
                let use_seq = (r % 2) == 1;
                let depth_wt = if cap <= 8 { 4_000 + (rng.usize(4) as i64) * 2_000 } else { 400 + (rng.usize(4) as i64) * 300 };

                if let Some(c) = run_quotient_rnbp_once(&mat_c, &grp_c, &torb_c, cap, &mut rng, top_k, norm_mode, use_seq, depth_wt, max_gates) {
                    feas_c.fetch_add(1, Ordering::Relaxed);
                    {
                        let mut b = best_c.lock().unwrap();
                        let better = match &*b {
                            None => true,
                            Some(old) => (c.gates.len(), c.depth) < (old.gates.len(), old.depth),
                        };
                        if better {
                            println!(
                                "  [G32-QRNBP r={:03} t={:5.2}s] NEW BEST {}@{} (|G|={} q_orbs={} mode={} tk={})",
                                r, t0.elapsed().as_secs_f64(), c.gates.len(), c.depth, grp_c.g_len, torb_c.len(), norm_mode, top_k
                            );
                            c.save_slp(&out_pc, &format!("G32 Weighted Quotient-RNBP {}@{} |G|={}", c.gates.len(), c.depth, grp_c.g_len));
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
            let fp = ddir.join(format!("qrnbp_{:02}_xor{}_d{}.slp", idx, c.gates.len(), c.depth));
            c.save_slp(&fp, &format!("G32 Quotient-RNBP elite {}@{}", c.gates.len(), c.depth));
        }
    }
    if let Some(ref c) = *b {
        println!(
            "[G32-QRNBP DONE] best={}@{} | feas={}/{} unique_elites={} | |G|={} q_orbs={} elapsed={:.2}s",
            c.gates.len(), c.depth, feas_cnt.load(Ordering::Relaxed), runs, el.len(), grp.g_len, t_orbs.len(), elapsed
        );
    } else {
        println!(
            "[G32-QRNBP DONE] NO FEASIBLE CIRCUIT AT CAP={} (runs={}, elapsed={:.2}s)",
            cap, runs, elapsed
        );
    }
}
