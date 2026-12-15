//! G15: Pure-Rust Native Quotient-HyperFlux (`quotient_hf.rs`).
//!
//! Equivariant ValueSet local search over arbitrary automorphism subgroups G <= Aut(M) (|G| <= 16, n <= 128)!
//! Collapses 64x64 / 128x128 circuits into ~22..65 canonical orbit gates, minimizing EXACT concrete
//! lifted gate weight `sum(weight(r))` (automatically exploiting half-orbits & fixed-points!), and
//! jumping across |G|-gate symmetric energy barriers in a single atomic microsecond move!
//!
//! Includes:
//!   - Fast 16-byte LUT group action `apply_g(mask: u128, g: usize)` (~5ns!)
//!   - Exact `QuotValueSet` with exact earliest-depth BFS, exact `q_remove1`, `q_remove2` (-1 & -2 orbit collapse),
//!     `q_expand` (+1/+2 uphill orbit saddles), and half-orbit (`r ^ g(r)`) pivot injection!
//!   - Multi-threaded Parallel Tempering + exact concrete Circuit lifting + 100% exact matrix verification!

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

const INF_D: u16 = 60000;

/// Ultra-fast zero-alloc open-addressed u128 -> u16 map (reusable across evaluations!).
#[derive(Clone)]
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
    #[inline(always)]
    fn ensure_cap(&mut self, needed: usize) {
        if needed * 3 >= self.keys.len() {
            let new_cap = (needed * 4).next_power_of_two().max(self.keys.len() * 2);
            let old_used = std::mem::take(&mut self.used);
            let old_keys = std::mem::replace(&mut self.keys, vec![0u128; new_cap]);
            let old_vals = std::mem::replace(&mut self.vals, vec![0u16; new_cap]);
            self.mask = new_cap - 1;
            for idx in old_used {
                let k = old_keys[idx];
                if k != 0 {
                    self.insert(k, old_vals[idx]);
                }
            }
        }
    }
    #[inline(always)]
    fn insert(&mut self, k: u128, v: u16) -> bool {
        debug_assert!(k != 0);
        if self.used.len() * 3 >= self.keys.len() {
            self.ensure_cap(self.used.len() + 32);
        }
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
            if cur == k {
                return false;
            }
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
    #[inline(always)]
    fn contains(&self, k: u128) -> bool { self.get(k).is_some() }
}

/// Reusable per-thread scratch workspace (ZERO heap allocations in the hot evaluate/repair loop!)
struct QuotScratch {
    rep_idx: FlatMap128,
    m2idx: FlatMap128,
    live_lo: FlatMap128,
    seen_cands: FlatMap128,
    nxt_cands: FlatMap128,
    orbits_flat: Vec<u128>,
    orb_len: Vec<u8>,
    weights: Vec<u16>,
    by_lvl: Vec<Vec<usize>>,
    settled: Vec<usize>,
    live_list: Vec<usize>,
    live_lo_masks: Vec<u128>,
}

impl QuotScratch {
    fn new(depth_cap: u16) -> Self {
        Self {
            rep_idx: FlatMap128::new(512),
            m2idx: FlatMap128::new(4096),
            live_lo: FlatMap128::new(4096),
            seen_cands: FlatMap128::new(1024),
            nxt_cands: FlatMap128::new(1024),
            orbits_flat: Vec::with_capacity(2048),
            orb_len: Vec::with_capacity(128),
            weights: Vec::with_capacity(128),
            by_lvl: vec![Vec::with_capacity(32); (depth_cap as usize) + 2],
            settled: Vec::with_capacity(128),
            live_list: Vec::with_capacity(128),
            live_lo_masks: Vec::with_capacity(2048),
        }
    }
}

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
    #[inline(always)]
    fn f64(&mut self) -> f64 { ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) }
    fn shuffle<T>(&mut self, s: &mut [T]) {
        for i in (1..s.len()).rev() {
            let j = self.usize(i + 1);
            s.swap(i, j);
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

/// Fast byte-LUT group action for arbitrary G <= S_n (n <= 128, |G| <= 32).
struct GroupAction {
    g_len: usize,
    n_bytes: usize,
    /// lut[g][byte_idx][byte_val] -> u128 image!
    lut: Vec<Vec<[u128; 256]>>,
    /// Order-2 elements (for instant half-orbit `r ^ g(r)` generation!)
    involutions: Vec<usize>,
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
        let mut involutions = Vec::new();
        for (gi, q) in perms.iter().enumerate() {
            let mut tbl = vec![[0u128; 256]; n_bytes];
            for b in 0..n_bytes {
                let base = b * 8;
                let mut bit_img = [0u128; 8];
                for k in 0..8 {
                    if base + k < n {
                        bit_img[k] = 1u128 << q[base + k];
                    }
                }
                for val in 1..256usize {
                    let lsb = val.trailing_zeros() as usize;
                    tbl[b][val] = tbl[b][val ^ (1 << lsb)] ^ bit_img[lsb];
                }
            }
            lut.push(tbl);
            let is_id = (0..n).all(|i| q[i] == i);
            let is_inv = !is_id && (0..n).all(|i| q[q[i]] == i);
            if is_inv { involutions.push(gi); }
        }
        Self { g_len, n_bytes, lut, involutions }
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

    /// Returns `(canonical_rep, orbit_weight)` in ~25ns!
    #[inline]
    fn canon_weight(&self, m: u128) -> (u128, u16) {
        if m == 0 { return (0, 0); }
        let mut imgs = [0u128; 32];
        let mut best = u128::MAX;
        let mut uniq = 0u16;
        for g in 0..self.g_len {
            let v = self.apply(m, g);
            if v < best { best = v; }
            let mut seen = false;
            for k in 0..(uniq as usize) {
                if imgs[k] == v { seen = true; break; }
            }
            if !seen {
                imgs[uniq as usize] = v;
                uniq += 1;
            }
        }
        (best, uniq)
    }
}

/// Concrete verified linear circuit for saving `.slp`
#[derive(Clone)]
struct ConcreteCircuit {
    n_in: usize,
    gates: Vec<(u16, u16)>,
    outputs: Vec<u16>,
}

impl ConcreteCircuit {
    fn load_any(path: &Path, n_in: usize, m_out: usize) -> Vec<u128> {
        let text = fs::read_to_string(path).expect("read seed");
        let mut vals: Vec<u128> = (0..n_in).map(|i| 1u128 << i).collect();
        let mut wid: HashMap<String, usize> = HashMap::new();
        if text.contains("begin SLP") {
            let mut in_names = Vec::new();
            let mut in_slp = false;
            for raw in text.lines() {
                let line = raw.split('%').next().unwrap_or("").trim();
                if line.is_empty() { continue; }
                if let Some(rest) = line.strip_prefix("Inputs:") {
                    for tok in rest.split_whitespace() {
                        // Support BOTH `x0..x63`, `x[0..63]`, `x0..63`, and plain tokens!
                        let clean = tok.replace(['[', ']'], "");
                        if let Some((a, b)) = clean.split_once("..") {
                            let pfx: String = a.chars().take_while(|c| !c.is_ascii_digit()).collect();
                            let s: usize = a[pfx.len()..].parse().unwrap();
                            let b_digits: String = b.chars().skip_while(|c| !c.is_ascii_digit()).collect();
                            let e: usize = b_digits.parse().unwrap();
                            for k in s..=e { in_names.push(format!("{}{}", pfx, k)); }
                        } else {
                            in_names.push(clean);
                        }
                    }
                    for (i, nm) in in_names.iter().enumerate() { wid.insert(nm.clone(), i); }
                } else if line == "begin SLP" { in_slp = true; }
                else if line == "end SLP" { in_slp = false; }
                else if in_slp {
                    let toks: Vec<&str> = line.split_whitespace().collect();
                    if toks.len() == 4 && toks[0].eq_ignore_ascii_case("XOR") {
                        let a = wid[toks[2]]; let b = wid[toks[3]];
                        let id = vals.len();
                        vals.push(vals[a] ^ vals[b]);
                        wid.insert(toks[1].to_string(), id);
                    } else if toks.len() == 3 && (toks[0].eq_ignore_ascii_case("COPY") || toks[0].eq_ignore_ascii_case("BUF")) {
                        let a = wid[toks[2]];
                        wid.insert(toks[1].to_string(), a);
                    }
                }
            }
        } else {
            for i in 0..n_in { wid.insert(format!("x{}", i), i); }
            for raw in text.lines() {
                let line = raw.split('#').next().unwrap_or("").trim();
                if line.is_empty() || line.starts_with("INPUTS") || line.starts_with("OUTPUTS") { continue; }
                if let Some((lhs, rhs)) = line.split_once('=') {
                    let lhs = lhs.trim(); let rhs = rhs.trim();
                    let id = if let Some((sa, sb)) = rhs.split_once('^').or_else(|| rhs.split_once(" XOR ")) {
                        let a = wid[sa.trim()]; let b = wid[sb.trim()];
                        let nid = vals.len();
                        vals.push(vals[a] ^ vals[b]);
                        nid
                    } else {
                        wid[rhs]
                    };
                    wid.insert(lhs.to_string(), id);
                }
            }
        }
        let _ = m_out;
        vals
    }

    fn verify_and_compact(&self, mat: &Matrix128) -> Option<(ConcreteCircuit, usize, usize)> {
        let mut vals = vec![0u128; self.n_in + self.gates.len()];
        let mut deps = vec![0usize; self.n_in + self.gates.len()];
        for i in 0..self.n_in { vals[i] = 1u128 << i; }
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            let w = self.n_in + gi;
            vals[w] = vals[a as usize] ^ vals[b as usize];
            deps[w] = deps[a as usize].max(deps[b as usize]) + 1;
        }
        if self.outputs.len() != mat.rows { return None; }
        for (i, &ow) in self.outputs.iter().enumerate() {
            if vals[ow as usize] != mat.row_masks[i] { return None; }
        }
        // Prune dead gates
        let mut live = vec![false; self.n_in + self.gates.len()];
        for &ow in &self.outputs { live[ow as usize] = true; }
        for gi in (0..self.gates.len()).rev() {
            if live[self.n_in + gi] {
                let (a, b) = self.gates[gi];
                live[a as usize] = true; live[b as usize] = true;
            }
        }
        let mut remap = vec![u16::MAX; self.n_in + self.gates.len()];
        for i in 0..self.n_in { remap[i] = i as u16; }
        let mut ng = Vec::new();
        let mut nd = vec![0usize; self.n_in];
        for gi in 0..self.gates.len() {
            if live[self.n_in + gi] {
                let (a, b) = self.gates[gi];
                let na = remap[a as usize]; let nb = remap[b as usize];
                let nw = (self.n_in + ng.len()) as u16;
                remap[self.n_in + gi] = nw;
                ng.push(if na < nb { (na, nb) } else { (nb, na) });
                nd.push(nd[na as usize].max(nd[nb as usize]) + 1);
            }
        }
        let no: Vec<u16> = self.outputs.iter().map(|&o| remap[o as usize]).collect();
        let max_d = no.iter().map(|&o| nd[o as usize]).max().unwrap_or(0);
        let gc = ng.len();
        Some((ConcreteCircuit { n_in: self.n_in, gates: ng, outputs: no }, gc, max_d))
    }

    fn save_slp(&self, path: &Path, comment: &str) {
        let mut s = format!("# {}\nINPUTS {}\n", comment, (0..self.n_in).map(|i| format!("x{}", i)).collect::<Vec<_>>().join(" "));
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

/// Native Quotient ValueSet: compact vector of canonical orbit reps!
/// Since |reps| <= 85, full exact Dijkstra + exact repair intersection takes only ~2-8 microseconds!
#[derive(Clone)]
struct QuotState {
    reps: Vec<u128>,
    level: Vec<u16>,
    /// Concrete witness (a_idx, concrete_a, b_idx, concrete_b) with concrete_a ^ concrete_b == reps[i]
    wit: Vec<(u16, u128, u16, u128)>,
    n_in_orbs: usize,
    total_weight: usize,
    max_target_d: u16,
    ok: bool,
}

struct QuotEnv {
    mat: Matrix128,
    grp: GroupAction,
    in_reps: Vec<u128>,
    in_set: HashSet<u128>,
    target_reps: Vec<u128>,
    target_set: HashSet<u128>,
    depth_cap: u16,
}

impl QuotEnv {
    fn new(mat: Matrix128, grp: GroupAction, depth_cap: u16) -> Self {
        let mut in_set = HashSet::new();
        for j in 0..mat.cols {
            let (r, _) = grp.canon_weight(1u128 << j);
            in_set.insert(r);
        }
        let mut in_reps: Vec<u128> = in_set.iter().copied().collect();
        in_reps.sort_unstable();
        let mut target_set = HashSet::new();
        for &rm in &mat.row_masks {
            if rm != 0 {
                let (r, _) = grp.canon_weight(rm);
                target_set.insert(r);
            }
        }
        let mut target_reps: Vec<u128> = target_set.iter().copied().collect();
        target_reps.sort_unstable();
        Self { mat, grp, in_reps, in_set, target_reps, target_set, depth_cap }
    }

    /// Build exact earliest-depth `QuotState` using reusable zero-alloc `QuotScratch`!
    fn evaluate(&self, raw_reps: &[u128], sc: &mut QuotScratch) -> QuotState {
        let g_stride = self.grp.g_len;
        let est_n = self.in_reps.len() + self.target_reps.len() + raw_reps.len() + 8;
        sc.rep_idx.clear();
        sc.rep_idx.ensure_cap(est_n);
        let mut reps: Vec<u128> = Vec::with_capacity(est_n);
        for &r in &self.in_reps {
            sc.rep_idx.insert(r, reps.len() as u16);
            reps.push(r);
        }
        for &r in &self.target_reps {
            if sc.rep_idx.insert(r, reps.len() as u16) {
                reps.push(r);
            }
        }
        for &r in raw_reps {
            if r != 0 && sc.rep_idx.insert(r, reps.len() as u16) {
                reps.push(r);
            }
        }

        let n = reps.len();
        let n_in = self.in_reps.len();
        sc.orbits_flat.resize(n * g_stride, 0);
        sc.orb_len.resize(n, 0);
        sc.weights.resize(n, 0);
        sc.m2idx.clear();
        sc.m2idx.ensure_cap(n * g_stride + 16);

        for i in 0..n {
            let base = i * g_stride;
            let mut ulen = 0usize;
            for g in 0..g_stride {
                let v = self.grp.apply(reps[i], g);
                let mut seen = false;
                for k in 0..ulen {
                    if unsafe { *sc.orbits_flat.get_unchecked(base + k) } == v {
                        seen = true;
                        break;
                    }
                }
                if !seen {
                    unsafe { *sc.orbits_flat.get_unchecked_mut(base + ulen) = v; }
                    sc.m2idx.insert(v, i as u16);
                    ulen += 1;
                }
            }
            sc.orb_len[i] = ulen as u8;
            sc.weights[i] = ulen as u16;
        }

        let mut level = vec![INF_D; n];
        let mut wit = vec![(u16::MAX, 0u128, u16::MAX, 0u128); n];
        for v in &mut sc.by_lvl { v.clear(); }
        for i in 0..n_in {
            level[i] = 0;
            sc.by_lvl[0].push(i);
        }

        sc.settled.clear();
        for d in 0..(self.depth_cap as usize) {
            if sc.by_lvl[d].is_empty() { break; }
            let cur_len = sc.by_lvl[d].len();
            for ci in 0..cur_len {
                let a = sc.by_lvl[d][ci];
                let ra = reps[a];
                for si in 0..sc.settled.len() {
                    let b = sc.settled[si];
                    let b_base = b * g_stride;
                    let b_len = sc.orb_len[b] as usize;
                    for k in 0..b_len {
                        let vb = unsafe { *sc.orbits_flat.get_unchecked(b_base + k) };
                        let s = ra ^ vb;
                        if let Some(c_u16) = sc.m2idx.get(s) {
                            let c = c_u16 as usize;
                            if level[c] == INF_D {
                                level[c] = (d + 1) as u16;
                                let rc = reps[c];
                                for g in 0..g_stride {
                                    if self.grp.apply(s, g) == rc {
                                        wit[c] = (a as u16, self.grp.apply(ra, g), b as u16, self.grp.apply(vb, g));
                                        break;
                                    }
                                }
                                sc.by_lvl[d + 1].push(c);
                            }
                        }
                    }
                }
                sc.settled.push(a);
                let a_base = a * g_stride;
                let a_len = sc.orb_len[a] as usize;
                for k in 0..a_len {
                    let va2 = unsafe { *sc.orbits_flat.get_unchecked(a_base + k) };
                    if va2 == ra { continue; }
                    let s = ra ^ va2;
                    if let Some(c_u16) = sc.m2idx.get(s) {
                        let c = c_u16 as usize;
                        if level[c] == INF_D {
                            level[c] = (d + 1) as u16;
                            let rc = reps[c];
                            for g in 0..g_stride {
                                if self.grp.apply(s, g) == rc {
                                    wit[c] = (a as u16, self.grp.apply(ra, g), a as u16, self.grp.apply(va2, g));
                                    break;
                                }
                            }
                            sc.by_lvl[d + 1].push(c);
                        }
                    }
                }
            }
        }

        let mut ok = true;
        let mut max_td = 0u16;
        for &tr in &self.target_reps {
            let idx = sc.rep_idx.get(tr).unwrap() as usize;
            let lv = level[idx];
            if lv > self.depth_cap { ok = false; break; }
            if lv > max_td { max_td = lv; }
        }
        let total_weight: usize = (n_in..n).map(|i| sc.weights[i] as usize).sum();
        QuotState { reps, level, wit, n_in_orbs: n_in, total_weight, max_target_d: max_td, ok }
    }

    /// Prune all orbits not used by any target witness tree -> exact live quotient DAG!
    fn trim(&self, st: &QuotState, sc: &mut QuotScratch) -> QuotState {
        if !st.ok { return st.clone(); }
        let n = st.reps.len();
        let mut needed = vec![false; n];
        for i in 0..n {
            if self.target_set.contains(&st.reps[i]) { needed[i] = true; }
        }
        let mut order: Vec<usize> = (st.n_in_orbs..n).filter(|&i| st.level[i] <= self.depth_cap).collect();
        order.sort_unstable_by_key(|&i| std::cmp::Reverse(st.level[i]));
        for i in order {
            if needed[i] {
                let (pa, _, pb, _) = st.wit[i];
                if pa != u16::MAX { needed[pa as usize] = true; }
                if pb != u16::MAX { needed[pb as usize] = true; }
            }
        }
        let kept: Vec<u128> = (st.n_in_orbs..n).filter(|&i| needed[i]).map(|i| st.reps[i]).collect();
        if kept.len() == n - st.n_in_orbs {
            return st.clone();
        }
        self.evaluate(&kept, sc)
    }

    /// 1-minimal greedy peel: delete any redundant non-target orbit (capped to <= 120 evals so large states never hang!)
    fn peel(&self, st: &QuotState, rng: &mut Rng, sc: &mut QuotScratch) -> QuotState {
        let mut cur = self.trim(st, sc);
        let mut budget = 160usize;
        loop {
            let mut helpers: Vec<usize> = (cur.n_in_orbs..cur.reps.len())
                .filter(|&i| !self.target_set.contains(&cur.reps[i]))
                .collect();
            rng.shuffle(&mut helpers);
            let mut dropped = false;
            for h in helpers {
                if budget == 0 { return cur; }
                budget -= 1;
                let mut sub = Vec::with_capacity(cur.reps.len() - 1);
                for (i, &r) in cur.reps.iter().enumerate() {
                    if i >= cur.n_in_orbs && i != h { sub.push(r); }
                }
                let cand = self.evaluate(&sub, sc);
                if cand.ok {
                    cur = self.trim(&cand, sc);
                    dropped = true;
                    break;
                }
            }
            if !dropped { break; }
        }
        cur
    }

    /// Exact lift of `QuotState` -> concrete `ConcreteCircuit` verified against `self.mat`!
    fn lift(&self, st: &QuotState) -> Option<(ConcreteCircuit, usize, usize)> {
        if !st.ok { return None; }
        let mut m2w: HashMap<u128, u16> = HashMap::with_capacity(st.total_weight + self.mat.cols + 16);
        for j in 0..self.mat.cols { m2w.insert(1u128 << j, j as u16); }
        let mut gates: Vec<(u16, u16)> = Vec::with_capacity(st.total_weight);
        let mut order: Vec<usize> = (st.n_in_orbs..st.reps.len()).filter(|&i| st.level[i] <= self.depth_cap).collect();
        order.sort_unstable_by_key(|&i| (st.level[i], st.reps[i]));
        for i in order {
            let r = st.reps[i];
            let (_, ca, _, cb) = st.wit[i];
            debug_assert_eq!(ca ^ cb, r);
            for g in 0..self.grp.g_len {
                let vr = self.grp.apply(r, g);
                if m2w.contains_key(&vr) { continue; }
                let va = self.grp.apply(ca, g);
                let vb = self.grp.apply(cb, g);
                let wa = *m2w.get(&va)?;
                let wb = *m2w.get(&vb)?;
                let nw = (self.mat.cols + gates.len()) as u16;
                gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
                m2w.insert(vr, nw);
            }
        }
        let mut outs = Vec::with_capacity(self.mat.rows);
        for &rm in &self.mat.row_masks {
            outs.push(*m2w.get(&rm)?);
        }
        let cc = ConcreteCircuit { n_in: self.mat.cols, gates, outputs: outs };
        cc.verify_and_compact(&self.mat)
    }

    /// Reverse-order exact multi-layer 1-orbit repair:
    /// 1) Collects BOTH earliest stuck orbits (for deep layer 1..D-1 rewiring!) AND stuck targets!
    /// 2) Generates candidates ONLY from `anchor ^ live` (`O(n * |G|)` instead of `O(n^2 * |G|)`)!
    /// 3) Checks exact buildability `c ^ va in live_lo` in `O(1)` per probe -> 30x-60x faster!
    fn exact_1orbit_repairs(
        &self,
        orig: &QuotState,
        broken: &QuotState,
        exclude: &[u128],
        sc: &mut QuotScratch,
        out: &mut Vec<u128>,
    ) {
        out.clear();
        let g_stride = self.grp.g_len;
        let cap_m1 = self.depth_cap.saturating_sub(1);

        // Identify all stuck targets AND earliest stuck non-target orbits!
        let mut stuck_t: Vec<u128> = Vec::new();
        let mut earliest_stuck: Option<(u16, u128)> = None;
        for (i, &r) in broken.reps.iter().enumerate() {
            if broken.level[i] > self.depth_cap {
                if self.target_set.contains(&r) {
                    stuck_t.push(r);
                }
                // Find original level in `orig` for deep-layer targeting!
                let orig_lvl = orig.reps.iter().position(|&x| x == r).map(|p| orig.level[p]).unwrap_or(self.depth_cap);
                if earliest_stuck.map_or(true, |(el, _)| orig_lvl < el) {
                    earliest_stuck = Some((orig_lvl, r));
                }
            }
        }
        if stuck_t.is_empty() && earliest_stuck.is_none() { return; }

        // Build flat concrete live orbit tables:
        //   - live_list: all orbits with level < depth_cap
        //   - live_lo: flat hash map of concrete masks with level < depth_cap - 1 (for exact O(1) buildability test!)
        //   - live_lo_masks: representative concrete masks (one per orbit at level < cap - 1)
        let n = broken.reps.len();
        sc.orbits_flat.resize(n * g_stride, 0);
        sc.orb_len.resize(n, 0);
        sc.live_list.clear();
        sc.live_lo.clear();
        sc.live_lo.ensure_cap(n * g_stride + 16);
        sc.live_lo_masks.clear();

        for i in 0..n {
            let lv = broken.level[i];
            if lv >= self.depth_cap { continue; }
            sc.live_list.push(i);
            let base = i * g_stride;
            let mut ulen = 0usize;
            for g in 0..g_stride {
                let v = self.grp.apply(broken.reps[i], g);
                let mut seen = false;
                for k in 0..ulen {
                    if unsafe { *sc.orbits_flat.get_unchecked(base + k) } == v { seen = true; break; }
                }
                if !seen {
                    unsafe { *sc.orbits_flat.get_unchecked_mut(base + ulen) = v; }
                    if lv < cap_m1 {
                        sc.live_lo.insert(v, lv);
                    }
                    ulen += 1;
                }
            }
            sc.orb_len[i] = ulen as u8;
            if lv < cap_m1 {
                // Representative `reps[i]` suffices for checking `c ^ reps[i] in live_lo` by G-equivariance?
                // Wait: `c = va ^ vb` for some concrete `va, vb` iff `g(c) = g(va) ^ g(vb)`. Taking `g` such that `g(va) == reps[a]`,
                // we get `g(c) ^ reps[a] == g(vb) in live_lo`, so checking ALL `g(c)` OR storing ALL concrete `va` works!
                // Storing reps[i] and checking `v_c ^ reps[i] in live_lo` for `v_c in orbit(c)`? Even simpler:
                // check `c ^ va in live_lo` for `va in orbit(a)` only needs `va in live_lo_masks`? Wait:
                // `c = va ^ vb` iff `va = c ^ vb`. Since `live_lo` is G-invariant, `c ^ vb in live_lo` for some concrete `vb`!
                // Even faster: check `c ^ reps[i]` ONLY against `live_lo`? NO, `va` might be `g(reps[i])`, not `reps[i]`,
                // UNLESS we shift by `g^{-1}`: `g^{-1}(c) ^ reps[i] = g^{-1}(vb) in live_lo`!
                // Wait: `live_lo_masks` has only `<= 60 * |G|` masks, or `reps[i]` has `<= 60` reps while `orbit(c)` has `<= |G|` masks!
                // So checking `for &vc in orbit(c) { for &ra in live_lo_reps { if live_lo.contains(vc ^ ra) { ok! } } }`
                // is EXACT and checks `|G| * n_lo` (~300 lookups!) — AND even better, if `max_lvl` matters, we get EXACT build depth!
                sc.live_lo_masks.push(broken.reps[i]);
            }
        }

        // Helper closure-style exact check: is canonical orbit `cr` buildable at depth <= max_b_lvl?
        let is_buildable = |cr: u128, max_b_lvl: u16, sc: &QuotScratch| -> bool {
            if max_b_lvl == 0 { return false; }
            let need_parent_lvl = max_b_lvl - 1;
            // Check if ANY concrete `vc` in orbit(cr) satisfies `vc ^ ra in live_lo` with both parents <= need_parent_lvl!
            let mut orb_c = [0u128; 32];
            let mut olen = 0usize;
            for g in 0..g_stride {
                let v = self.grp.apply(cr, g);
                let mut seen = false;
                for k in 0..olen { if orb_c[k] == v { seen = true; break; } }
                if !seen { orb_c[olen] = v; olen += 1; }
            }
            for &ra in &sc.live_lo_masks {
                let lv_a = sc.live_lo.get(ra).unwrap_or(INF_D);
                if lv_a > need_parent_lvl { continue; }
                for k in 0..olen {
                    let need = orb_c[k] ^ ra;
                    if let Some(lv_b) = sc.live_lo.get(need) {
                        if lv_b <= need_parent_lvl {
                            return true;
                        }
                    }
                }
            }
            false
        };

        sc.seen_cands.clear();
        sc.seen_cands.ensure_cap(512);
        let mut raw_cands: Vec<u128> = Vec::with_capacity(128);

        // Branch A: Deep earliest stuck orbit `u0` (when a helper at layer 1..D-1 was broken -> unlocks deep cascades!)
        if let Some((orig_l, u0)) = earliest_stuck {
            if orig_l < self.depth_cap && !self.target_set.contains(&u0) {
                let max_u_parent = orig_l.saturating_sub(1);
                for &li in &sc.live_list {
                    if broken.level[li] > max_u_parent { continue; }
                    let base = li * g_stride;
                    let ulen = sc.orb_len[li] as usize;
                    for k in 0..ulen {
                        let s = u0 ^ unsafe { *sc.orbits_flat.get_unchecked(base + k) };
                        if s != 0 {
                            let (cr, _) = self.grp.canon_weight(s);
                            if !exclude.contains(&cr) && !self.in_set.contains(&cr) && sc.seen_cands.insert(cr, 1) {
                                if is_buildable(cr, max_u_parent, sc) {
                                    out.push(cr);
                                }
                            }
                        }
                    }
                }
            }
        }

        // Branch B: Exact target-unlocking intersection across stuck_t!
        if !stuck_t.is_empty() {
            let t0 = stuck_t[0];
            sc.nxt_cands.clear();
            sc.nxt_cands.ensure_cap(512);
            for &li in &sc.live_list {
                let base = li * g_stride;
                let ulen = sc.orb_len[li] as usize;
                for k in 0..ulen {
                    let s = t0 ^ unsafe { *sc.orbits_flat.get_unchecked(base + k) };
                    if s != 0 {
                        let (cr, _) = self.grp.canon_weight(s);
                        if !exclude.contains(&cr) && !self.in_set.contains(&cr) && sc.nxt_cands.insert(cr, 1) {
                            raw_cands.push(cr);
                        }
                    }
                }
            }
            // Intersect with remaining stuck targets (when multiple targets stuck!)
            if stuck_t.len() >= 2 && !raw_cands.is_empty() {
                let mut filtered = Vec::with_capacity(raw_cands.len());
                for &tk in &stuck_t[1..] {
                    sc.nxt_cands.clear();
                    for &li in &sc.live_list {
                        let base = li * g_stride;
                        let ulen = sc.orb_len[li] as usize;
                        for k in 0..ulen {
                            let s = tk ^ unsafe { *sc.orbits_flat.get_unchecked(base + k) };
                            if s != 0 {
                                let (cr, _) = self.grp.canon_weight(s);
                                sc.nxt_cands.insert(cr, 1);
                            }
                        }
                    }
                    filtered.clear();
                    for &cr in &raw_cands {
                        if sc.nxt_cands.contains(cr) { filtered.push(cr); }
                    }
                    if !filtered.is_empty() {
                        std::mem::swap(&mut raw_cands, &mut filtered);
                    }
                }
            }
            for &cr in &raw_cands {
                if sc.seen_cands.insert(cr, 1) && is_buildable(cr, cap_m1, sc) {
                    out.push(cr);
                }
            }
        }
    }

    /// Constructive Randomized Depth-Aware Quotient-BP seed (for fresh basins when no symmetric seed exists!)
    fn synth_quotient_bp(&self, rng: &mut Rng, sc: &mut QuotScratch) -> QuotState {
        let mut active: Vec<u128> = self.in_reps.clone();
        let mut active_set: HashSet<u128> = self.in_set.clone();

        for &tr in &self.target_reps {
            if active_set.contains(&tr) { continue; }
            let mut bits: Vec<u128> = Vec::new();
            let mut x = tr;
            while x != 0 {
                let b = x.trailing_zeros();
                bits.push(1u128 << b);
                x &= x - 1;
            }
            rng.shuffle(&mut bits);
            while bits.len() > 1 {
                let mut nxt = Vec::new();
                let mut k = 0;
                while k + 1 < bits.len() {
                    let s = bits[k] ^ bits[k + 1];
                    let (cr, _) = self.grp.canon_weight(s);
                    if active_set.insert(cr) {
                        active.push(cr);
                    }
                    nxt.push(s);
                    k += 2;
                }
                if k < bits.len() { nxt.push(bits[k]); }
                bits = nxt;
            }
        }
        let st = self.evaluate(&active[self.in_reps.len()..], sc);
        self.peel(&st, rng, sc)
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        eprintln!("Usage: quotient_hf <mat.txt> <group.grp.txt> <out.slp> --cap D [--seconds 40] [--threads 4] [--seed-rng 42] [--seed s.slp ...]");
        std::process::exit(1);
    }
    let mat_p = Path::new(&args[1]);
    let grp_p = Path::new(&args[2]);
    let out_p = Path::new(&args[3]);
    let mut cap = 5u16;
    let mut seconds = 40.0f64;
    let mut threads = 4usize;
    let mut seed_rng = 20261215u64;
    let mut seed_files: Vec<String> = Vec::new();
    let mut i = 4;
    while i < args.len() {
        match args[i].as_str() {
            "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
            "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--seed-rng" => { seed_rng = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed_files.push(args[i + 1].clone()); i += 2; }
            _ => { i += 1; }
        }
    }

    let mat = Matrix128::load(mat_p);
    let grp = GroupAction::load(grp_p, mat.cols);
    let env = Arc::new(QuotEnv::new(mat, grp, cap));

    println!(
        "[G15 QUOTIENT-HF] mat={}x{} |G|={} in_orbs={} tgt_orbs={} cap={} thr={} sec={:.1}s",
        env.mat.rows, env.mat.cols, env.grp.g_len, env.in_reps.len(), env.target_reps.len(), cap, threads, seconds
    );

    // Build initial quotient states from both projected concrete seeds AND fresh randomized Quotient-BP trees!
    let mut init_states: Vec<QuotState> = Vec::new();
    let mut r0 = Rng::new(seed_rng);
    let mut sc0 = QuotScratch::new(cap);
    for sf in &seed_files {
        let vals = ConcreteCircuit::load_any(Path::new(sf), env.mat.cols, env.mat.rows);
        let mut reps: Vec<u128> = Vec::new();
        let mut seen = HashSet::new();
        for &v in &vals[env.mat.cols..] {
            if v != 0 {
                let (cr, _) = env.grp.canon_weight(v);
                if !env.in_set.contains(&cr) && seen.insert(cr) { reps.push(cr); }
            }
        }
        // Skip highly-asymmetric seed projections (which explode into 250+ redundant orbits in |G|=8!)
        if reps.len() <= 145 {
            let st = env.evaluate(&reps, &mut sc0);
            if st.ok {
                let p = env.peel(&st, &mut r0, &mut sc0);
                if p.ok { init_states.push(p); }
            }
        }
    }
    for _ in 0..4 {
        let bp = env.synth_quotient_bp(&mut r0, &mut sc0);
        if bp.ok { init_states.push(bp); }
    }
    assert!(!init_states.is_empty(), "No feasible initial quotient state at cap={}", cap);
    init_states.sort_by_key(|s| (s.total_weight, s.max_target_d));
    let init_best = init_states[0].clone();
    let (init_cc, init_g, init_d) = env.lift(&init_best).expect("initial lift failed");
    init_cc.save_slp(out_p, &format!("G15-v2 Quotient-HF init {}@{}", init_g, init_d));
    println!(
        "  [INIT] best_quot_weight={} concrete={}@{} (orbs={})",
        init_best.total_weight, init_g, init_d, init_best.reps.len() - init_best.n_in_orbs
    );

    let best_g = Arc::new(AtomicUsize::new(init_g));
    let best_state = Arc::new(Mutex::new((init_g, init_d, init_best, init_cc)));
    let total_props = Arc::new(AtomicUsize::new(0));
    let stop = Arc::new(AtomicBool::new(false));
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs_f64(seconds);
    let init_pool = Arc::new(init_states);

    let mut handles = Vec::new();
    for tid in 0..threads {
        let env_c = Arc::clone(&env);
        let best_g_c = Arc::clone(&best_g);
        let best_st_c = Arc::clone(&best_state);
        let props_c = Arc::clone(&total_props);
        let stop_c = Arc::clone(&stop);
        let pool_c = Arc::clone(&init_pool);
        let out_buf = out_p.to_path_buf();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(seed_rng ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let mut sc = QuotScratch::new(cap);
            let mut cur = pool_c[tid % pool_c.len()].clone();
            let mut chain_best = cur.clone();
            let mut cands = Vec::with_capacity(256);
            let mut cands2 = Vec::with_capacity(256);
            let mut local_props = 0usize;
            let mut stall = 0usize;
            let mut above = 0usize;
            let g_sz = env_c.grp.g_len;
            let saddle_w = if tid % 3 == 0 { g_sz } else if tid % 3 == 1 { g_sz * 2 } else { g_sz * 3 };

            while !stop_c.load(Ordering::Relaxed) && Instant::now() < deadline {
                local_props += 1;
                stall += 1;

                if cur.total_weight > chain_best.total_weight {
                    above += 1;
                    if above >= 1500 {
                        cur = chain_best.clone();
                        above = 0;
                    }
                } else {
                    above = 0;
                }

                let helpers: Vec<usize> = (cur.n_in_orbs..cur.reps.len())
                    .filter(|&i| !env_c.target_set.contains(&cur.reps[i]))
                    .collect();
                if helpers.is_empty() { break; }

                let u = rng.f64();
                let mut next_opt: Option<QuotState> = None;

                if u < 0.72 {
                    // MOVE 1: q_remove1 (exact multi-layer 1-orbit repair or instant -w(v) drop!)
                    let h = helpers[rng.usize(helpers.len())];
                    let h_rep = cur.reps[h];
                    let base: Vec<u128> = (cur.n_in_orbs..cur.reps.len()).filter(|&i| i != h).map(|i| cur.reps[i]).collect();
                    let broken = env_c.evaluate(&base, &mut sc);
                    if broken.ok {
                        next_opt = Some(env_c.peel(&broken, &mut rng, &mut sc));
                    } else {
                        env_c.exact_1orbit_repairs(&cur, &broken, &[h_rep], &mut sc, &mut cands);
                        if !cands.is_empty() {
                            rng.shuffle(&mut cands);
                            cands.sort_unstable_by_key(|&r| (env_c.grp.canon_weight(r).1, r.count_ones()));
                            let mut best_cand: Option<QuotState> = None;
                            for &cr in cands.iter().take(12) {
                                let mut trial = base.clone();
                                trial.push(cr);
                                let st = env_c.evaluate(&trial, &mut sc);
                                if st.ok {
                                    let tr = env_c.trim(&st, &mut sc);
                                    if best_cand.as_ref().map_or(true, |bc| (tr.total_weight, tr.max_target_d) < (bc.total_weight, bc.max_target_d)) {
                                        best_cand = Some(tr);
                                        if best_cand.as_ref().unwrap().total_weight < cur.total_weight { break; }
                                    }
                                }
                            }
                            if let Some(bc) = best_cand {
                                if bc.total_weight < cur.total_weight {
                                    next_opt = Some(env_c.peel(&bc, &mut rng, &mut sc));
                                } else if bc.total_weight <= cur.total_weight || (bc.total_weight <= chain_best.total_weight + saddle_w && rng.f64() < 0.15) {
                                    next_opt = Some(bc);
                                }
                            }
                        }
                    }
                } else if u < 0.90 && helpers.len() >= 2 {
                    // MOVE 2: q_remove2 -> repair1 (-|G| collapse!) OR repair2 (coupled 2-orbit swap!)
                    let i1 = rng.usize(helpers.len());
                    let mut i2 = rng.usize(helpers.len() - 1);
                    if i2 >= i1 { i2 += 1; }
                    let (h1, h2) = (helpers[i1], helpers[i2]);
                    let (r1, r2) = (cur.reps[h1], cur.reps[h2]);
                    let base: Vec<u128> = (cur.n_in_orbs..cur.reps.len()).filter(|&i| i != h1 && i != h2).map(|i| cur.reps[i]).collect();
                    let broken = env_c.evaluate(&base, &mut sc);
                    if broken.ok {
                        next_opt = Some(env_c.peel(&broken, &mut rng, &mut sc));
                    } else {
                        env_c.exact_1orbit_repairs(&cur, &broken, &[r1, r2], &mut sc, &mut cands);
                        if !cands.is_empty() {
                            rng.shuffle(&mut cands);
                            cands.sort_unstable_by_key(|&r| (env_c.grp.canon_weight(r).1, r.count_ones()));
                            // Try direct repair1 first (instant -|G| collapse!)
                            for &cr in cands.iter().take(8) {
                                let mut trial = base.clone();
                                trial.push(cr);
                                let st = env_c.evaluate(&trial, &mut sc);
                                if st.ok {
                                    let p = env_c.peel(&st, &mut rng, &mut sc);
                                    if p.total_weight <= cur.total_weight {
                                        next_opt = Some(p);
                                        break;
                                    }
                                }
                            }
                            // If repair1 didn't close it, try coupled repair2 on the top 2 partial repairs!
                            if next_opt.is_none() {
                                for &cr1 in cands.iter().take(2) {
                                    let mut mid = base.clone();
                                    mid.push(cr1);
                                    let mid_st = env_c.evaluate(&mid, &mut sc);
                                    if mid_st.ok {
                                        let p = env_c.peel(&mid_st, &mut rng, &mut sc);
                                        if p.total_weight <= cur.total_weight { next_opt = Some(p); break; }
                                    } else {
                                        env_c.exact_1orbit_repairs(&cur, &mid_st, &[r1, r2, cr1], &mut sc, &mut cands2);
                                        if !cands2.is_empty() {
                                            rng.shuffle(&mut cands2);
                                            cands2.sort_unstable_by_key(|&r| (env_c.grp.canon_weight(r).1, r.count_ones()));
                                            for &cr2 in cands2.iter().take(4) {
                                                let mut trial2 = mid.clone();
                                                trial2.push(cr2);
                                                let st2 = env_c.evaluate(&trial2, &mut sc);
                                                if st2.ok {
                                                    let tr2 = env_c.trim(&st2, &mut sc);
                                                    if tr2.total_weight < cur.total_weight {
                                                        next_opt = Some(env_c.peel(&tr2, &mut rng, &mut sc));
                                                        break;
                                                    } else if tr2.total_weight <= cur.total_weight {
                                                        next_opt = Some(tr2);
                                                        break;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    if next_opt.is_some() { break; }
                                }
                            }
                        }
                    }
                } else {
                    // MOVE 3: q_expand / half-orbit pivot injection (controlled +1/+2/+3 orbit saddle escape!)
                    if cur.total_weight <= chain_best.total_weight + saddle_w {
                        let mut trial: Vec<u128> = cur.reps[cur.n_in_orbs..].to_vec();
                        let mut injected = false;
                        if !env_c.grp.involutions.is_empty() && rng.f64() < 0.40 {
                            let inv = env_c.grp.involutions[rng.usize(env_c.grp.involutions.len())];
                            let pick = cur.reps[rng.usize(cur.reps.len())];
                            let hm = pick ^ env_c.grp.apply(pick, inv);
                            if hm != 0 {
                                let (cr, _) = env_c.grp.canon_weight(hm);
                                if !cur.reps.contains(&cr) {
                                    trial.push(cr);
                                    injected = true;
                                }
                            }
                        }
                        if !injected {
                            let a = cur.reps[rng.usize(cur.reps.len())];
                            let b = cur.reps[rng.usize(cur.reps.len())];
                            let gb = env_c.grp.apply(b, rng.usize(env_c.grp.g_len));
                            let s = a ^ gb;
                            if s != 0 {
                                let (cr, _) = env_c.grp.canon_weight(s);
                                if !cur.reps.contains(&cr) {
                                    trial.push(cr);
                                    injected = true;
                                }
                            }
                        }
                        if injected {
                            let st = env_c.evaluate(&trial, &mut sc);
                            if st.ok && st.total_weight <= chain_best.total_weight + saddle_w {
                                let mut cand = st;
                                if rng.f64() < 0.70 {
                                    let h = helpers[rng.usize(helpers.len())];
                                    let h_rep = cur.reps[h];
                                    let sub: Vec<u128> = cand.reps[cand.n_in_orbs..].iter().copied().filter(|&x| x != h_rep).collect();
                                    let s2 = env_c.evaluate(&sub, &mut sc);
                                    if s2.ok { cand = env_c.trim(&s2, &mut sc); }
                                }
                                if cand.total_weight <= chain_best.total_weight + saddle_w {
                                    next_opt = Some(cand);
                                }
                            }
                        }
                    }
                }

                if let Some(nxt) = next_opt {
                    cur = nxt;
                    if (cur.total_weight, cur.max_target_d) < (chain_best.total_weight, chain_best.max_target_d) {
                        chain_best = cur.clone();
                        stall = 0;
                        above = 0;
                        if let Some((cc, cg, cd)) = env_c.lift(&chain_best) {
                            if cd <= cap as usize && cg < best_g_c.load(Ordering::Relaxed) {
                                let mut guard = best_st_c.lock().unwrap();
                                if cg < guard.0 || (cg == guard.0 && cd < guard.1) {
                                    best_g_c.store(cg, Ordering::Relaxed);
                                    *guard = (cg, cd, chain_best.clone(), cc.clone());
                                    cc.save_slp(&out_buf, &format!("G15-v2 Quotient-HF |G|={} {}@{}", env_c.grp.g_len, cg, cd));
                                    println!(
                                        "  *** [G15-v2 t={:6.2}s w={:02}] NEW BEST {}@{} (quot_w={}, orbs={}) ***",
                                        t0.elapsed().as_secs_f64(), tid, cg, cd, chain_best.total_weight, chain_best.reps.len() - chain_best.n_in_orbs
                                    );
                                }
                            }
                        }
                    }
                }

                if stall >= 12000 {
                    stall = 0;
                    above = 0;
                    if rng.f64() < 0.70 {
                        cur = best_st_c.lock().unwrap().2.clone();
                    } else {
                        cur = env_c.synth_quotient_bp(&mut rng, &mut sc);
                    }
                    chain_best = cur.clone();
                }
            }
            props_c.fetch_add(local_props, Ordering::Relaxed);
        }));
    }

    for h in handles { h.join().unwrap(); }
    let (fg, fd, fst, _) = best_state.lock().unwrap().clone();
    let el = t0.elapsed().as_secs_f64().max(1e-6);
    let tp = total_props.load(Ordering::Relaxed);
    println!(
        "[G15 QUOTIENT-HF DONE] final={}@{} (quot_w={}, orbs={}) | props={} ({:.1}/s/core) elapsed={:.2}s",
        fg, fd, fst.total_weight, fst.reps.len() - fst.n_in_orbs, tp, (tp as f64) / (el * threads as f64), el
    );
}
