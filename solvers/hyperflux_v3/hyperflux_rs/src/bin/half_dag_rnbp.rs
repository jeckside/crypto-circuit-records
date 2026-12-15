//! G21: Pure-Rust Half-DAG Prefix-Freeze / Tail-Cancellation Rebuild (`half_dag_rnbp.rs`).
//!
//! A genuinely new global g-XOR & d-XOR large-neighborhood algorithm bridging constructive
//! Boyar-Peralta full-cancellation synthesis and exact Tellegen duality:
//!   1) Loads a mature world-record circuit C (and its G1 Exact Rectangular Tellegen Dual C^T!).
//!   2) Freezes a downward-closed prefix P of 50%-88% of C (or C^T!) via 3 ruin geometries:
//!        - Mode A: Layer-depth cut (freeze top layers <= d_cut, rebuild entire bottom half!)
//!        - Mode B: Topological prefix cut (freeze first K gates, rebuild entire tail!)
//!        - Mode C: Output-subset ruin (freeze cone of 65%-90% outputs, delete 10%-35% outputs'
//!                  exclusive gates, rebuild ONLY the ruined outputs over the huge live basis!)
//!   3) Initializes exact distances & cancellation witnesses against the ENTIRE augmented basis
//!      B_keep (including O(1) `in_base` & `pair_set` membership + greedy multi-wire cancellation!),
//!      and rebuilds all missing targets with True Full-Cancellation RNBP/A2!
//!   4) For C^T trials, transposes back via G1 Exact Rectangular Tellegen -> effectively re-synthesizes
//!      the TOP half of C with full cancellation!
//!   5) Dumps strict improvements AND top diverse near-record basins for HyperFlux v16b + G11-v2!

use std::collections::HashMap;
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
    fn shuffle<T>(&mut self, s: &mut [T]) {
        for i in (1..s.len()).rev() {
            let j = self.usize(i + 1);
            s.swap(i, j);
        }
    }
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
}

#[derive(Clone)]
struct Circuit {
    n_in: usize,
    gates: Vec<(u16, u16)>,
    outputs: Vec<u16>,
    depth: usize,
}

impl Circuit {
    fn load_slp(path: &Path, mat: &Matrix128) -> Self {
        let text = fs::read_to_string(path).expect("read seed slp");
        let n_in = mat.cols;
        let mut wid: HashMap<String, u16> = HashMap::new();
        for i in 0..n_in { wid.insert(format!("x{}", i), i as u16); }
        let mut gates: Vec<(u16, u16)> = Vec::new();
        let mut outs: Vec<u16> = Vec::new();
        if text.contains("begin SLP") {
            let mut in_slp = false;
            let mut out_names: Vec<String> = Vec::new();
            let expand_range_tokens = |rest: &str| -> Vec<String> {
                let norm = rest.replace(" .. ", "..").replace("..", " .. ").replace(':', " .. ");
                let toks: Vec<&str> = norm.split_whitespace().collect();
                let mut res = Vec::new();
                let mut i = 0usize;
                while i < toks.len() {
                    if i + 2 < toks.len() && toks[i + 1] == ".." {
                        let a = toks[i].replace(['[', ']'], "");
                        let b = toks[i + 2].replace(['[', ']'], "");
                        let pfx: String = a.chars().take_while(|c| !c.is_ascii_digit()).collect();
                        let s: usize = a[pfx.len()..].parse().unwrap();
                        let bd: String = b.chars().skip_while(|c| !c.is_ascii_digit()).collect();
                        let e: usize = bd.parse().unwrap();
                        for k in s..=e { res.push(format!("{}{}", pfx, k)); }
                        i += 3;
                    } else {
                        res.push(toks[i].replace(['[', ']'], ""));
                        i += 1;
                    }
                }
                res
            };
            for raw in text.lines() {
                let line = raw.split('%').next().unwrap_or("").trim();
                if line.is_empty() { continue; }
                if let Some(rest) = line.strip_prefix("Inputs:") {
                    let names = expand_range_tokens(rest);
                    wid.clear();
                    for (i, nm) in names.iter().enumerate() { wid.insert(nm.clone(), i as u16); }
                } else if let Some(rest) = line.strip_prefix("Outputs:") {
                    out_names.extend(expand_range_tokens(rest));
                } else if line == "begin SLP" { in_slp = true; }
                else if line == "end SLP" { in_slp = false; }
                else if in_slp {
                    let toks: Vec<&str> = line.split_whitespace().collect();
                    if toks.len() == 4 && toks[0].eq_ignore_ascii_case("XOR") {
                        let a = wid[toks[2]]; let b = wid[toks[3]];
                        let id = (n_in + gates.len()) as u16;
                        gates.push(if a < b { (a, b) } else { (b, a) });
                        wid.insert(toks[1].to_string(), id);
                    } else if toks.len() == 3 && (toks[0].eq_ignore_ascii_case("COPY") || toks[0].eq_ignore_ascii_case("BUF")) {
                        let a = wid[toks[2]];
                        wid.insert(toks[1].to_string(), a);
                    }
                }
            }
            if out_names.is_empty() {
                for i in 0..mat.rows { out_names.push(format!("y{}", i)); }
            }
            for nm in out_names { outs.push(wid[&nm]); }
        } else {
            for raw in text.lines() {
                let line = raw.split('#').next().unwrap_or("").trim();
                if line.is_empty() || line.starts_with("INPUTS") { continue; }
                if let Some(rest) = line.strip_prefix("OUTPUTS") {
                    for tok in rest.split_whitespace() { outs.push(wid[tok]); }
                    continue;
                }
                if let Some((lhs, rhs)) = line.split_once('=') {
                    let lhs = lhs.trim(); let rhs = rhs.trim();
                    let id = if let Some((sa, sb)) = rhs.split_once('^')
                        .or_else(|| rhs.split_once('+'))
                        .or_else(|| rhs.split_once(" XOR "))
                    {
                        let a = wid[sa.trim()]; let b = wid[sb.trim()];
                        let nid = (n_in + gates.len()) as u16;
                        gates.push(if a < b { (a, b) } else { (b, a) });
                        nid
                    } else { wid[rhs] };
                    wid.insert(lhs.to_string(), id);
                }
            }
            if outs.is_empty() {
                for i in 0..mat.rows {
                    let k1 = format!("y{}", i);
                    let k2 = format!("y[{}]", i);
                    if let Some(&w) = wid.get(&k1).or_else(|| wid.get(&k2)) {
                        outs.push(w);
                    }
                }
            }
        }
        Self::compact_and_verify(n_in, mat, &gates, &outs).expect("seed circuit failed verify")
    }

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

    fn eval_vals_depths(&self) -> (Vec<u128>, Vec<usize>) {
        let mut vals = vec![0u128; self.n_in + self.gates.len()];
        let mut deps = vec![0usize; self.n_in + self.gates.len()];
        for i in 0..self.n_in { vals[i] = 1u128 << i; }
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            let w = self.n_in + gi;
            vals[w] = vals[a as usize] ^ vals[b as usize];
            deps[w] = deps[a as usize].max(deps[b as usize]) + 1;
        }
        (vals, deps)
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
    if cur_d == 2 { return if in_base.contains(x) { 1 } else { 2 }; }
    if cur_d == 3 {
        if in_base.contains(x) { return 1; }
        if pair_set.contains(x) { return 2; }
        return 3;
    }
    let ulen = used.len();
    let mut best_d = cur_d;
    let d_raw = x.count_ones() as usize;
    if d_raw < best_d { best_d = d_raw; }
    let d_add = ulen + ((rem ^ s).count_ones() as usize);
    if d_add < best_d { best_d = d_add; }
    for &g in used {
        let nr = rem ^ base[g as usize] ^ s;
        let d_rep = ulen + (nr.count_ones() as usize) - 1;
        if d_rep < best_d { best_d = d_rep; }
    }
    if ulen >= 2 {
        let lim = ulen.min(8);
        for a in 0..lim {
            let r1 = rem ^ base[used[a] as usize] ^ s;
            for b in (a + 1)..lim {
                let nr = r1 ^ base[used[b] as usize];
                let d_fuse = ulen - 1 + (nr.count_ones() as usize) - 1;
                if d_fuse < best_d { best_d = d_fuse; }
            }
        }
    }
    best_d
}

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
) {
    if *cur_d == 0 { return; }
    if ti == s {
        *cur_d = 0; used.clear(); used.push(nid); *rem = 0; return;
    }
    let x = ti ^ s;
    if in_base.contains(x) {
        if let Some(p) = base.iter().position(|&b| b == x) {
            if 1 < *cur_d {
                *cur_d = 1; used.clear(); used.push(nid); used.push(p as u16); *rem = 0; return;
            }
        }
    }
    if *cur_d == 3 && pair_set.contains(x) {
        *cur_d = 2;
        for a in 0..base.len() {
            let need = x ^ base[a];
            if in_base.contains(need) {
                if let Some(b) = base.iter().position(|&v| v == need) {
                    used.clear(); used.push(nid); used.push(a as u16); used.push(b as u16); *rem = 0; return;
                }
            }
        }
        return;
    }
    let ulen = used.len();
    let mut best_d = *cur_d;
    let mut mode: (u8, usize, usize, u128) = (0, 0, 0, *rem);
    let d_raw = x.count_ones() as usize;
    if d_raw < best_d { best_d = d_raw; mode = (1, 0, 0, x); }
    let nr_add = *rem ^ s;
    let d_add = ulen + (nr_add.count_ones() as usize);
    if d_add < best_d { best_d = d_add; mode = (2, 0, 0, nr_add); }
    for (idx, &g) in used.iter().enumerate() {
        let nr = *rem ^ base[g as usize] ^ s;
        let d_rep = ulen + (nr.count_ones() as usize) - 1;
        if d_rep < best_d { best_d = d_rep; mode = (3, idx, 0, nr); }
    }
    if ulen >= 2 {
        let lim = ulen.min(8);
        for a in 0..lim {
            let r1 = *rem ^ base[used[a] as usize] ^ s;
            for b in (a + 1)..lim {
                let nr = r1 ^ base[used[b] as usize];
                let d_fuse = ulen - 1 + (nr.count_ones() as usize) - 1;
                if d_fuse < best_d { best_d = d_fuse; mode = (4, a, b, nr); }
            }
        }
    }
    if mode.0 == 0 { return; }
    *cur_d = best_d;
    *rem = mode.3;
    match mode.0 {
        1 => { used.clear(); used.push(nid); }
        2 => { used.push(nid); }
        3 => { used[mode.1] = nid; }
        4 => { used.remove(mode.2); used[mode.1] = nid; }
        _ => {}
    }
}

/// Core G21 Half-DAG Prefix-Freeze + Full-Cancellation Tail Rebuild!
fn half_dag_rebuild(
    mat: &Matrix128,
    seed: &Circuit,
    cap: usize,
    max_total_gates: usize,
    mode: u8,
    rng: &mut Rng,
) -> Option<Circuit> {
    let n = mat.cols;
    let m = mat.rows;
    let ng = seed.gates.len();
    let (_, seed_deps) = seed.eval_vals_depths();

    // 1. Build a downward-closed subset `keep[0..ng]` of seed gates using 3 ruin geometries!
    let mut keep = vec![false; ng];
    match mode {
        0 => {
            // Mode A: Layer-depth cut! Keep all gates at depth <= d_cut + partial layer d_cut+1
            let max_d = seed.depth.max(2);
            let d_cut = 1 + rng.usize((max_d - 1).max(1));
            let frac_next = 20 + rng.usize(60); // 20%..80% of next layer
            for gi in 0..ng {
                let d = seed_deps[n + gi];
                if d <= d_cut || (d == d_cut + 1 && rng.usize(100) < frac_next) {
                    keep[gi] = true;
                }
            }
        }
        1 => {
            // Mode B: Topological prefix (keep 55%..88% of gates in topological order!)
            let pct = 55 + rng.usize(34);
            let k = (ng * pct / 100).max(1).min(ng.saturating_sub(4));
            for gi in 0..k { keep[gi] = true; }
        }
        _ => {
            // Mode C: Output-subset ruin! Keep cones of 65%..90% of outputs, delete exclusive tail of remaining 10%..35%!
            let mut out_ids: Vec<usize> = (0..m).collect();
            rng.shuffle(&mut out_ids);
            let ruin_k = (m * (10 + rng.usize(26)) / 100).max(2).min(m - 1);
            let mut live_w = vec![false; n + ng];
            for &oi in &out_ids[ruin_k..] {
                live_w[seed.outputs[oi] as usize] = true;
            }
            for gi in (0..ng).rev() {
                if live_w[n + gi] {
                    keep[gi] = true;
                    let (a, b) = seed.gates[gi];
                    live_w[a as usize] = true;
                    live_w[b as usize] = true;
                }
            }
        }
    }
    // Enforce downward closure (safety)
    for gi in (0..ng).rev() {
        if keep[gi] {
            let (a, b) = seed.gates[gi];
            if (a as usize) >= n { keep[a as usize - n] = true; }
            if (b as usize) >= n { keep[b as usize - n] = true; }
        }
    }

    // 2. Initialize augmented basis `base` from inputs + all kept prefix gates!
    let mut base: Vec<u128> = (0..n).map(|i| 1u128 << i).collect();
    let mut b_depth: Vec<usize> = vec![0; n];
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(max_total_gates + 32);
    let mut remap = vec![u16::MAX; n + ng];
    for i in 0..n { remap[i] = i as u16; }

    for gi in 0..ng {
        if keep[gi] {
            let (a, b) = seed.gates[gi];
            let na = remap[a as usize];
            let nb = remap[b as usize];
            let nid = base.len() as u16;
            let s = base[na as usize] ^ base[nb as usize];
            let nd = b_depth[na as usize].max(b_depth[nb as usize]) + 1;
            remap[n + gi] = nid;
            gates.push(if na < nb { (na, nb) } else { (nb, na) });
            base.push(s);
            b_depth.push(nd);
        }
    }
    if gates.len() >= max_total_gates { return None; }

    let blen0 = base.len();
    let mut in_base = FlatSet128::new(blen0 * 2 + 256);
    let mut pair_set = FlatSet128::new((blen0 * blen0 / 2).max(16384));
    let mut val_to_idx: HashMap<u128, u16> = HashMap::with_capacity(blen0 * 2);
    for (idx, &v) in base.iter().enumerate() {
        in_base.insert(v);
        val_to_idx.entry(v).or_insert(idx as u16);
    }
    for i in 0..blen0 {
        for j in (i + 1)..blen0 {
            pair_set.insert(base[i] ^ base[j]);
        }
    }

    // 3. Initialize EXACT distances & greedy multi-wire cancellation witnesses for EVERY target row!
    let mut dist = vec![0usize; m];
    let mut used: Vec<Vec<u16>> = vec![Vec::new(); m];
    let mut rem = vec![0u128; m];
    let mut solved_wire: Vec<Option<u16>> = vec![None; m];

    for i in 0..m {
        let ti = mat.row_masks[i];
        if ti == 0 { continue; }
        if let Some(&idx) = val_to_idx.get(&ti) {
            dist[i] = 0;
            solved_wire[i] = Some(idx);
            continue;
        }
        if pair_set.contains(ti) {
            // Exact dist == 1! Find witness (a, b)!
            dist[i] = 1;
            for a in 0..blen0 {
                let need = ti ^ base[a];
                if let Some(&b) = val_to_idx.get(&need) {
                    used[i].push(a as u16);
                    used[i].push(b);
                    rem[i] = 0;
                    break;
                }
            }
            continue;
        }
        // Check exact dist == 2 (exists b in base: ti ^ b in pair_set) AND greedy basis cancellation!
        let mut cur_r = ti;
        let mut cur_u: Vec<u16> = Vec::new();
        // Greedy multi-wire cancellation against augmented basis `base[n..]`
        loop {
            let cw = cur_r.count_ones() as i32;
            let mut best_gain = 1i32; // must save >= 1 gate (new_w <= cw - 2)
            let mut best_k = usize::MAX;
            for k in n..blen0 {
                let nw = (cur_r ^ base[k]).count_ones() as i32;
                let g = cw - nw - 1;
                if g >= best_gain {
                    best_gain = g;
                    best_k = k;
                }
            }
            if best_k == usize::MAX { break; }
            cur_r ^= base[best_k];
            cur_u.push(best_k as u16);
            if cur_r == 0 || cur_u.len() >= 10 { break; }
        }
        let d_greedy = if cur_r == 0 { cur_u.len().saturating_sub(1) } else { cur_u.len() + (cur_r.count_ones() as usize) - 1 };
        // Also check exact dist == 2 via `pair_set`!
        let mut found_d2 = false;
        if d_greedy > 2 {
            for a in 0..blen0 {
                let x = ti ^ base[a];
                if pair_set.contains(x) {
                    for b in (a + 1)..blen0 {
                        let need = x ^ base[b];
                        if let Some(&c) = val_to_idx.get(&need) {
                            dist[i] = 2;
                            used[i].clear();
                            used[i].push(a as u16);
                            used[i].push(b as u16);
                            used[i].push(c);
                            rem[i] = 0;
                            found_d2 = true;
                            break;
                        }
                    }
                    if found_d2 { break; }
                }
            }
        }
        if !found_d2 {
            dist[i] = d_greedy;
            used[i] = cur_u;
            rem[i] = cur_r;
        }
    }

    let top_k = 1 + rng.usize(3);
    let norm_mode = (rng.usize(3)) as u8;

    // 4. Full-Cancellation RNBP/A2 Tail Rebuild loop (strictly capped at `max_total_gates`)!
    let mut active_t: Vec<usize> = Vec::with_capacity(m);
    let mut cand_uv: Vec<(usize, usize)> = Vec::with_capacity(4096);
    let mut best_pairs: Vec<(i64, usize, usize)> = Vec::with_capacity(32);

    while dist.iter().any(|&d| d > 0) {
        if gates.len() >= max_total_gates { return None; }

        // Free target solve (`dist[i] == 1`)!
        let mut free_op: Option<(usize, usize)> = None;
        for i in 0..m {
            if dist[i] == 1 {
                let ti = mat.row_masks[i];
                let mut best_d = usize::MAX;
                for u in 0..base.len() {
                    if b_depth[u] >= cap { continue; }
                    let need = ti ^ base[u];
                    if let Some(&v) = val_to_idx.get(&need) {
                        let d = b_depth[u].max(b_depth[v as usize]) + 1;
                        if d <= cap && d < best_d {
                            best_d = d;
                            free_op = Some((u, v as usize));
                        }
                    }
                }
                if free_op.is_some() { break; }
            }
        }

        let (cu, cv) = if let Some(fo) = free_op {
            fo
        } else {
            active_t.clear();
            for i in 0..m { if dist[i] > 0 { active_t.push(i); } }
            let blen = base.len();
            cand_uv.clear();
            let mut seen_s = FlatSet128::new(4096);

            // Collect pairs from active target supports + 900 random pairs biased toward recent/augmented basis!
            let mut terms: Vec<usize> = Vec::with_capacity(32);
            for &i in &active_t {
                terms.clear();
                for &g in &used[i] { terms.push(g as usize); }
                let mut x = rem[i];
                while x != 0 { terms.push(x.trailing_zeros() as usize); x &= x - 1; }
                for a in 0..terms.len() {
                    let u = terms[a];
                    if b_depth[u] + 1 >= cap { continue; }
                    for b in (a + 1)..terms.len() {
                        let v = terms[b];
                        if b_depth[v] + 1 >= cap { continue; }
                        let s = base[u] ^ base[v];
                        if s != 0 && !in_base.contains(s) && seen_s.insert(s) {
                            cand_uv.push((u, v));
                        }
                    }
                }
            }
            for _ in 0..900 {
                let u = rng.usize(blen);
                let v = rng.usize(blen);
                if u == v || b_depth[u].max(b_depth[v]) + 1 >= cap { continue; }
                let s = base[u] ^ base[v];
                if s != 0 && !in_base.contains(s) && seen_s.insert(s) {
                    cand_uv.push((u, v));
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
                        if ndi == 1 { close_b += 50; }
                        else if ndi == 2 { close_b += 10; }
                    }
                    norm_sq += (ndi as i64) * (ndi as i64);
                }
                if delta == 0 { continue; }
                let sc = match norm_mode {
                    0 => delta * 10_000_000 + norm_sq * 10 - (nd as i64) * 5,
                    1 => delta * 10_000_000 + close_b * 10_000 + norm_sq * 10 - (nd as i64) * 5,
                    _ => delta * 10_000_000 - norm_sq * 10 - (nd as i64) * 5,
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
                let ti = *active_t.iter().max_by_key(|&&i| dist[i]).unwrap();
                let mut terms: Vec<usize> = used[ti].iter().map(|&g| g as usize).collect();
                let mut x = rem[ti];
                while x != 0 { terms.push(x.trailing_zeros() as usize); x &= x - 1; }
                terms.sort_unstable_by_key(|&w| b_depth[w]);
                if terms.len() < 2 { return None; }
                if b_depth[terms[0]].max(b_depth[terms[1]]) + 1 > cap { return None; }
                (terms[0], terms[1])
            } else {
                best_pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                let top_delta = best_pairs[0].0 / 10_000_000;
                let k = best_pairs.len().min(top_k.max(1));
                let valid_k = (0..k).take_while(|&idx| best_pairs[idx].0 / 10_000_000 >= top_delta).count().max(1);
                let pick = best_pairs[rng.usize(valid_k)];
                (pick.1, pick.2)
            }
        };

        // Commit `(cu, cv)`
        let s = base[cu] ^ base[cv];
        let nid = base.len() as u16;
        let nd = b_depth[cu].max(b_depth[cv]) + 1;
        gates.push(if cu < cv { (cu as u16, cv as u16) } else { (cv as u16, cu as u16) });
        for &b in &base { pair_set.insert(s ^ b); }
        base.push(s);
        b_depth.push(nd);
        in_base.insert(s);
        val_to_idx.entry(s).or_insert(nid);

        for i in 0..m {
            if dist[i] == 0 { continue; }
            if mat.row_masks[i] == s {
                dist[i] = 0; solved_wire[i] = Some(nid); used[i].clear(); used[i].push(nid); rem[i] = 0;
            } else {
                apply_target_cancel(mat.row_masks[i], &mut dist[i], &mut used[i], &mut rem[i], nid, s, &base, &in_base, &pair_set);
                if dist[i] == 0 { solved_wire[i] = Some(nid); }
            }
        }
    }

    let outs: Vec<u16> = solved_wire.iter().map(|o| o.unwrap_or(0)).collect();
    let cc = Circuit::compact_and_verify(n, mat, &gates, &outs)?;
    if cc.depth > cap { return None; }
    Some(cc)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 {
        eprintln!("Usage: half_dag_rnbp <mat.txt> <seed.slp> <out_dir> [--cap 16] [--trials 80] [--threads 4] [--slack 8] [--seed 42]");
        std::process::exit(1);
    }
    let mat_p = Path::new(&args[1]);
    let seed_p = Path::new(&args[2]);
    let out_dir = PathBuf::from(&args[3]);
    let mut cap = 16usize;
    let mut trials = 80usize;
    let mut threads = 4usize;
    let mut slack = 8usize;
    let mut seed_rng = 20261215u64;

    let mut i = 4;
    while i < args.len() {
        match args[i].as_str() {
            "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
            "--trials" => { trials = args[i + 1].parse().unwrap(); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
            "--slack" => { slack = args[i + 1].parse().unwrap(); i += 2; }
            "--seed" => { seed_rng = args[i + 1].parse().unwrap(); i += 2; }
            _ => { i += 1; }
        }
    }

    fs::create_dir_all(&out_dir).expect("mkdir out_dir");
    let mat = Arc::new(Matrix128::load(mat_p));
    let seed_c = Arc::new(Circuit::load_slp(seed_p, &mat));
    let mat_t = Arc::new(mat.transpose());
    let seed_dual = Arc::new(mat_t.as_ref().as_ref().and_then(|mt| seed_c.dualize(mt)));

    let start_g = seed_c.gates.len();
    let start_d = seed_c.depth;
    let t0 = Instant::now();
    let seed_masks: std::collections::HashSet<u128> = {
        let (sv, _) = seed_c.eval_vals_depths();
        sv[seed_c.n_in..].iter().copied().collect()
    };
    let seed_masks = Arc::new(seed_masks);

    let best: Arc<Mutex<(usize, usize, String, Circuit)>> = Arc::new(Mutex::new((start_g, start_d, "seed".to_string(), (*seed_c).clone())));
    // (gates, depth, symdiff_vs_seed, sig_hash, tag, circuit)
    let pool: Arc<Mutex<Vec<(usize, usize, usize, u64, String, Circuit)>>> = Arc::new(Mutex::new(Vec::new()));
    let next_job = Arc::new(AtomicUsize::new(0));
    let feas_cnt = Arc::new(AtomicUsize::new(0));

    let mut handles = Vec::new();
    for tid in 0..threads {
        let mat_c = Arc::clone(&mat);
        let sc_c = Arc::clone(&seed_c);
        let mt_c = Arc::clone(&mat_t);
        let sd_c = Arc::clone(&seed_dual);
        let sm_c = Arc::clone(&seed_masks);
        let best_c = Arc::clone(&best);
        let pool_c = Arc::clone(&pool);
        let job_c = Arc::clone(&next_job);
        let feas_c = Arc::clone(&feas_cnt);
        handles.push(thread::spawn(move || {
            loop {
                let job = job_c.fetch_add(1, Ordering::Relaxed);
                if job >= trials { break; }
                let mut rng = Rng::new(seed_rng ^ ((job as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)) ^ (tid as u64));
                let mode = (job % 3) as u8;
                let use_dual = sd_c.is_some() && (job / 3) % 2 == 1;
                let cur_best_g = best_c.lock().unwrap().0;

                let (tag, res_opt) = if use_dual {
                    let mt = mt_c.as_ref().as_ref().unwrap();
                    let sd = sd_c.as_ref().as_ref().unwrap();
                    let max_dg = sd.gates.len() + slack + 8;
                    let d_cap = cap.max(sd.depth + 2);
                    let r = half_dag_rebuild(mt, sd, d_cap, max_dg, mode, &mut rng)
                        .and_then(|dc| dc.dualize(&mat_c));
                    (format!("dual_m{}", mode), r)
                } else {
                    let max_pg = cur_best_g + slack + 8;
                    let r = half_dag_rebuild(&mat_c, &sc_c, cap, max_pg, mode, &mut rng);
                    (format!("primal_m{}", mode), r)
                };

                if let Some(cc) = res_opt {
                    if cc.depth <= cap && cc.gates.len() <= cur_best_g + slack {
                        feas_c.fetch_add(1, Ordering::Relaxed);
                        let g = cc.gates.len();
                        let d = cc.depth;
                        {
                            let mut guard = best_c.lock().unwrap();
                            if (g, d) < (guard.0, guard.1) {
                                *guard = (g, d, tag.clone(), cc.clone());
                                println!("  *** [G21 HALF-DAG WIN!!] {}@{} ({}) ***", g, d, tag);
                            }
                        }
                        let (cv, _) = cc.eval_vals_depths();
                        let mut novel = 0usize;
                        let mut sig = 0u64;
                        for &m in &cv[cc.n_in..] {
                            let h = ((m as u64) ^ ((m >> 64) as u64)).wrapping_mul(0x9E3779B97F4A7C15);
                            sig ^= h ^ (h >> 29);
                            if !sm_c.contains(&m) {
                                novel += 1;
                            }
                        }
                        if novel >= 6 {
                            let mut pl = pool_c.lock().unwrap();
                            if !pl.iter().any(|x| x.3 == sig) {
                                pl.push((g, d, novel, sig, tag, cc));
                                if pl.len() > 64 {
                                    pl.sort_by_key(|x| (x.0, std::cmp::Reverse(x.2), x.1));
                                    pl.truncate(24);
                                }
                            }
                        }
                    }
                }
            }
        }));
    }

    for h in handles { h.join().unwrap(); }
    let elapsed = t0.elapsed().as_secs_f64();
    let (bg, bd, btag, bcc) = best.lock().unwrap().clone();
    bcc.save_slp(&out_dir.join("best.slp"), &format!("G21 half_dag {} {}@{}", btag, bg, bd));
    let mut pl = pool.lock().unwrap().clone();
    // Save top-6 tightest diverse basins + top-4 most-novel basins!
    pl.sort_by_key(|x| (x.0, std::cmp::Reverse(x.2), x.1));
    let mut saved_sigs = std::collections::HashSet::new();
    let mut out_idx = 0usize;
    for &(g, d, nov, sig, ref tg, ref cc) in pl.iter().take(8) {
        if saved_sigs.insert(sig) {
            cc.save_slp(&out_dir.join(format!("basin_{:02}_{}_g{}_d{}_nov{}.slp", out_idx, tg, g, d, nov)), &format!("G21 {} {}@{} nov={}", tg, g, d, nov));
            out_idx += 1;
        }
    }
    pl.sort_by_key(|x| (std::cmp::Reverse(x.2), x.0, x.1));
    for &(g, d, nov, sig, ref tg, ref cc) in pl.iter().take(6) {
        if saved_sigs.insert(sig) {
            cc.save_slp(&out_dir.join(format!("basin_{:02}_{}_g{}_d{}_nov{}.slp", out_idx, tg, g, d, nov)), &format!("G21 {} {}@{} nov={}", tg, g, d, nov));
            out_idx += 1;
        }
    }
    println!(
        "[G21-v2 HALF-DAG DONE] start={}@{} -> best={}@{} ({}) | feas={}/{} diverse_saved={} elapsed={:.2}s",
        start_g, start_d, bg, bd, btag, feas_cnt.load(Ordering::Relaxed), trials, out_idx, elapsed
    );
}
