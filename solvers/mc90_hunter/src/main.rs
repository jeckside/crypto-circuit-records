use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

// Exact calibrated Liberty XOR2 constants from Joe's hardware/research/features.py (ORFS commit 90b19ec4)
const NG_CIN: f64 = 2.3217985;
const NG_T0: f64 = 0.02727281770752861;
const NG_K: f64 = 0.003620647129753317;
const NG_COUT: f64 = 3.898;

const SK_CIN: f64 = 4.358;
const SK_T0: f64 = 0.08125299278836655;
const SK_K: f64 = 0.009514891727751454;
const SK_COUT: f64 = 5.0;

const N_IN: usize = 32;
const TARGET_G: usize = 90;
const TARGET_D: u8 = 4;

#[derive(Clone, Copy)]
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed ^ 0x9E3779B97F4A7C15)
    }
    #[inline]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline]
    fn usize(&mut self, n: usize) -> usize {
        (self.next_u64() as usize) % n
    }
    #[inline]
    fn f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

#[derive(Clone, Copy, Debug)]
struct Gate {
    a: u16,
    b: u16,
    mask: u32,
}

#[derive(Clone, Debug)]
struct Circuit {
    gates: Vec<Gate>,      // wire id = 32 + idx
    outs: [u16; N_IN],     // wire id for y0..y31
}

#[derive(Clone, Copy, Debug)]
struct Eval {
    sta_ng: f64,
    sta_sk: f64,
    max_cp_fo: u16,
    max_cp_path_fo_sum: u16,
    sum_cp_fo: u32,
    off_cp_max_fo: u16,
    off_cp_ge4_cnt: u16,
    off_cp_ge5_cnt: u16,
    off_cp_fo_sumsq: u32,
    cp_in_max_fo: u16,
    fo_max: u16,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    High,
    Low,
}

fn load_matrix_joe(path: &Path) -> [u32; N_IN] {
    let txt = fs::read_to_string(path).expect("read matrix");
    let mut toks = Vec::new();
    for line in txt.lines() {
        let s = line.split('#').next().unwrap().split('%').next().unwrap();
        for t in s.split_whitespace() {
            toks.push(t.parse::<u32>().unwrap());
        }
    }
    let (r, c, off) = if toks.len() == 3 + N_IN * N_IN {
        (toks[1] as usize, toks[2] as usize, 3)
    } else if toks.len() == 2 + N_IN * N_IN {
        (toks[0] as usize, toks[1] as usize, 2)
    } else {
        panic!("unexpected matrix token count {}", toks.len());
    };
    assert_eq!((r, c), (N_IN, N_IN));
    let mut rows = [0u32; N_IN];
    for i in 0..N_IN {
        let mut m = 0u32;
        for j in 0..N_IN {
            if toks[off + i * N_IN + j] != 0 {
                m |= 1u32 << j;
            }
        }
        rows[i] = m;
    }
    rows
}

/// Fixed NCFF loader: matches outputs directly by computed 32-bit mask against target_rows[0..31],
/// so BOTH `y0..y31` files AND Joe's `candidates/`/`screen/` files (where outputs are named `t54`, `t81`, etc.) load cleanly!
fn load_ncff_circuit(path: &Path, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let txt = fs::read_to_string(path).ok()?;
    let mut name_to_id: HashMap<String, u16> = HashMap::new();
    let mut masks: Vec<u32> = Vec::with_capacity(140);
    let mut mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(200);
    for i in 0..N_IN {
        name_to_id.insert(format!("x{}", i), i as u16);
        let m = 1u32 << i;
        masks.push(m);
        mask_to_id.insert(m, i as u16);
    }
    let mut gates: Vec<Gate> = Vec::new();

    for raw in txt.lines() {
        let line = raw.split('%').next().unwrap().split('#').next().unwrap().trim();
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() == 4 && parts[0] == "XOR" {
            let out_s = parts[1];
            let a = *name_to_id.get(parts[2])?;
            let b = *name_to_id.get(parts[3])?;
            let mask = masks[a as usize] ^ masks[b as usize];
            let id = (N_IN + gates.len()) as u16;
            gates.push(Gate { a, b, mask });
            masks.push(mask);
            name_to_id.insert(out_s.to_string(), id);
            mask_to_id.entry(mask).or_insert(id);
        }
    }
    let mut outs = [0u16; N_IN];
    for i in 0..N_IN {
        let id = *mask_to_id.get(&target_rows[i])?;
        outs[i] = id;
    }
    Some(Circuit { gates, outs })
}

fn load_slp_circuit(path: &Path, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let txt = fs::read_to_string(path).ok()?;
    let mut name_to_id: HashMap<String, u16> = HashMap::new();
    let mut masks: Vec<u32> = Vec::with_capacity(140);
    let mut mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(200);
    for i in 0..N_IN {
        name_to_id.insert(format!("x{}", i), i as u16);
        let m = 1u32 << i;
        masks.push(m);
        mask_to_id.insert(m, i as u16);
    }
    let mut gates: Vec<Gate> = Vec::new();
    for raw in txt.lines() {
        let line = raw.split('#').next().unwrap().trim();
        if line.is_empty() || !line.contains('^') {
            continue;
        }
        let mut eq_parts = line.splitn(2, '=');
        let lhs = eq_parts.next()?.trim();
        let rhs = eq_parts.next()?.trim();
        let mut xor_parts = rhs.splitn(2, '^');
        let a_s = xor_parts.next()?.trim();
        let b_s = xor_parts.next()?.trim();
        let a = *name_to_id.get(a_s)?;
        let b = *name_to_id.get(b_s)?;
        let mask = masks[a as usize] ^ masks[b as usize];
        let id = (N_IN + gates.len()) as u16;
        gates.push(Gate { a, b, mask });
        masks.push(mask);
        name_to_id.insert(lhs.to_string(), id);
        mask_to_id.entry(mask).or_insert(id);
    }
    let mut outs = [0u16; N_IN];
    for i in 0..N_IN {
        let id = *mask_to_id.get(&target_rows[i])?;
        outs[i] = id;
    }
    Some(Circuit { gates, outs })
}

fn evaluate(c: &Circuit, target_rows: &[u32; N_IN], require_g90: bool) -> Option<Eval> {
    let g_len = c.gates.len();
    if require_g90 && g_len != TARGET_G {
        return None;
    }
    let total = N_IN + g_len;
    let mut masks = [0u32; 160];
    let mut depth = [0u8; 160];
    let mut users = [0u16; 160];
    let mut out_cnt = [0u16; 160];

    for i in 0..N_IN {
        masks[i] = 1u32 << i;
    }

    let mut seen_masks = HashSet::with_capacity(g_len * 2);
    for (gi, g) in c.gates.iter().enumerate() {
        let id = N_IN + gi;
        let a = g.a as usize;
        let b = g.b as usize;
        if a >= id || b >= id || a == b {
            return None;
        }
        let m = masks[a] ^ masks[b];
        if m == 0 || m.count_ones() == 1 || !seen_masks.insert(m) {
            return None;
        }
        masks[id] = m;
        let d = 1 + depth[a].max(depth[b]);
        if d > TARGET_D {
            return None;
        }
        depth[id] = d;
        users[a] += 1;
        users[b] += 1;
    }

    let mut max_d = 0u8;
    for i in 0..N_IN {
        let o = c.outs[i] as usize;
        if o >= total || masks[o] != target_rows[i] {
            return None;
        }
        out_cnt[o] += 1;
        if depth[o] > max_d {
            max_d = depth[o];
        }
    }
    if max_d != TARGET_D {
        return None;
    }

    // Zero dead gates
    let mut live = [false; 160];
    for &o in &c.outs {
        live[o as usize] = true;
    }
    for gi in (0..g_len).rev() {
        let id = N_IN + gi;
        if !live[id] {
            return None;
        }
        live[c.gates[gi].a as usize] = true;
        live[c.gates[gi].b as usize] = true;
    }

    // ALAP levels
    let mut alap = [TARGET_D; 160];
    for gi in (0..g_len).rev() {
        let id = N_IN + gi;
        alap[id] = if out_cnt[id] > 0 { TARGET_D } else { 255u8 };
    }
    for gi in (0..g_len).rev() {
        let id = N_IN + gi;
        let a = c.gates[gi].a as usize;
        let b = c.gates[gi].b as usize;
        let req = alap[id].saturating_sub(1);
        if a >= N_IN && req < alap[a] {
            alap[a] = req;
        }
        if b >= N_IN && req < alap[b] {
            alap[b] = req;
        }
    }

    let mut arr_ng = [0.0f64; 160];
    let mut arr_sk = [0.0f64; 160];
    let mut max_path_fo = [0u16; 160];
    let mut fan = [0u16; 160];
    for i in 0..total {
        fan[i] = users[i] + out_cnt[i];
    }

    for (gi, g) in c.gates.iter().enumerate() {
        let id = N_IN + gi;
        let a = g.a as usize;
        let b = g.b as usize;
        let load_ng = NG_CIN * (users[id] as f64) + NG_COUT * (out_cnt[id] as f64);
        let load_sk = SK_CIN * (users[id] as f64) + SK_COUT * (out_cnt[id] as f64);
        arr_ng[id] = arr_ng[a].max(arr_ng[b]) + NG_T0 + NG_K * load_ng;
        arr_sk[id] = arr_sk[a].max(arr_sk[b]) + SK_T0 + SK_K * load_sk;

        let mut best_prev = 0u16;
        if depth[a] + 1 == depth[id] && max_path_fo[a] > best_prev {
            best_prev = max_path_fo[a];
        }
        if depth[b] + 1 == depth[id] && max_path_fo[b] > best_prev {
            best_prev = max_path_fo[b];
        }
        max_path_fo[id] = best_prev + fan[id];
    }

    let mut sta_ng = 0.0f64;
    let mut sta_sk = 0.0f64;
    let mut max_cp_path_fo_sum = 0u16;
    for &o in &c.outs {
        let oi = o as usize;
        if arr_ng[oi] > sta_ng {
            sta_ng = arr_ng[oi];
        }
        if arr_sk[oi] > sta_sk {
            sta_sk = arr_sk[oi];
        }
        if depth[oi] == TARGET_D && max_path_fo[oi] > max_cp_path_fo_sum {
            max_cp_path_fo_sum = max_path_fo[oi];
        }
    }

    let mut max_cp_fo = 0u16;
    let mut sum_cp_fo = 0u32;
    let mut off_cp_max_fo = 0u16;
    let mut off_cp_ge4_cnt = 0u16;
    let mut off_cp_ge5_cnt = 0u16;
    let mut off_cp_fo_sumsq = 0u32;
    let mut fo_max = 0u16;
    let mut cp_in_max_fo = 0u16;

    for gi in 0..g_len {
        let id = N_IN + gi;
        let f = fan[id];
        if f > fo_max {
            fo_max = f;
        }
        if alap[id] == depth[id] {
            if f > max_cp_fo {
                max_cp_fo = f;
            }
            sum_cp_fo += f as u32;
            if depth[id] == 1 {
                let fa = fan[c.gates[gi].a as usize];
                let fb = fan[c.gates[gi].b as usize];
                if fa > cp_in_max_fo { cp_in_max_fo = fa; }
                if fb > cp_in_max_fo { cp_in_max_fo = fb; }
            }
        } else {
            if f > off_cp_max_fo {
                off_cp_max_fo = f;
            }
            if f >= 4 {
                off_cp_ge4_cnt += 1;
            }
            if f >= 5 {
                off_cp_ge5_cnt += 1;
            }
            off_cp_fo_sumsq += (f as u32) * (f as u32);
        }
    }

    Some(Eval {
        sta_ng,
        sta_sk,
        max_cp_fo,
        max_cp_path_fo_sum,
        sum_cp_fo,
        off_cp_max_fo,
        off_cp_ge4_cnt,
        off_cp_ge5_cnt,
        off_cp_fo_sumsq,
        cp_in_max_fo,
        fo_max,
    })
}

/// Scalar objective (HIGHER IS ALWAYS BETTER).
/// Note: 1 gate-fanout step on Nangate45 = 0.008406 ns -> *100000 = 840.6 points!
/// Keep all secondary bonuses well below 840 so primary `sta_ng` strictly dominates!
#[inline]
fn score(e: &Eval, mode: Mode) -> f64 {
    match mode {
        Mode::High => {
            e.sta_ng * 100000.0
                + e.sta_sk * 100.0
                + (e.max_cp_fo as f64) * 4.0
                + (e.max_cp_path_fo_sum as f64) * 1.0
                + (e.sum_cp_fo as f64) * 0.002
                + (e.cp_in_max_fo as f64) * 0.2
        }
        Mode::Low => {
            // Primary: minimize sta_ng (840.6 pts per fanout step on CP) and sta_sk.
            // Secondary (strictly after sta_ng): minimize max_cp_fo & max_cp_path_fo_sum,
            // and strongly reward pushing high fanout >= 5..7 strictly OFF critical paths (slack >= 1)!
            -e.sta_ng * 100000.0
                - e.sta_sk * 100.0
                - (e.max_cp_fo as f64) * 35.0
                - (e.max_cp_path_fo_sum as f64) * 4.0
                - (e.cp_in_max_fo as f64) * 0.5
                + (e.off_cp_max_fo.min(9) as f64) * 35.0
                + (e.off_cp_ge5_cnt.min(10) as f64) * 12.0
                + (e.off_cp_ge4_cnt.min(15) as f64) * 3.0
                + (e.off_cp_fo_sumsq.min(600) as f64) * 0.03
        }
    }
}

fn toposort_circuit(gates_in: &[Gate], outs_in: &[u16; N_IN]) -> Option<Circuit> {
    let g_len = gates_in.len();
    let total = N_IN + g_len;
    let mut indeg = vec![0u8; g_len];
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); g_len];
    for (gi, g) in gates_in.iter().enumerate() {
        let a = g.a as usize;
        let b = g.b as usize;
        if a >= total || b >= total || a == b {
            return None;
        }
        if a >= N_IN {
            adj[a - N_IN].push(gi);
            indeg[gi] += 1;
        }
        if b >= N_IN {
            adj[b - N_IN].push(gi);
            indeg[gi] += 1;
        }
    }
    let mut q = Vec::with_capacity(g_len);
    for gi in 0..g_len {
        if indeg[gi] == 0 {
            q.push(gi);
        }
    }
    let mut order = Vec::with_capacity(g_len);
    let mut head = 0;
    while head < q.len() {
        let u = q[head];
        head += 1;
        order.push(u);
        for &v in &adj[u] {
            indeg[v] -= 1;
            if indeg[v] == 0 {
                q.push(v);
            }
        }
    }
    if order.len() != g_len {
        return None;
    }
    let mut old_to_new = vec![0u16; total];
    for i in 0..N_IN {
        old_to_new[i] = i as u16;
    }
    let mut new_gates = Vec::with_capacity(g_len);
    for (new_gi, &old_gi) in order.iter().enumerate() {
        old_to_new[N_IN + old_gi] = (N_IN + new_gi) as u16;
    }
    for &old_gi in &order {
        let g = gates_in[old_gi];
        let a = old_to_new[g.a as usize];
        let b = old_to_new[g.b as usize];
        let (a, b) = if a < b { (a, b) } else { (b, a) };
        new_gates.push(Gate { a, b, mask: g.mask });
    }
    let mut outs = [0u16; N_IN];
    for i in 0..N_IN {
        outs[i] = old_to_new[outs_in[i] as usize];
    }
    Some(Circuit { gates: new_gates, outs })
}

fn expand_89_to_90(c89: &Circuit, target_rows: &[u32; N_IN]) -> Vec<Circuit> {
    assert_eq!(c89.gates.len(), 89);
    let total = N_IN + 89;
    let mut masks = vec![0u32; total];
    let mut used = vec![0u16; total];
    for i in 0..N_IN {
        masks[i] = 1u32 << i;
    }
    let mut mask_set = HashSet::new();
    for (gi, g) in c89.gates.iter().enumerate() {
        masks[N_IN + gi] = g.mask;
        mask_set.insert(g.mask);
        used[g.a as usize] += 1;
        used[g.b as usize] += 1;
    }
    for &o in &c89.outs {
        used[o as usize] += 1;
    }
    let mut out = Vec::new();
    for (g2_idx, g2) in c89.gates.iter().enumerate() {
        for &(op1, op2) in &[(g2.a, g2.b), (g2.b, g2.a)] {
            if (op1 as usize) >= N_IN && used[op1 as usize] >= 2 {
                let g1 = c89.gates[op1 as usize - N_IN];
                for &(p, q) in &[(g1.a, g1.b), (g1.b, g1.a)] {
                    let wm = masks[p as usize] ^ masks[op2 as usize];
                    if wm != 0 && wm.count_ones() > 1 && !mask_set.contains(&wm) {
                        let mut ng = c89.gates.clone();
                        let new_id = (N_IN + ng.len()) as u16;
                        ng.push(Gate { a: p, b: op2, mask: wm });
                        ng[g2_idx] = Gate { a: new_id, b: q, mask: g2.mask };
                        if let Some(c90) = toposort_circuit(&ng, &c89.outs) {
                            if evaluate(&c90, target_rows, true).is_some() {
                                out.push(c90);
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// Compute per-wire depth, ALAP, users, out_cnt, and Nangate45 arrival + worst STA path wires.
fn analyze_wires(c: &Circuit) -> ([u32; 160], [u8; 160], [u8; 160], [u16; 160], Vec<usize>) {
    let g_len = c.gates.len();
    let total = N_IN + g_len;
    let mut masks = [0u32; 160];
    let mut depth = [0u8; 160];
    let mut users = [0u16; 160];
    let mut out_cnt = [0u16; 160];
    for i in 0..N_IN {
        masks[i] = 1u32 << i;
    }
    for (gi, g) in c.gates.iter().enumerate() {
        let id = N_IN + gi;
        masks[id] = g.mask;
        depth[id] = 1 + depth[g.a as usize].max(depth[g.b as usize]);
        users[g.a as usize] += 1;
        users[g.b as usize] += 1;
    }
    for &o in &c.outs {
        out_cnt[o as usize] += 1;
    }
    let mut alap = [TARGET_D; 160];
    for gi in (0..g_len).rev() {
        let id = N_IN + gi;
        alap[id] = if out_cnt[id] > 0 { TARGET_D } else { 255u8 };
    }
    for gi in (0..g_len).rev() {
        let id = N_IN + gi;
        let req = alap[id].saturating_sub(1);
        let a = c.gates[gi].a as usize;
        let b = c.gates[gi].b as usize;
        if a >= N_IN && req < alap[a] { alap[a] = req; }
        if b >= N_IN && req < alap[b] { alap[b] = req; }
    }
    let mut arr_ng = [0.0f64; 160];
    let mut prev = [0usize; 160];
    for (gi, g) in c.gates.iter().enumerate() {
        let id = N_IN + gi;
        let a = g.a as usize;
        let b = g.b as usize;
        let src = if arr_ng[a] >= arr_ng[b] { a } else { b };
        let load = NG_CIN * (users[id] as f64) + NG_COUT * (out_cnt[id] as f64);
        arr_ng[id] = arr_ng[src] + NG_T0 + NG_K * load;
        prev[id] = src;
    }
    let mut worst_o = c.outs[0] as usize;
    for &o in &c.outs {
        if arr_ng[o as usize] > arr_ng[worst_o] {
            worst_o = o as usize;
        }
    }
    let mut sta_path = Vec::new();
    let mut cur = worst_o;
    while cur >= N_IN {
        sta_path.push(cur);
        cur = prev[cur];
    }
    let mut fan = [0u16; 160];
    for i in 0..total {
        fan[i] = users[i] + out_cnt[i];
    }
    (masks, depth, alap, fan, sta_path)
}

/// Move 1: Value-set re-parenting
fn move_reparent(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let g_len = c.gates.len();
    let total = N_IN + g_len;
    let mut mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(total * 2);
    let mut masks = [0u32; 160];
    let mut depths = [0u8; 160];
    for i in 0..N_IN {
        masks[i] = 1u32 << i;
        mask_to_id.insert(masks[i], i as u16);
    }
    for (gi, g) in c.gates.iter().enumerate() {
        let id = N_IN + gi;
        masks[id] = g.mask;
        depths[id] = 1 + depths[g.a as usize].max(depths[g.b as usize]);
        mask_to_id.insert(g.mask, id as u16);
    }

    for _ in 0..10 {
        let gi = rng.usize(g_len);
        let id = (N_IN + gi) as u16;
        let gm = c.gates[gi].mask;
        let old_a = c.gates[gi].a;
        let old_b = c.gates[gi].b;

        let mut cands: Vec<(u16, u16)> = Vec::new();
        for u in 0..total {
            let u16_u = u as u16;
            if u16_u == id || depths[u] >= TARGET_D {
                continue;
            }
            let need = gm ^ masks[u];
            if let Some(&v) = mask_to_id.get(&need) {
                if v > u16_u && v != id && depths[v as usize] < TARGET_D {
                    if !((u16_u == old_a && v == old_b) || (u16_u == old_b && v == old_a)) {
                        cands.push((u16_u, v));
                    }
                }
            }
        }
        if cands.is_empty() {
            continue;
        }
        let (na, nb) = cands[rng.usize(cands.len())];
        let mut ng = c.gates.clone();
        ng[gi].a = na;
        ng[gi].b = nb;
        if let Some(nc) = toposort_circuit(&ng, &c.outs) {
            if evaluate(&nc, target_rows, true).is_some() {
                return Some(nc);
            }
        }
    }
    None
}

/// Move 2: Associative rotation
fn move_assoc_rotate(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let g_len = c.gates.len();
    let mut used = [0u16; 160];
    let mut is_out = [false; 160];
    let mut masks = [0u32; 160];
    for i in 0..N_IN {
        masks[i] = 1u32 << i;
    }
    let mut mask_set = HashSet::with_capacity(g_len * 2);
    for (gi, g) in c.gates.iter().enumerate() {
        masks[N_IN + gi] = g.mask;
        mask_set.insert(g.mask);
        used[g.a as usize] += 1;
        used[g.b as usize] += 1;
    }
    for &o in &c.outs {
        used[o as usize] += 1;
        is_out[o as usize] = true;
    }

    let mut pairs = Vec::new();
    for (g2_idx, g2) in c.gates.iter().enumerate() {
        for &(op1, op2) in &[(g2.a, g2.b), (g2.b, g2.a)] {
            if (op1 as usize) >= N_IN && used[op1 as usize] == 1 && !is_out[op1 as usize] {
                pairs.push((g2_idx, op1 as usize - N_IN, op2));
            }
        }
    }
    if pairs.is_empty() {
        return None;
    }
    for _ in 0..10 {
        let (g2_idx, g1_idx, c_wire) = pairs[rng.usize(pairs.len())];
        let g1 = c.gates[g1_idx];
        let (p, q) = if rng.usize(2) == 0 { (g1.a, g1.b) } else { (g1.b, g1.a) };
        let new_m = masks[p as usize] ^ masks[c_wire as usize];
        if new_m == 0 || new_m.count_ones() == 1 || mask_set.contains(&new_m) {
            continue;
        }
        let mut ng = c.gates.clone();
        ng[g1_idx] = Gate { a: p, b: c_wire, mask: new_m };
        ng[g2_idx] = Gate { a: (N_IN + g1_idx) as u16, b: q, mask: c.gates[g2_idx].mask };
        if let Some(nc) = toposort_circuit(&ng, &c.outs) {
            if evaluate(&nc, target_rows, true).is_some() {
                return Some(nc);
            }
        }
    }
    None
}

/// Move 3: Pivot replacement (creates/destroys hubs cleanly!)
fn move_pivot_replace(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN], mode: Mode) -> Option<Circuit> {
    let g_len = c.gates.len();
    let total = N_IN + g_len;
    let mut is_out = [false; 160];
    for &o in &c.outs {
        is_out[o as usize] = true;
    }
    let (masks, depths, alap, fan, sta_path) = analyze_wires(c);

    let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); g_len];
    for (gi, g) in c.gates.iter().enumerate() {
        if (g.a as usize) >= N_IN { consumers[g.a as usize - N_IN].push(gi); }
        if (g.b as usize) >= N_IN { consumers[g.b as usize - N_IN].push(gi); }
    }

    for attempt in 0..10 {
        // In Low mode, bias 50% toward replacing a high-fanout gate on the worst STA path!
        let gi = if mode == Mode::Low && attempt < 4 && !sta_path.is_empty() {
            let pick = sta_path[rng.usize(sta_path.len())];
            if pick >= N_IN { pick - N_IN } else { rng.usize(g_len) }
        } else {
            rng.usize(g_len)
        };
        let id = N_IN + gi;
        if is_out[id] {
            continue;
        }
        let cons = &consumers[gi];
        if cons.is_empty() || cons.len() > 6 {
            continue;
        }

        let mut banned = [false; 160];
        banned[id] = true;
        for k in (gi + 1)..g_len {
            if banned[c.gates[k].a as usize] || banned[c.gates[k].b as usize] {
                banned[N_IN + k] = true;
            }
        }
        let mut surv_mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(total * 2);
        let mut surv_wires: Vec<u16> = Vec::with_capacity(total);
        for w in 0..total {
            if !banned[w] {
                surv_mask_to_id.insert(masks[w], w as u16);
                surv_wires.push(w as u16);
            }
        }
        let mut all_masks: HashSet<u32> = HashSet::with_capacity(g_len * 2);
        for k in 0..g_len {
            if k != gi {
                all_masks.insert(c.gates[k].mask);
            }
        }

        let mut must_use_new: Vec<usize> = Vec::new();
        let mut alt_pair: Vec<Option<(u16, u16)>> = vec![None; cons.len()];
        for (ci, &cg) in cons.iter().enumerate() {
            let cm = c.gates[cg].mask;
            let mut found = None;
            for &u in &surv_wires {
                let need = cm ^ masks[u as usize];
                if let Some(&v) = surv_mask_to_id.get(&need) {
                    if v > u && depths[u as usize] < TARGET_D && depths[v as usize] < TARGET_D {
                        found = Some((u, v));
                        break;
                    }
                }
            }
            alt_pair[ci] = found;
            if found.is_none() {
                must_use_new.push(ci);
            }
        }

        let mut candidate_new: Option<(u16, u16, u32, Vec<(usize, u16, u16)>)> = None;

        if !must_use_new.is_empty() {
            let c0_gate = cons[must_use_new[0]];
            let m0 = c.gates[c0_gate].mask;
            let start = rng.usize(surv_wires.len());
            for step in 0..surv_wires.len().min(70) {
                let w = surv_wires[(start + step) % surv_wires.len()];
                let m_new = m0 ^ masks[w as usize];
                if m_new == 0 || m_new.count_ones() == 1 || all_masks.contains(&m_new) {
                    continue;
                }
                let mut uv_found = None;
                for &u in &surv_wires {
                    if depths[u as usize] >= TARGET_D - 1 {
                        continue;
                    }
                    let need = m_new ^ masks[u as usize];
                    if let Some(&v) = surv_mask_to_id.get(&need) {
                        if v > u && depths[v as usize] < TARGET_D - 1 {
                            uv_found = Some((u, v));
                            break;
                        }
                    }
                }
                let (nu, nv) = match uv_found {
                    Some(p) => p,
                    None => continue,
                };
                let mut rewires = Vec::with_capacity(cons.len() + 6);
                let mut ok = true;
                for (ci, &cg) in cons.iter().enumerate() {
                    let cm = c.gates[cg].mask;
                    let need = cm ^ m_new;
                    if let Some(&pw) = surv_mask_to_id.get(&need) {
                        rewires.push((cg, id as u16, pw));
                    } else if let Some((pa, pb)) = alt_pair[ci] {
                        rewires.push((cg, pa, pb));
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    // Bonus: in High mode (or Low mode if new hub is off-CP!), try redirecting extra gates onto m_new!
                    let new_d = 1 + depths[nu as usize].max(depths[nv as usize]);
                    let want_extra = (mode == Mode::High && new_d <= 3) || (mode == Mode::Low && new_d == 1);
                    if want_extra {
                        let mut extra = 0usize;
                        for k in 0..g_len {
                            if k == gi || cons.contains(&k) {
                                continue;
                            }
                            if mode == Mode::Low && alap[N_IN + k] == depths[N_IN + k] {
                                continue; // don't connect CP gates to an off-CP hub in Low mode!
                            }
                            let need = c.gates[k].mask ^ m_new;
                            if let Some(&pw) = surv_mask_to_id.get(&need) {
                                if pw as usize != N_IN + k && depths[pw as usize] < TARGET_D {
                                    rewires.push((k, id as u16, pw));
                                    extra += 1;
                                    if extra >= 5 { break; }
                                }
                            }
                        }
                    }
                    candidate_new = Some((nu, nv, m_new, rewires));
                    break;
                }
            }
        } else {
            // `gi` is FREE! Rewire old consumers to surviving pairs, and build a super-useful hub `m_new`!
            let mut best_hub: Option<(usize, u16, u16, u32, Vec<(usize, u16, u16)>)> = None;
            for _ in 0..45 {
                let u = surv_wires[rng.usize(surv_wires.len())];
                let v = surv_wires[rng.usize(surv_wires.len())];
                if u == v || depths[u as usize] >= TARGET_D - 1 || depths[v as usize] >= TARGET_D - 1 {
                    continue;
                }
                let new_d = 1 + depths[u as usize].max(depths[v as usize]);
                if mode == Mode::Low && new_d > 2 {
                    continue; // off-CP hub should be shallow (depth 1..2)
                }
                let m_new = masks[u as usize] ^ masks[v as usize];
                if m_new == 0 || m_new.count_ones() == 1 || all_masks.contains(&m_new) {
                    continue;
                }
                let mut rewires: Vec<(usize, u16, u16)> = Vec::new();
                for (ci, &cg) in cons.iter().enumerate() {
                    let (pa, pb) = alt_pair[ci].unwrap();
                    rewires.push((cg, pa, pb));
                }
                let mut used_m_new = 0usize;
                for k in 0..g_len {
                    if k == gi || cons.contains(&k) {
                        continue;
                    }
                    if mode == Mode::Low && alap[N_IN + k] == depths[N_IN + k] {
                        continue; // only feed off-CP gates in Low mode!
                    }
                    let need = c.gates[k].mask ^ m_new;
                    if let Some(&pw) = surv_mask_to_id.get(&need) {
                        if pw as usize != N_IN + k && depths[pw as usize] < TARGET_D {
                            rewires.push((k, id as u16, pw));
                            used_m_new += 1;
                        }
                    }
                }
                if used_m_new >= 2 {
                    if best_hub.as_ref().map_or(true, |b| used_m_new > b.0) {
                        best_hub = Some((used_m_new, u, v, m_new, rewires));
                    }
                }
            }
            if let Some((_, u, v, m_new, rewires)) = best_hub {
                candidate_new = Some((u, v, m_new, rewires));
            }
        }

        if let Some((nu, nv, m_new, rewires)) = candidate_new {
            let mut ng = c.gates.clone();
            ng[gi] = Gate { a: nu, b: nv, mask: m_new };
            for (cg, pa, pb) in rewires {
                ng[cg].a = pa;
                ng[cg].b = pb;
            }
            if let Some(nc) = toposort_circuit(&ng, &c.outs) {
                if evaluate(&nc, target_rows, true).is_some() {
                    return Some(nc);
                }
            }
        }
    }
    let _ = fan;
    None
}

/// NEW Move 4A (High mode): Targeted Critical-Path Hub Stacker!
/// Picks a gate `g` on the worst STA path (or a zero-slack level 1..3 gate) and scans ALL gates `h`
/// in the circuit to see if `h` can be re-parented to use `g` (`mask[h] ^ mask[g]` exists in circuit!),
/// OR redirects an output/level-3 gate onto a high-fanout level-2/3 gate to stack load along a single depth-4 path!
fn move_targeted_cp_hub(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let g_len = c.gates.len();
    let total = N_IN + g_len;
    let (masks, depths, alap, _fan, sta_path) = analyze_wires(c);

    let mut mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(total * 2);
    for w in 0..total {
        mask_to_id.insert(masks[w], w as u16);
    }

    // Candidate hub targets: gates on sta_path (depth 1..3) + zero-slack gates (depth 1..3)
    let mut hubs: Vec<usize> = Vec::new();
    for &w in &sta_path {
        if w >= N_IN && depths[w] <= 3 {
            hubs.push(w);
            hubs.push(w); // double weight for worst STA path!
        }
    }
    for gi in 0..g_len {
        let id = N_IN + gi;
        if alap[id] == depths[id] && depths[id] <= 3 {
            hubs.push(id);
        }
    }
    if hubs.is_empty() {
        return None;
    }

    for _ in 0..12 {
        let hub = hubs[rng.usize(hubs.len())];
        let hm = masks[hub];
        let hd = depths[hub];
        // Find all gates `k` that do NOT already use `hub`, where `mask[k] ^ hm` exists at depth <= 3!
        let mut cands: Vec<(usize, u16)> = Vec::new();
        for k in 0..g_len {
            let kid = N_IN + k;
            if kid == hub || c.gates[k].a as usize == hub || c.gates[k].b as usize == hub {
                continue;
            }
            let need = c.gates[k].mask ^ hm;
            if let Some(&pw) = mask_to_id.get(&need) {
                let pwu = pw as usize;
                if pwu != kid && pwu != hub && depths[pwu].max(hd) + 1 <= TARGET_D {
                    cands.push((k, pw));
                }
            }
        }
        if cands.is_empty() {
            continue;
        }
        // Apply 1 or 2 rewirings onto `hub`!
        let mut ng = c.gates.clone();
        let (k1, pw1) = cands[rng.usize(cands.len())];
        ng[k1].a = hub as u16;
        ng[k1].b = pw1;
        if cands.len() >= 2 && rng.usize(2) == 0 {
            let (k2, pw2) = cands[rng.usize(cands.len())];
            if k2 != k1 {
                ng[k2].a = hub as u16;
                ng[k2].b = pw2;
            }
        }
        if let Some(nc) = toposort_circuit(&ng, &c.outs) {
            if evaluate(&nc, target_rows, true).is_some() {
                return Some(nc);
            }
        }
    }
    None
}

/// NEW Move 4B (Low mode): Targeted CP-Unload + Off-CP Hub Builder!
/// 50% of calls: take the highest-fanout gate on the worst Nangate45 STA path and re-parent one of its consumers OFF it.
/// 50% of calls: take an off-CP gate (`slack >= 1`, depth 1..2) and re-parent another off-CP gate ONTO it to build a high-fanout off-CP hub!
fn move_targeted_low(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let g_len = c.gates.len();
    let total = N_IN + g_len;
    let (masks, depths, alap, fan, sta_path) = analyze_wires(c);

    let mut mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(total * 2);
    for w in 0..total {
        mask_to_id.insert(masks[w], w as u16);
    }

    if rng.usize(2) == 0 && !sta_path.is_empty() {
        // Unload highest-fanout gate on worst STA path!
        let mut target_g = sta_path[0];
        for &w in &sta_path {
            if fan[w] > fan[target_g] {
                target_g = w;
            }
        }
        // Find all consumers of target_g
        let mut cons = Vec::new();
        for k in 0..g_len {
            if c.gates[k].a as usize == target_g || c.gates[k].b as usize == target_g {
                cons.push(k);
            }
        }
        if cons.is_empty() {
            return None;
        }
        let start = rng.usize(cons.len());
        for s in 0..cons.len() {
            let k = cons[(start + s) % cons.len()];
            let kid = N_IN + k;
            let km = c.gates[k].mask;
            // Find alternative pair (u, v) neither equal to target_g, with lower fanout!
            let mut alts = Vec::new();
            for u in 0..total {
                if u == kid || u == target_g || depths[u] >= TARGET_D {
                    continue;
                }
                let need = km ^ masks[u];
                if let Some(&v) = mask_to_id.get(&need) {
                    let vu = v as usize;
                    if vu > u && vu != kid && vu != target_g && depths[vu] < TARGET_D {
                        alts.push((u as u16, v));
                    }
                }
            }
            if !alts.is_empty() {
                let (na, nb) = alts[rng.usize(alts.len())];
                let mut ng = c.gates.clone();
                ng[k].a = na;
                ng[k].b = nb;
                if let Some(nc) = toposort_circuit(&ng, &c.outs) {
                    if evaluate(&nc, target_rows, true).is_some() {
                        return Some(nc);
                    }
                }
            }
        }
        return None;
    } else {
        // Build high-fanout OFF-CP hub! Pick an off-CP gate (`slack >= 1`, depth <= 2) with highest fanout (or random off-CP)
        let mut off_hubs: Vec<usize> = Vec::new();
        for gi in 0..g_len {
            let id = N_IN + gi;
            if alap[id] > depths[id] && depths[id] <= 2 {
                off_hubs.push(id);
                if fan[id] >= 3 {
                    off_hubs.push(id);
                    off_hubs.push(id);
                }
            }
        }
        if off_hubs.is_empty() {
            return None;
        }
        for _ in 0..12 {
            let hub = off_hubs[rng.usize(off_hubs.len())];
            let hm = masks[hub];
            let hd = depths[hub];
            let mut cands = Vec::new();
            for k in 0..g_len {
                let kid = N_IN + k;
                // Only rewire off-CP gates (or depth <= 3 gates) onto `hub` so `hub` stays slack >= 1!
                if kid == hub || alap[kid] == depths[kid] || c.gates[k].a as usize == hub || c.gates[k].b as usize == hub {
                    continue;
                }
                let need = c.gates[k].mask ^ hm;
                if let Some(&pw) = mask_to_id.get(&need) {
                    let pwu = pw as usize;
                    if pwu != kid && pwu != hub && depths[pwu].max(hd) + 1 <= 3 {
                        cands.push((k, pw));
                    }
                }
            }
            if !cands.is_empty() {
                let (k, pw) = cands[rng.usize(cands.len())];
                let mut ng = c.gates.clone();
                ng[k].a = hub as u16;
                ng[k].b = pw;
                if let Some(nc) = toposort_circuit(&ng, &c.outs) {
                    if evaluate(&nc, target_rows, true).is_some() {
                        return Some(nc);
                    }
                }
            }
        }
        return None;
    }
}

/// Move 5: k-gate LNS ruin-and-recreate (k=2..6)
fn move_lns_23(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN]) -> Option<Circuit> {
    let g_len = c.gates.len();
    let k_seed = 1 + rng.usize(2);
    let mut removed = [false; 160];
    for _ in 0..k_seed {
        let gi = rng.usize(g_len);
        removed[N_IN + gi] = true;
    }
    for gi in 0..g_len {
        let id = N_IN + gi;
        if removed[c.gates[gi].a as usize] || removed[c.gates[gi].b as usize] {
            removed[id] = true;
        }
    }
    let mut rem_gates: Vec<usize> = Vec::new();
    for gi in 0..g_len {
        if removed[N_IN + gi] {
            rem_gates.push(gi);
        }
    }
    let budget = rem_gates.len();
    if budget < 2 || budget > 6 {
        return None;
    }
    let mut req_outs: Vec<(usize, u32)> = Vec::new();
    for i in 0..N_IN {
        let o = c.outs[i] as usize;
        if removed[o] {
            req_outs.push((i, target_rows[i]));
        }
    }
    if req_outs.is_empty() {
        return None;
    }

    let mut base_gates: Vec<Gate> = Vec::with_capacity(TARGET_G);
    let mut base_masks: Vec<u32> = Vec::with_capacity(N_IN + TARGET_G);
    let mut base_depths: Vec<u8> = Vec::with_capacity(N_IN + TARGET_G);
    let mut old_to_new = [0u16; 160];
    let mut mask_to_id: HashMap<u32, u16> = HashMap::with_capacity(200);
    for i in 0..N_IN {
        old_to_new[i] = i as u16;
        base_masks.push(1u32 << i);
        base_depths.push(0);
        mask_to_id.insert(1u32 << i, i as u16);
    }
    for gi in 0..g_len {
        let id = N_IN + gi;
        if !removed[id] {
            let na = old_to_new[c.gates[gi].a as usize];
            let nb = old_to_new[c.gates[gi].b as usize];
            let new_id = (N_IN + base_gates.len()) as u16;
            old_to_new[id] = new_id;
            let m = c.gates[gi].mask;
            let d = 1 + base_depths[na as usize].max(base_depths[nb as usize]);
            base_gates.push(Gate { a: na, b: nb, mask: m });
            base_masks.push(m);
            base_depths.push(d);
            mask_to_id.insert(m, new_id);
        }
    }

    let mut unsolved: Vec<u32> = req_outs.iter().map(|&(_, m)| m).filter(|m| !mask_to_id.contains_key(m)).collect();
    unsolved.sort_unstable();
    unsolved.dedup();

    let mut rem_budget = budget;
    while !unsolved.is_empty() && rem_budget > 0 {
        let mut direct: Option<(usize, u16, u16)> = None;
        for (ui, &tm) in unsolved.iter().enumerate() {
            let n_cur = base_masks.len();
            let start = rng.usize(n_cur);
            for s in 0..n_cur {
                let u = (start + s) % n_cur;
                if base_depths[u] >= TARGET_D {
                    continue;
                }
                let need = tm ^ base_masks[u];
                if let Some(&v) = mask_to_id.get(&need) {
                    if (v as usize) != u && base_depths[v as usize] < TARGET_D {
                        direct = Some((ui, u as u16, v));
                        break;
                    }
                }
            }
            if direct.is_some() { break; }
        }
        if let Some((ui, a, b)) = direct {
            let tm = unsolved.swap_remove(ui);
            let nid = (N_IN + base_gates.len()) as u16;
            let d = 1 + base_depths[a as usize].max(base_depths[b as usize]);
            base_gates.push(Gate { a, b, mask: tm });
            base_masks.push(tm);
            base_depths.push(d);
            mask_to_id.insert(tm, nid);
            rem_budget -= 1;
            continue;
        }
        if rem_budget <= unsolved.len() {
            return None;
        }
        let mut best_uv: Option<(u16, u16, u32)> = None;
        let n_cur = base_masks.len();
        let tm = unsolved[rng.usize(unsolved.len())];
        let start_w = rng.usize(n_cur);
        for sw in 0..n_cur.min(45) {
            let w = (start_w + sw) % n_cur;
            if base_depths[w] >= TARGET_D { continue; }
            let pivot = tm ^ base_masks[w];
            if pivot == 0 || mask_to_id.contains_key(&pivot) { continue; }
            let start_u = rng.usize(n_cur);
            for su in 0..n_cur.min(55) {
                let u = (start_u + su) % n_cur;
                if base_depths[u] >= TARGET_D - 1 { continue; }
                let need = pivot ^ base_masks[u];
                if let Some(&v) = mask_to_id.get(&need) {
                    if (v as usize) != u && base_depths[v as usize] < TARGET_D - 1 {
                        best_uv = Some((u as u16, v, pivot));
                        break;
                    }
                }
            }
            if best_uv.is_some() { break; }
        }
        let (a, b, m) = best_uv?;
        let nid = (N_IN + base_gates.len()) as u16;
        let d = 1 + base_depths[a as usize].max(base_depths[b as usize]);
        base_gates.push(Gate { a, b, mask: m });
        base_masks.push(m);
        base_depths.push(d);
        mask_to_id.insert(m, nid);
        rem_budget -= 1;
    }

    if !unsolved.is_empty() || base_gates.len() != TARGET_G {
        return None;
    }
    let mut new_outs = [0u16; N_IN];
    for i in 0..N_IN {
        new_outs[i] = *mask_to_id.get(&target_rows[i])?;
    }
    let cand = Circuit { gates: base_gates, outs: new_outs };
    if evaluate(&cand, target_rows, true).is_some() { Some(cand) } else { None }
}

fn move_double_kick(c: &Circuit, rng: &mut Rng, target_rows: &[u32; N_IN], mode: Mode) -> Option<Circuit> {
    let mid = match rng.usize(4) {
        0 => move_reparent(c, rng, target_rows),
        1 => move_assoc_rotate(c, rng, target_rows),
        2 => move_pivot_replace(c, rng, target_rows, mode),
        _ => if mode == Mode::High { move_targeted_cp_hub(c, rng, target_rows) } else { move_targeted_low(c, rng, target_rows) },
    }?;
    match rng.usize(4) {
        0 => move_reparent(&mid, rng, target_rows),
        1 => move_assoc_rotate(&mid, rng, target_rows),
        2 => move_pivot_replace(&mid, rng, target_rows, mode),
        _ => if mode == Mode::High { move_targeted_cp_hub(&mid, rng, target_rows) } else { move_targeted_low(&mid, rng, target_rows) },
    }
}

fn save_slp(c: &Circuit, path: &Path, comment: &str) {
    let mut s = String::new();
    s.push_str(&format!("# {}\n", comment));
    for (gi, g) in c.gates.iter().enumerate() {
        let an = if (g.a as usize) < N_IN { format!("x{}", g.a) } else { format!("t{}", g.a as usize - N_IN) };
        let bn = if (g.b as usize) < N_IN { format!("x{}", g.b) } else { format!("t{}", g.b as usize - N_IN) };
        s.push_str(&format!("t{} = {} ^ {}\n", gi, an, bn));
    }
    for i in 0..N_IN {
        let o = c.outs[i] as usize;
        let on = if o < N_IN { format!("x{}", o) } else { format!("t{}", o - N_IN) };
        s.push_str(&format!("y{} = {}\n", i, on));
    }
    fs::write(path, s).expect("write slp");
}

fn collect_seeds(repo: &Path, extra_slps: &[PathBuf], target_rows: &[u32; N_IN]) -> Vec<Circuit> {
    let mut seeds = Vec::new();
    for sp in extra_slps {
        if let Some(c) = load_slp_circuit(sp, target_rows) {
            if c.gates.len() == TARGET_G && evaluate(&c, target_rows, true).is_some() {
                seeds.push(c);
            }
        }
    }
    let dirs = [
        repo.join("hardware/nist/linear"),
        repo.join("hardware/research/candidates/aes-mixcolumns"),
        repo.join("hardware/research/candidates/screen/aes-mixcolumns"),
        repo.join("circuits/aes-mixcolumns"),
    ];
    for d in &dirs {
        if let Ok(entries) = fs::read_dir(d) {
            for ent in entries.flatten() {
                let p = ent.path();
                let name = p.file_name().and_then(|x| x.to_str()).unwrap_or("");
                if name.ends_with(".circ.txt") && name.contains("mixcol") && !name.contains("inv") {
                    if let Some(c) = load_ncff_circuit(&p, target_rows) {
                        if c.gates.len() == TARGET_G && evaluate(&c, target_rows, true).is_some() {
                            seeds.push(c);
                        } else if c.gates.len() == 89 {
                            let ex = expand_89_to_90(&c, target_rows);
                            seeds.extend(ex.into_iter().take(10));
                        }
                    }
                }
            }
        }
    }
    seeds
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 5 {
        eprintln!("Usage: mc90_hunter <high|low> <repo_dir> <out.slp> <seconds> [threads] [extra_seed.slp ...]");
        std::process::exit(1);
    }
    let mode = match args[1].as_str() {
        "high" => Mode::High,
        "low" => Mode::Low,
        _ => panic!("mode must be high or low"),
    };
    let repo = PathBuf::from(&args[2]);
    let out_path = PathBuf::from(&args[3]);
    let seconds: u64 = args[4].parse().unwrap();
    let threads: usize = args.get(5).map(|s| s.parse().unwrap()).unwrap_or(24);
    let extra_slps: Vec<PathBuf> = args.iter().skip(6).map(PathBuf::from).collect();

    let mat_path = repo.join("circuits/aes-mixcolumns/aes-mixcolumns.mat.txt");
    let target_rows = load_matrix_joe(&mat_path);
    let seeds = collect_seeds(&repo, &extra_slps, &target_rows);
    println!("Loaded {} valid distinct-mask 90@4 seeds (0 dead gates)", seeds.len());
    assert!(!seeds.is_empty(), "No seeds loaded!");

    let mut init_best = seeds[0].clone();
    let mut init_eval = evaluate(&init_best, &target_rows, true).unwrap();
    let mut init_sc = score(&init_eval, mode);
    for s in &seeds {
        let ev = evaluate(s, &target_rows, true).unwrap();
        let sc = score(&ev, mode);
        if sc > init_sc {
            init_sc = sc;
            init_eval = ev;
            init_best = s.clone();
        }
    }
    println!(
        "[INIT {}] sta_ng={:.6} sta_sk={:.6} max_cp_fo={} cp_path_sum={} off_cp_max={} off_ge4={} off_ge5={} fo_max={}",
        args[1],
        init_eval.sta_ng,
        init_eval.sta_sk,
        init_eval.max_cp_fo,
        init_eval.max_cp_path_fo_sum,
        init_eval.off_cp_max_fo,
        init_eval.off_cp_ge4_cnt,
        init_eval.off_cp_ge5_cnt,
        init_eval.fo_max
    );

    let shared_best = Arc::new(Mutex::new((init_sc, init_eval, init_best)));
    let shared_seeds = Arc::new(seeds);
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs(seconds);

    let mut handles = Vec::new();
    for tid in 0..threads {
        let best_c = Arc::clone(&shared_best);
        let seeds_c = Arc::clone(&shared_seeds);
        handles.push(thread::spawn(move || {
            let mut rng = Rng::new((tid as u64 + 1) * 0xBF58476D1CE4E5B9 ^ (if mode == Mode::High { 0xAAAA } else { 0xBBBB }));
            let mut cur = if tid < 4 {
                best_c.lock().unwrap().2.clone()
            } else {
                seeds_c[tid % seeds_c.len()].clone()
            };
            let mut cur_sc = score(&evaluate(&cur, &target_rows, true).unwrap(), mode);
            let mut iter: u64 = 0;
            let mut stall: u64 = 0;

            let t_base = match tid % 6 {
                0 => 1.0,
                1 => 40.0,
                2 => 150.0,
                3 => 450.0,
                4 => 1100.0,
                _ => 2400.0,
            };

            while Instant::now() < deadline {
                iter += 1;
                let phase = ((iter % 50000) as f64) / 50000.0;
                let temp = t_base * (1.0 - 0.94 * phase) + 0.2;

                let cand_opt = match rng.usize(100) {
                    0..=24 => move_reparent(&cur, &mut rng, &target_rows),
                    25..=44 => move_assoc_rotate(&cur, &mut rng, &target_rows),
                    45..=64 => move_pivot_replace(&cur, &mut rng, &target_rows, mode),
                    65..=84 => if mode == Mode::High {
                        move_targeted_cp_hub(&cur, &mut rng, &target_rows)
                    } else {
                        move_targeted_low(&cur, &mut rng, &target_rows)
                    },
                    85..=92 => move_lns_23(&cur, &mut rng, &target_rows),
                    _ => move_double_kick(&cur, &mut rng, &target_rows, mode),
                };

                if let Some(cand) = cand_opt {
                    if let Some(ev) = evaluate(&cand, &target_rows, true) {
                        let sc = score(&ev, mode);
                        let delta = sc - cur_sc;
                        let accept = delta >= 0.0 || rng.f64() < (delta / temp).exp();
                        if accept {
                            cur = cand;
                            cur_sc = sc;
                            if delta > 1e-6 {
                                stall = 0;
                            }
                            let mut guard = best_c.lock().unwrap();
                            if sc > guard.0 + 1e-9 {
                                println!(
                                    "[t={:5.1}s w={:02}] NEW BEST sta_ng={:.6} sta_sk={:.6} max_cp_fo={} cp_sum={} off_max={} off>=4={} off>=5={} fo_max={} cp_in_max={}",
                                    t0.elapsed().as_secs_f64(),
                                    tid,
                                    ev.sta_ng,
                                    ev.sta_sk,
                                    ev.max_cp_fo,
                                    ev.max_cp_path_fo_sum,
                                    ev.off_cp_max_fo,
                                    ev.off_cp_ge4_cnt,
                                    ev.off_cp_ge5_cnt,
                                    ev.fo_max,
                                    ev.cp_in_max_fo
                                );
                                *guard = (sc, ev, cur.clone());
                            }
                        }
                    }
                }
                stall += 1;
                if stall > 22000 {
                    stall = 0;
                    if rng.usize(100) < 70 {
                        let guard = best_c.lock().unwrap();
                        cur = guard.2.clone();
                        cur_sc = guard.0;
                    } else {
                        cur = seeds_c[rng.usize(seeds_c.len())].clone();
                        cur_sc = score(&evaluate(&cur, &target_rows, true).unwrap(), mode);
                    }
                }
            }
        }));
    }

    for h in handles {
        h.join().unwrap();
    }

    let guard = shared_best.lock().unwrap();
    let (_, ev, ref winner) = *guard;
    let comment = format!(
        "AES MixColumns 90@4 ({}) sta_ng={:.6}ns sta_sk={:.6}ns max_cp_fo={} cp_path_sum={} off_cp_max={}",
        args[1], ev.sta_ng, ev.sta_sk, ev.max_cp_fo, ev.max_cp_path_fo_sum, ev.off_cp_max_fo
    );
    save_slp(winner, &out_path, &comment);
    println!("SAVED {} -> {}", comment, out_path.display());
}
