// High-performance 24-thread 256-bit [u64; 4] SIMD Boolean Circuit Optimizer for 8-bit S-Boxes.
// Strictly models 2-input {AND, XOR, XNOR} (#NOT = 0, no constants, no self-inputs, acyclic DAG).
// Implements:
//   - Zero-trust 256-input exhaustive truth-table verifier (msb0 convention matching FIPS-197 / NIST)
//   - Canonical polarity normalization canon(tt) = min(tt, !tt) for O(1) XOR/XNOR equivalence
//   - Exact Bellman-Ford minimum (AND_depth, Gate_depth) reparenting over fixed value set
//   - Direct Associative Depth-Rebalancing on linear trees (preserving exact XNOR parity)
//   - Polarity-Aware Multi-Fanout Linear Gauge Shift (w -> w ^ u) with automatic XOR<->XNOR flipping
//   - Exact MFFC + Shared-Hub Window Resynthesis (pure linear AND mixed {AND, XOR, XNOR}) via PairMap256 BnB
//   - Smooth lexicographic Depth-Pull / Gate-Squeeze Pincer with anti-repeat signature tabu & +1 kick

use std::collections::{BTreeMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub struct TT(pub [u64; 4]);

impl TT {
    #[inline(always)]
    pub const fn zero() -> Self {
        TT([0, 0, 0, 0])
    }
    #[inline(always)]
    pub const fn ones() -> Self {
        TT([!0u64, !0u64, !0u64, !0u64])
    }
    #[inline(always)]
    pub fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }
    #[inline(always)]
    pub fn is_const(self) -> bool {
        self.is_zero() || self.not().is_zero()
    }
    #[inline(always)]
    pub fn not(self) -> Self {
        TT([!self.0[0], !self.0[1], !self.0[2], !self.0[3]])
    }
    #[inline(always)]
    pub fn xor(self, rhs: Self) -> Self {
        TT([
            self.0[0] ^ rhs.0[0],
            self.0[1] ^ rhs.0[1],
            self.0[2] ^ rhs.0[2],
            self.0[3] ^ rhs.0[3],
        ])
    }
    #[inline(always)]
    pub fn xnor(self, rhs: Self) -> Self {
        TT([
            !(self.0[0] ^ rhs.0[0]),
            !(self.0[1] ^ rhs.0[1]),
            !(self.0[2] ^ rhs.0[2]),
            !(self.0[3] ^ rhs.0[3]),
        ])
    }
    #[inline(always)]
    pub fn and(self, rhs: Self) -> Self {
        TT([
            self.0[0] & rhs.0[0],
            self.0[1] & rhs.0[1],
            self.0[2] & rhs.0[2],
            self.0[3] & rhs.0[3],
        ])
    }
    /// Canonical polarity representative: bit 0 is always 0.
    /// Returns (canon_tt, was_inverted).
    #[inline(always)]
    pub fn canon(self) -> (Self, bool) {
        if (self.0[0] & 1) != 0 {
            (self.not(), true)
        } else {
            (self, false)
        }
    }
    #[inline(always)]
    pub fn hash64(self) -> u64 {
        let mut h = self.0[0].wrapping_mul(0x9E3779B97F4A7C15);
        h ^= self.0[1].wrapping_mul(0xBF58476D1CE4E5B9);
        h = h.rotate_left(27) ^ self.0[2].wrapping_mul(0x94D049BB133111EB);
        h = h.rotate_left(31) ^ self.0[3].wrapping_mul(0xD6E8FEB86659FD93);
        h ^= h >> 30;
        h = h.wrapping_mul(0xBF58476D1CE4E5B9);
        h ^= h >> 27;
        if h == 0 { 1 } else { h }
    }
    #[inline(always)]
    pub fn popcnt(self) -> u32 {
        self.0[0].count_ones() + self.0[1].count_ones() + self.0[2].count_ones() + self.0[3].count_ones()
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Op {
    And,
    Xor,
    Xnor,
}

impl Op {
    #[inline(always)]
    pub fn is_linear(self) -> bool {
        matches!(self, Op::Xor | Op::Xnor)
    }
    #[inline(always)]
    pub fn flip_linear(self) -> Self {
        match self {
            Op::Xor => Op::Xnor,
            Op::Xnor => Op::Xor,
            Op::And => Op::And,
        }
    }
    #[inline(always)]
    pub fn eval(self, a: TT, b: TT) -> TT {
        match self {
            Op::And => a.and(b),
            Op::Xor => a.xor(b),
            Op::Xnor => a.xnor(b),
        }
    }
    pub fn as_str(self) -> &'static str {
        match self {
            Op::And => "AND",
            Op::Xor => "XOR",
            Op::Xnor => "XNOR",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SGate {
    pub op: Op,
    pub a: u16,
    pub b: u16,
}

#[derive(Clone)]
pub struct SBoxSpec {
    pub table: [u8; 256],
    pub input_tts: [TT; 8],
    pub target_tts: [TT; 8],
}

impl SBoxSpec {
    /// Load 256-entry S-Box JSON (extracts `"table": [ ... ]` integers; msb0 convention: x0 = bit 7, x7 = bit 0).
    pub fn load_json(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        let start = text
            .find("\"table\"")
            .and_then(|p| text[p..].find('[').map(|q| p + q + 1))
            .or_else(|| text.find('[').map(|q| q + 1))
            .ok_or_else(|| "No array found in S-box JSON".to_string())?;
        let end = text[start..]
            .find(']')
            .map(|q| start + q)
            .ok_or_else(|| "Unclosed array in S-box JSON".to_string())?;
        let mut vals = Vec::with_capacity(256);
        for tok in text[start..end].split(|c: char| !c.is_ascii_digit()) {
            if !tok.is_empty() {
                let v: u32 = tok.parse().map_err(|e: std::num::ParseIntError| e.to_string())?;
                if v >= 256 {
                    return Err(format!("S-box entry {} >= 256", v));
                }
                vals.push(v as u8);
            }
        }
        if vals.len() != 256 {
            return Err(format!("Expected 256 entries, got {}", vals.len()));
        }
        let mut table = [0u8; 256];
        table.copy_from_slice(&vals);

        let mut input_tts = [TT::zero(); 8];
        let mut target_tts = [TT::zero(); 8];
        for i in 0..8 {
            let bit_pos = 7 - i; // msb0: x0 = bit 7 (0x80), x7 = bit 0 (0x01)
            let mut in_w = [0u64; 4];
            let mut out_w = [0u64; 4];
            for x in 0..256usize {
                if ((x >> bit_pos) & 1) != 0 {
                    in_w[x >> 6] |= 1u64 << (x & 63);
                }
                if (((table[x] as usize) >> bit_pos) & 1) != 0 {
                    out_w[x >> 6] |= 1u64 << (x & 63);
                }
            }
            input_tts[i] = TT(in_w);
            target_tts[i] = TT(out_w);
        }
        Ok(SBoxSpec {
            table,
            input_tts,
            target_tts,
        })
    }
}

#[derive(Clone)]
pub struct SBoxCircuit {
    pub gates: Vec<SGate>,
    pub outputs: [u16; 8],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct SBoxMetrics {
    pub ands: usize,
    pub and_depth: usize,
    pub gates: usize,
    pub gate_depth: usize,
    pub xors: usize,
    pub xnors: usize,
}

impl SBoxCircuit {
    pub fn load_slp(path: &Path) -> Result<Self, String> {
        let f = File::open(path).map_err(|e| e.to_string())?;
        let r = BufReader::new(f);
        let mut name_to_id: std::collections::HashMap<String, u16> = std::collections::HashMap::new();
        for i in 0..8 {
            name_to_id.insert(format!("x{}", i), i as u16);
        }
        let mut gates = Vec::new();
        let mut outputs = [u16::MAX; 8];
        for (lno, line_res) in r.lines().enumerate() {
            let raw = line_res.map_err(|e| e.to_string())?;
            let line = raw.split("# ").next().unwrap_or("").trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() == 3 && toks[1] == "=" && toks[0].starts_with('y') {
                let oi: usize = toks[0][1..].parse().map_err(|_| format!("line {}: bad output", lno + 1))?;
                let src = *name_to_id.get(toks[2]).ok_or_else(|| format!("line {}: undef {}", lno + 1, toks[2]))?;
                outputs[oi] = src;
            } else if toks.len() == 5 && toks[1] == "=" {
                let lhs = toks[0];
                let a = *name_to_id.get(toks[2]).ok_or_else(|| format!("line {}: undef {}", lno + 1, toks[2]))?;
                let op = match toks[3].to_uppercase().as_str() {
                    "AND" | "&" => Op::And,
                    "XOR" | "^" => Op::Xor,
                    "XNOR" | "#" => Op::Xnor,
                    other => return Err(format!("line {}: unsupported op {} (zero-NOT required)", lno + 1, other)),
                };
                let b = *name_to_id.get(toks[4]).ok_or_else(|| format!("line {}: undef {}", lno + 1, toks[4]))?;
                let id = (8 + gates.len()) as u16;
                let (pa, pb) = if a < b { (a, b) } else { (b, a) };
                gates.push(SGate { op, a: pa, b: pb });
                name_to_id.insert(lhs.to_string(), id);
            } else {
                return Err(format!("line {}: unrecognized SLP line '{}'", lno + 1, line));
            }
        }
        if outputs.iter().any(|&w| w == u16::MAX) {
            return Err("Missing outputs in S-box SLP".to_string());
        }
        Ok(SBoxCircuit { gates, outputs })
    }

    pub fn save_slp(&self, path: &Path, header: &str) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            let _ = std::fs::create_dir_all(parent);
        }
        let mut f = File::create(path).map_err(|e| e.to_string())?;
        writeln!(f, "# {}", header).map_err(|e| e.to_string())?;
        let wname = |w: u16| -> String {
            if w < 8 {
                format!("x{}", w)
            } else {
                format!("t{}", w - 8)
            }
        };
        for (i, g) in self.gates.iter().enumerate() {
            writeln!(f, "t{} = {} {} {}", i, wname(g.a), g.op.as_str(), wname(g.b)).map_err(|e| e.to_string())?;
        }
        for i in 0..8 {
            writeln!(f, "y{} = {}", i, wname(self.outputs[i])).map_err(|e| e.to_string())?;
        }
        Ok(())
    }

    /// Zero-trust exact 256-input verifier.
    pub fn verify(&self, spec: &SBoxSpec) -> Result<SBoxMetrics, String> {
        let total = 8 + self.gates.len();
        let mut vals = Vec::with_capacity(total);
        let mut gd = Vec::with_capacity(total);
        let mut ad = Vec::with_capacity(total);
        for i in 0..8 {
            vals.push(spec.input_tts[i]);
            gd.push(0u16);
            ad.push(0u16);
        }
        let mut ands = 0usize;
        let mut xors = 0usize;
        let mut xnors = 0usize;
        for (gi, g) in self.gates.iter().enumerate() {
            let cur = 8 + gi;
            if (g.a as usize) >= cur || (g.b as usize) >= cur {
                return Err(format!("Gate {} forward reference ({}, {})", gi, g.a, g.b));
            }
            if g.a == g.b {
                return Err(format!("Gate {} self-input ({})", gi, g.a));
            }
            let va = vals[g.a as usize];
            let vb = vals[g.b as usize];
            let v = g.op.eval(va, vb);
            let ngd = gd[g.a as usize].max(gd[g.b as usize]) + 1;
            let nad = ad[g.a as usize].max(ad[g.b as usize]) + if g.op == Op::And { 1 } else { 0 };
            vals.push(v);
            gd.push(ngd);
            ad.push(nad);
            match g.op {
                Op::And => ands += 1,
                Op::Xor => xors += 1,
                Op::Xnor => xnors += 1,
            }
        }
        let mut max_gd = 0usize;
        let mut max_ad = 0usize;
        for oi in 0..8 {
            let ow = self.outputs[oi] as usize;
            if ow >= total {
                return Err(format!("Output y{} out of range {}", oi, ow));
            }
            if vals[ow] != spec.target_tts[oi] {
                return Err(format!("Output y{} truth-table mismatch", oi));
            }
            max_gd = max_gd.max(gd[ow] as usize);
            max_ad = max_ad.max(ad[ow] as usize);
        }
        Ok(SBoxMetrics {
            ands,
            and_depth: max_ad,
            gates: self.gates.len(),
            gate_depth: max_gd,
            xors,
            xnors,
        })
    }

    /// Deduplicate exact truth-table wires and prune dead gates (preserving topological order).
    pub fn compact(&self, spec: &SBoxSpec) -> Self {
        let total = 8 + self.gates.len();
        let mut vals = Vec::with_capacity(total);
        let mut gd = Vec::with_capacity(total);
        let mut ad = Vec::with_capacity(total);
        let mut map: std::collections::HashMap<TT, u16> = std::collections::HashMap::with_capacity(total * 2);
        let mut remap = vec![0u16; total];
        for i in 0..8 {
            vals.push(spec.input_tts[i]);
            gd.push(0u16);
            ad.push(0u16);
            map.insert(spec.input_tts[i], i as u16);
            remap[i] = i as u16;
        }
        let mut dedup_gates: Vec<SGate> = Vec::with_capacity(self.gates.len());
        let mut d_vals = vals.clone();
        let mut d_gd = gd.clone();
        let mut d_ad = ad.clone();
        for (gi, g) in self.gates.iter().enumerate() {
            let na = remap[g.a as usize];
            let nb = remap[g.b as usize];
            let v = g.op.eval(d_vals[na as usize], d_vals[nb as usize]);
            let ngd = d_gd[na as usize].max(d_gd[nb as usize]) + 1;
            let nad = d_ad[na as usize].max(d_ad[nb as usize]) + if g.op == Op::And { 1 } else { 0 };
            if let Some(&ex) = map.get(&v) {
                if (d_ad[ex as usize], d_gd[ex as usize]) <= (nad, ngd) {
                    remap[8 + gi] = ex;
                    continue;
                }
            }
            let nw = (8 + dedup_gates.len()) as u16;
            let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
            dedup_gates.push(SGate { op: g.op, a: pa, b: pb });
            d_vals.push(v);
            d_gd.push(ngd);
            d_ad.push(nad);
            map.entry(v).or_insert(nw);
            remap[8 + gi] = nw;
        }
        let mut new_outs = [0u16; 8];
        for i in 0..8 {
            new_outs[i] = remap[self.outputs[i] as usize];
        }
        // Dead-code elimination backward from outputs
        let dtotal = 8 + dedup_gates.len();
        let mut alive = vec![false; dtotal];
        for &ow in &new_outs {
            alive[ow as usize] = true;
        }
        for gi in (0..dedup_gates.len()).rev() {
            if alive[8 + gi] {
                alive[dedup_gates[gi].a as usize] = true;
                alive[dedup_gates[gi].b as usize] = true;
            }
        }
        let mut final_remap = vec![u16::MAX; dtotal];
        for i in 0..8 {
            final_remap[i] = i as u16;
        }
        let mut final_gates = Vec::with_capacity(dedup_gates.len());
        for (gi, g) in dedup_gates.iter().enumerate() {
            if alive[8 + gi] {
                let na = final_remap[g.a as usize];
                let nb = final_remap[g.b as usize];
                let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                final_remap[8 + gi] = (8 + final_gates.len()) as u16;
                final_gates.push(SGate { op: g.op, a: pa, b: pb });
            }
        }
        for i in 0..8 {
            new_outs[i] = final_remap[new_outs[i] as usize];
        }
        SBoxCircuit {
            gates: final_gates,
            outputs: new_outs,
        }
    }

    /// Exact Bellman-Ford minimum (AND_depth, Gate_depth) reparenting over fixed wire value set.
    /// Can also convert an AND gate to XOR/XNOR if linearly expressible (dropping an AND gate!).
    /// Never increases gate count, AND count, AND depth, or gate depth.
    pub fn reparent_min_depth(&self, spec: &SBoxSpec, max_ad_cap: usize) -> Self {
        let total = 8 + self.gates.len();
        let mut vals = Vec::with_capacity(total);
        for i in 0..8 {
            vals.push(spec.input_tts[i]);
        }
        for g in &self.gates {
            vals.push(g.op.eval(vals[g.a as usize], vals[g.b as usize]));
        }
        let mut gd = vec![0u16; total];
        let mut ad = vec![0u16; total];
        let mut parent: Vec<SGate> = self.gates.clone();
        for (gi, g) in parent.iter().enumerate() {
            let wi = 8 + gi;
            gd[wi] = gd[g.a as usize].max(gd[g.b as usize]) + 1;
            ad[wi] = ad[g.a as usize].max(ad[g.b as usize]) + if g.op == Op::And { 1 } else { 0 };
        }

        // Index canonical values -> list of wire indices (handling both exact and inverted polarities!)
        let mut canon_map: std::collections::HashMap<TT, Vec<(u16, bool)>> =
            std::collections::HashMap::with_capacity(total * 2);
        for w in 0..total {
            let (cv, inv) = vals[w].canon();
            canon_map.entry(cv).or_default().push((w as u16, inv));
        }

        // Iterate Bellman-Ford relaxation until fixed point
        let mut improved_any = false;
        for _iter in 0..10 {
            let mut changed = false;
            // Relax each gate w using all pairs (u, v) whose (ad, gd) strictly precedes w
            for gi in 0..self.gates.len() {
                let wi = 8 + gi;
                let vw = vals[wi];
                let (cvw, inv_w) = vw.canon();
                let cur_is_and = parent[gi].op == Op::And;
                let cur_ad = ad[wi];
                let cur_gd = gd[wi];

                // 1. Check linear representations u XOR/XNOR v == vw
                // Since u ^ v == vw (or !vw), canon(v) == canon(u ^ vw)!
                let mut best_lin: Option<(u16, u16, Op, u16, u16)> = None; // (nad, ngd, op, u, v)
                for u in 0..total {
                    if u == wi || gd[u] >= cur_gd && !cur_is_and {
                        continue;
                    }
                    if ad[u] > max_ad_cap as u16 {
                        continue;
                    }
                    if !cur_is_and && ad[u] > cur_ad {
                        continue;
                    }
                    let need = vals[u].xor(vw);
                    let (cneed, _) = need.canon();
                    if let Some(list) = canon_map.get(&cneed) {
                        for &(v_u16, _) in list {
                            let v = v_u16 as usize;
                            if v <= u || v == wi {
                                continue;
                            }
                            // Strictly acyclic guaranteed if we relax using topological rank (gd strictly smaller!)
                            // Wait: check both gd[u] < cur_gd && gd[v] < cur_gd OR wait - we'll topologically sort at the end!
                            // To guarantee DAG acyclicity during relaxation, require (gd[u] < cur_gd && gd[v] < cur_gd)
                            // OR for converting AND->XOR: require no path from wi to u,v (enforced by gd < cur_gd when improving gd).
                            let ngd = gd[u].max(gd[v]) + 1;
                            let nad = ad[u].max(ad[v]);
                            if nad > max_ad_cap as u16 {
                                continue;
                            }
                            let better = if cur_is_and {
                                // Converting AND -> linear is ALWAYS huge if nad <= cur_ad && ngd <= cur_gd (and strictly lower gd avoids cycle!)
                                ngd < cur_gd && nad <= cur_ad
                            } else {
                                // Strictly better (ad, gd) or strictly better (gd, ad) keeping ad <= cur_ad
                                (nad < cur_ad && ngd <= cur_gd) || (nad <= cur_ad && ngd < cur_gd)
                            };
                            if !better {
                                continue;
                            }
                            // Verify exact op (Xor vs Xnor)
                            let op = if vals[u].xor(vals[v]) == vw {
                                Op::Xor
                            } else if vals[u].xnor(vals[v]) == vw {
                                Op::Xnor
                            } else {
                                continue;
                            };
                            let cand = (nad, ngd, op, u as u16, v_u16);
                            if best_lin.map_or(true, |b| (cand.0, cand.1) < (b.0, b.1)) {
                                best_lin = Some(cand);
                            }
                        }
                    }
                }
                if let Some((nad, ngd, op, u, v)) = best_lin {
                    parent[gi] = SGate { op, a: u, b: v };
                    ad[wi] = nad;
                    gd[wi] = ngd;
                    changed = true;
                    improved_any = true;
                }
                let _ = (cvw, inv_w);
            }
            if !changed {
                break;
            }
        }

        if !improved_any {
            return self.clone();
        }

        // Topologically sort all gates by increasing (gd, orig_idx) and verify!
        let mut order: Vec<usize> = (0..self.gates.len()).collect();
        order.sort_by_key(|&gi| (gd[8 + gi], ad[8 + gi], gi));
        let mut old_to_new = vec![u16::MAX; total];
        for i in 0..8 {
            old_to_new[i] = i as u16;
        }
        let mut new_gates = Vec::with_capacity(self.gates.len());
        let mut ok = true;
        for &gi in &order {
            let g = parent[gi];
            let na = old_to_new[g.a as usize];
            let nb = old_to_new[g.b as usize];
            if na == u16::MAX || nb == u16::MAX || na == nb {
                ok = false;
                break;
            }
            let nw = (8 + new_gates.len()) as u16;
            let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
            new_gates.push(SGate { op: g.op, a: pa, b: pb });
            old_to_new[8 + gi] = nw;
        }
        if !ok {
            return self.clone();
        }
        let mut new_outs = [0u16; 8];
        for i in 0..8 {
            new_outs[i] = old_to_new[self.outputs[i] as usize];
        }
        let cand = SBoxCircuit {
            gates: new_gates,
            outputs: new_outs,
        }
        .compact(spec);
        if cand.verify(spec).is_ok() {
            cand
        } else {
            self.clone()
        }
    }
}

/// Fast open-addressed hash map from 256-bit TT -> (ad: u8, gd: u8, a: u16, b: u16) storing minimum (gd, ad).
#[derive(Clone)]
struct PairMap256 {
    keys: Vec<TT>,
    used: Vec<bool>,
    vals: Vec<u64>, // packed: (gd as u64) << 40 | (ad as u64) << 32 | (a as u64) << 16 | (b as u64)
    mask: usize,
}

impl PairMap256 {
    fn with_capacity(cap: usize) -> Self {
        let mut sz = 64usize;
        while sz < cap * 2 {
            sz <<= 1;
        }
        PairMap256 {
            keys: vec![TT::zero(); sz],
            used: vec![false; sz],
            vals: vec![0u64; sz],
            mask: sz - 1,
        }
    }

    #[inline(always)]
    fn pack(ad: u8, gd: u8, a: u16, b: u16) -> u64 {
        ((gd as u64) << 40) | ((ad as u64) << 32) | ((a as u64) << 16) | (b as u64)
    }

    #[inline(always)]
    fn unpack(p: u64) -> (u8, u8, u16, u16) {
        let b = (p & 0xFFFF) as u16;
        let a = ((p >> 16) & 0xFFFF) as u16;
        let ad = ((p >> 32) & 0xFF) as u8;
        let gd = ((p >> 40) & 0xFF) as u8;
        (ad, gd, a, b)
    }

    #[inline(always)]
    fn insert_min(&mut self, k: TT, ad: u8, gd: u8, a: u16, b: u16) {
        let mut idx = (k.hash64() as usize) & self.mask;
        let pv = Self::pack(ad, gd, a, b);
        for _ in 0..64 {
            if !self.used[idx] {
                self.used[idx] = true;
                self.keys[idx] = k;
                self.vals[idx] = pv;
                return;
            }
            if self.keys[idx] == k {
                // Keep smaller (gd, ad)
                if (pv >> 32) < (self.vals[idx] >> 32) {
                    self.vals[idx] = pv;
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    fn get(&self, k: TT) -> Option<(u8, u8, u16, u16)> {
        let mut idx = (k.hash64() as usize) & self.mask;
        for _ in 0..64 {
            if !self.used[idx] {
                return None;
            }
            if self.keys[idx] == k {
                return Some(Self::unpack(self.vals[idx]));
            }
            idx = (idx + 1) & self.mask;
        }
        None
    }
}

/// Fast hash map TT -> u32 (wire index or marker).
#[derive(Clone)]
struct TTMap {
    keys: Vec<TT>,
    used: Vec<bool>,
    vals: Vec<u32>,
    mask: usize,
}

impl TTMap {
    fn with_capacity(cap: usize) -> Self {
        let mut sz = 32usize;
        while sz < cap * 2 {
            sz <<= 1;
        }
        TTMap {
            keys: vec![TT::zero(); sz],
            used: vec![false; sz],
            vals: vec![0u32; sz],
            mask: sz - 1,
        }
    }

    #[inline(always)]
    fn insert(&mut self, k: TT, v: u32) {
        let mut idx = (k.hash64() as usize) & self.mask;
        for _ in 0..64 {
            if !self.used[idx] {
                self.used[idx] = true;
                self.keys[idx] = k;
                self.vals[idx] = v;
                return;
            }
            if self.keys[idx] == k {
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    fn get(&self, k: TT) -> Option<u32> {
        let mut idx = (k.hash64() as usize) & self.mask;
        for _ in 0..64 {
            if !self.used[idx] {
                return None;
            }
            if self.keys[idx] == k {
                return Some(self.vals[idx]);
            }
            idx = (idx + 1) & self.mask;
        }
        None
    }
}

struct Rng(u64);
impl Rng {
    #[inline(always)]
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline(always)]
    fn usize(&mut self, n: usize) -> usize {
        if n <= 1 {
            0
        } else {
            (self.next() as usize) % n
        }
    }
}

struct RichSDag {
    vals: Vec<TT>,
    gd: Vec<u16>,
    ad: Vec<u16>,
    dist_gd: Vec<u16>,
    dist_ad: Vec<u16>,
    max_gd_allowed: Vec<u16>,
    max_ad_allowed: Vec<u16>,
    consumers: Vec<Vec<u16>>,
    and_consumers: Vec<u16>,
    is_output: Vec<bool>,
    crit_gates: Vec<usize>,
}

fn build_rich_sdag(c: &SBoxCircuit, spec: &SBoxSpec, cap_ad: usize, cap_gd: usize, target_gd: usize) -> RichSDag {
    let g_cnt = c.gates.len();
    let total = 8 + g_cnt;
    let mut vals = Vec::with_capacity(total);
    let mut gd = vec![0u16; total];
    let mut ad = vec![0u16; total];
    let mut consumers: Vec<Vec<u16>> = vec![Vec::new(); total];
    let mut and_consumers = vec![0u16; total];
    let mut is_output = vec![false; total];
    for i in 0..8 {
        vals.push(spec.input_tts[i]);
    }
    for (gi, g) in c.gates.iter().enumerate() {
        let wi = 8 + gi;
        vals.push(g.op.eval(vals[g.a as usize], vals[g.b as usize]));
        gd[wi] = gd[g.a as usize].max(gd[g.b as usize]) + 1;
        ad[wi] = ad[g.a as usize].max(ad[g.b as usize]) + if g.op == Op::And { 1 } else { 0 };
        consumers[g.a as usize].push(gi as u16);
        consumers[g.b as usize].push(gi as u16);
        if g.op == Op::And {
            and_consumers[g.a as usize] += 1;
            and_consumers[g.b as usize] += 1;
        }
    }
    for &ow in &c.outputs {
        is_output[ow as usize] = true;
    }

    let mut dist_gd = vec![0u16; total];
    let mut dist_ad = vec![0u16; total];
    for gi in (0..g_cnt).rev() {
        let wi = 8 + gi;
        let g = c.gates[gi];
        let ngd = dist_gd[wi] + 1;
        let nad = dist_ad[wi] + if g.op == Op::And { 1 } else { 0 };
        if ngd > dist_gd[g.a as usize] {
            dist_gd[g.a as usize] = ngd;
        }
        if ngd > dist_gd[g.b as usize] {
            dist_gd[g.b as usize] = ngd;
        }
        if nad > dist_ad[g.a as usize] {
            dist_ad[g.a as usize] = nad;
        }
        if nad > dist_ad[g.b as usize] {
            dist_ad[g.b as usize] = nad;
        }
    }

    let mut max_gd_allowed = vec![0u16; total];
    let mut max_ad_allowed = vec![0u16; total];
    let mut crit_gates = Vec::new();
    for w in 0..total {
        max_gd_allowed[w] = (cap_gd as u16).saturating_sub(dist_gd[w]);
        max_ad_allowed[w] = (cap_ad as u16).saturating_sub(dist_ad[w]);
        if w >= 8 && (gd[w] as usize) + (dist_gd[w] as usize) > target_gd {
            crit_gates.push(w - 8);
        }
    }
    RichSDag {
        vals,
        gd,
        ad,
        dist_gd,
        dist_ad,
        max_gd_allowed,
        max_ad_allowed,
        consumers,
        and_consumers,
        is_output,
        crit_gates,
    }
}

#[derive(Clone, Copy, Debug)]
struct SPotential {
    ands: usize,
    and_depth: usize,
    gates: usize,
    gate_depth: usize,
    outs_above: usize,
    sum_sq_exc: u64,
    gates_above: usize,
    sum_out_gd: usize,
}

fn eval_spot(c: &SBoxCircuit, target_gd: usize) -> SPotential {
    let total = 8 + c.gates.len();
    let mut gd = vec![0u16; total];
    let mut ad = vec![0u16; total];
    let mut ands = 0usize;
    let mut gates_above = 0usize;
    for (gi, g) in c.gates.iter().enumerate() {
        let d = gd[g.a as usize].max(gd[g.b as usize]) + 1;
        let a = ad[g.a as usize].max(ad[g.b as usize]) + if g.op == Op::And { 1 } else { 0 };
        gd[8 + gi] = d;
        ad[8 + gi] = a;
        if g.op == Op::And {
            ands += 1;
        }
        if (d as usize) > target_gd {
            gates_above += 1;
        }
    }
    let mut max_gd = 0usize;
    let mut max_ad = 0usize;
    let mut outs_above = 0usize;
    let mut sum_sq_exc = 0u64;
    let mut sum_out_gd = 0usize;
    for &ow in &c.outputs {
        let d = gd[ow as usize] as usize;
        let a = ad[ow as usize] as usize;
        max_gd = max_gd.max(d);
        max_ad = max_ad.max(a);
        sum_out_gd += d;
        if d > target_gd {
            outs_above += 1;
            let ex = (d - target_gd) as u64;
            sum_sq_exc += ex * ex;
        }
    }
    SPotential {
        ands,
        and_depth: max_ad,
        gates: c.gates.len(),
        gate_depth: max_gd,
        outs_above,
        sum_sq_exc,
        gates_above,
        sum_out_gd,
    }
}

fn spot_key(p: SPotential, pull_mode: bool) -> (usize, usize, usize, usize, usize, u64, usize, usize) {
    if pull_mode {
        // Pull depth down first (keeping A and AD within hard caps, preferring lower GD / outs_above / G)
        (
            p.ands,
            p.and_depth,
            p.gate_depth,
            p.outs_above,
            p.gates,
            p.sum_sq_exc,
            p.gates_above,
            p.sum_out_gd,
        )
    } else {
        // Squeeze gates down first under hard caps on (A, AD, GD)
        (
            p.ands,
            p.gates,
            p.and_depth,
            p.gate_depth,
            p.outs_above,
            p.sum_sq_exc,
            p.gates_above,
            p.sum_out_gd,
        )
    }
}

fn sbox_sig(c: &SBoxCircuit, spec: &SBoxSpec) -> u64 {
    let mut vals = Vec::with_capacity(8 + c.gates.len());
    for i in 0..8 {
        vals.push(spec.input_tts[i]);
    }
    let mut h = (c.gates.len() as u64).wrapping_mul(0x9E3779B97F4A7C15);
    for g in &c.gates {
        let v = g.op.eval(vals[g.a as usize], vals[g.b as usize]);
        vals.push(v);
        let (cv, _) = v.canon();
        let vh = cv.hash64();
        let tag = if g.op == Op::And { 0x517cc1b727220a95u64 } else { 0u64 };
        h = h.wrapping_add(vh ^ tag);
    }
    h
}

/// Move 1: Direct Associative Depth-Rebalancing on linear chains (a ^ b) ^ c -> (a ^ c) ^ b or (b ^ c) ^ a.
fn try_sbox_assoc(
    c: &SBoxCircuit,
    spec: &SBoxSpec,
    dag: &RichSDag,
    rng: &mut Rng,
    cap_ad: usize,
    cap_gd: usize,
    target_gd: usize,
    tabu: &HashSet<u64>,
    allow_dup: bool,
) -> Option<SBoxCircuit> {
    let g_cnt = c.gates.len();
    let mut best: Option<(SPotential, SBoxCircuit)> = None;
    for _ in 0..32 {
        let g = if !dag.crit_gates.is_empty() && rng.usize(4) != 0 {
            dag.crit_gates[rng.usize(dag.crit_gates.len())]
        } else {
            rng.usize(g_cnt)
        };
        let gate = c.gates[g];
        if !gate.op.is_linear() {
            continue;
        }
        let wi = 8 + g;
        let (pa, pb) = (gate.a as usize, gate.b as usize);
        let (deep, shallow) = if dag.gd[pa] >= dag.gd[pb] { (pa, pb) } else { (pb, pa) };
        if deep < 8 {
            continue;
        }
        let is_shared = dag.consumers[deep].len() != 1 || dag.is_output[deep];
        if is_shared && !allow_dup {
            continue;
        }
        let pgate = c.gates[deep - 8];
        if !pgate.op.is_linear() {
            continue;
        }
        let (x, y) = (pgate.a as usize, pgate.b as usize);
        let target_v = dag.vals[wi];
        // Try both reassociations: (x op1 shallow) op2 y  and  (y op1 shallow) op2 x
        for &(u1, u2) in &[(x, y), (y, x)] {
            if u1 == shallow || u2 == shallow {
                continue;
            }
            let d1 = dag.gd[u1].max(dag.gd[shallow]) + 1;
            let d2 = d1.max(dag.gd[u2]) + 1;
            let ad1 = dag.ad[u1].max(dag.ad[shallow]);
            let ad2 = ad1.max(dag.ad[u2]);
            if ad2 > dag.max_ad_allowed[wi] || d2 > dag.max_gd_allowed[wi] {
                continue;
            }
            // When duplicating a shared critical hub (+1 gate), require STRICT depth drop at `wi`!
            if is_shared && d2 >= dag.gd[wi] {
                continue;
            }
            // Choose exact XOR/XNOR ops matching target_v
            let v1 = dag.vals[u1].xor(dag.vals[shallow]);
            let op1 = Op::Xor;
            let op2 = if v1.xor(dag.vals[u2]) == target_v {
                Op::Xor
            } else if v1.xnor(dag.vals[u2]) == target_v {
                Op::Xnor
            } else {
                continue;
            };
            // Rebuild with topological safety: replace `deep` in-place if unshared & shallow < deep, else insert before `g`!
            if !is_shared && shallow < deep {
                let mut nc = c.clone();
                let (a1, b1) = if u1 < shallow { (u1 as u16, shallow as u16) } else { (shallow as u16, u1 as u16) };
                nc.gates[deep - 8] = SGate { op: op1, a: a1, b: b1 };
                let (a2, b2) = if deep < u2 { (deep as u16, u2 as u16) } else { (u2 as u16, deep as u16) };
                nc.gates[g] = SGate { op: op2, a: a2, b: b2 };
                let cand = nc.compact(spec).reparent_min_depth(spec, cap_ad);
                if let Ok(m) = cand.verify(spec) {
                    if m.and_depth <= cap_ad && m.gate_depth <= cap_gd {
                        let sig = sbox_sig(&cand, spec);
                        if !tabu.contains(&sig) {
                            let pot = eval_spot(&cand, target_gd);
                            if best.as_ref().map_or(true, |b| spot_key(pot, true) < spot_key(b.0, true)) {
                                best = Some((pot, cand));
                            }
                        }
                    }
                }
            } else {
                // Insert new gate right before `g` (skipping `deep` only if unshared!)
                let mut old_to_new = vec![u16::MAX; 8 + g_cnt];
                for i in 0..8 {
                    old_to_new[i] = i as u16;
                }
                let mut new_gates = Vec::with_capacity(g_cnt + 1);
                let mut ok = true;
                for gi in 0..g_cnt {
                    if !is_shared && gi == deep - 8 {
                        continue;
                    }
                    if gi == g {
                        let nu1 = old_to_new[u1];
                        let nsh = old_to_new[shallow];
                        let nu2 = old_to_new[u2];
                        if nu1 == u16::MAX || nsh == u16::MAX || nu2 == u16::MAX || nu1 == nsh {
                            ok = false;
                            break;
                        }
                        let nw1 = (8 + new_gates.len()) as u16;
                        let (a1, b1) = if nu1 < nsh { (nu1, nsh) } else { (nsh, nu1) };
                        new_gates.push(SGate { op: op1, a: a1, b: b1 });
                        let nw2 = (8 + new_gates.len()) as u16;
                        let (a2, b2) = if nw1 < nu2 { (nw1, nu2) } else { (nu2, nw1) };
                        new_gates.push(SGate { op: op2, a: a2, b: b2 });
                        old_to_new[8 + gi] = nw2;
                    } else {
                        let og = c.gates[gi];
                        let na = old_to_new[og.a as usize];
                        let nb = old_to_new[og.b as usize];
                        if na == u16::MAX || nb == u16::MAX || na == nb {
                            ok = false;
                            break;
                        }
                        let nw = (8 + new_gates.len()) as u16;
                        let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                        new_gates.push(SGate { op: og.op, a: pa, b: pb });
                        old_to_new[8 + gi] = nw;
                    }
                }
                if ok {
                    let mut new_outs = [0u16; 8];
                    for oi in 0..8 {
                        new_outs[oi] = old_to_new[c.outputs[oi] as usize];
                    }
                    if !new_outs.iter().any(|&w| w == u16::MAX) {
                        let cand = SBoxCircuit { gates: new_gates, outputs: new_outs }
                            .compact(spec)
                            .reparent_min_depth(spec, cap_ad);
                        if let Ok(m) = cand.verify(spec) {
                            if m.and_depth <= cap_ad && m.gate_depth <= cap_gd {
                                let sig = sbox_sig(&cand, spec);
                                if !tabu.contains(&sig) {
                                    let pot = eval_spot(&cand, target_gd);
                                    if best.as_ref().map_or(true, |b| spot_key(pot, true) < spot_key(b.0, true)) {
                                        best = Some((pot, cand));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    best.map(|(_, c)| c)
}

/// Move 2: Polarity-Aware Multi-Fanout Linear Gauge Shift inside Nonlinear DAG (w -> w ^ u).
/// Picks a linear non-output wire w with 0 AND consumers, shifts w -> w' = w ^ u,
/// and rewrites every linear consumer c = w ^ z using w' and canon(z ^ u) already in base!
fn try_sbox_gauge_shift(
    c: &SBoxCircuit,
    spec: &SBoxSpec,
    dag: &RichSDag,
    rng: &mut Rng,
    cap_ad: usize,
    cap_gd: usize,
    target_gd: usize,
    tabu: &HashSet<u64>,
) -> Option<SBoxCircuit> {
    let g_cnt = c.gates.len();
    let total = 8 + g_cnt;
    let mut cands_w = Vec::new();
    for gi in 0..g_cnt {
        let wi = 8 + gi;
        if c.gates[gi].op.is_linear() && !dag.is_output[wi] && dag.and_consumers[wi] == 0 && !dag.consumers[wi].is_empty() {
            cands_w.push(gi);
        }
    }
    if cands_w.is_empty() {
        return None;
    }

    // Build canonical lookup for all wires: canon(val) -> list of wires (keep lowest gd)
    let mut cmap: std::collections::HashMap<TT, Vec<u16>> = std::collections::HashMap::with_capacity(total * 2);
    for w in 0..total {
        let (cv, _) = dag.vals[w].canon();
        cmap.entry(cv).or_default().push(w as u16);
    }

    for _attempt in 0..16 {
        let g = if !dag.crit_gates.is_empty() && rng.usize(2) == 0 {
            let cg = dag.crit_gates[rng.usize(dag.crit_gates.len())];
            if c.gates[cg].op.is_linear() && !dag.is_output[8 + cg] && dag.and_consumers[8 + cg] == 0 {
                cg
            } else {
                cands_w[rng.usize(cands_w.len())]
            }
        } else {
            cands_w[rng.usize(cands_w.len())]
        };
        let wi = 8 + g;
        let vw = dag.vals[wi];

        // Compute descendants of wi (cannot be used to define w')
        let mut desc = vec![false; total];
        desc[wi] = true;
        for gi in (g + 1)..g_cnt {
            let gt = c.gates[gi];
            if desc[gt.a as usize] || desc[gt.b as usize] {
                desc[8 + gi] = true;
            }
        }

        // Collect all linear consumers of wi
        let cons = &dag.consumers[wi];
        let mut sib_vals = Vec::with_capacity(cons.len());
        let mut cons_max_gd = Vec::with_capacity(cons.len());
        let mut cons_max_ad = Vec::with_capacity(cons.len());
        for &cgi in cons {
            let cg = c.gates[cgi as usize];
            let sib = if cg.a as usize == wi { cg.b as usize } else { cg.a as usize };
            sib_vals.push(dag.vals[sib]);
            cons_max_gd.push(dag.max_gd_allowed[8 + cgi as usize]);
            cons_max_ad.push(dag.max_ad_allowed[8 + cgi as usize]);
        }

        // Try candidate shift wires u (from non-descendants) that make ALL sib ^ u already exist!
        // Trick: pick first consumer's sibling s0; for any existing wire z in non-descendants of c0,
        // candidate shift is u = s0 ^ z! Check if ALL other consumers also have canon(s_j ^ u) available!
        let c0_gi = cons[0] as usize;
        let s0 = sib_vals[0];
        let mut u_cands: Vec<(TT, Vec<u16>)> = Vec::new();

        for z0 in 0..total {
            if z0 == wi || desc[z0] {
                continue;
            }
            if dag.gd[z0] >= cons_max_gd[0] || dag.ad[z0] > cons_max_ad[0] {
                continue;
            }
            let u = s0.xor(dag.vals[z0]);
            if u.is_const() {
                continue;
            }
            let mut replacements = Vec::with_capacity(cons.len());
            replacements.push(z0 as u16);
            let mut all_ok = true;
            for j in 1..cons.len() {
                let need = sib_vals[j].xor(u);
                let (cneed, _) = need.canon();
                let mut found_z = None;
                if let Some(list) = cmap.get(&cneed) {
                    for &zj in list {
                        let zju = zj as usize;
                        if zju != wi
                            && !desc[zju]
                            && dag.gd[zju] < cons_max_gd[j]
                            && dag.ad[zju] <= cons_max_ad[j]
                        {
                            found_z = Some(zj);
                            break;
                        }
                    }
                }
                if let Some(zj) = found_z {
                    replacements.push(zj);
                } else {
                    all_ok = false;
                    break;
                }
            }
            if all_ok {
                u_cands.push((u, replacements));
                if u_cands.len() >= 12 {
                    break;
                }
            }
        }
        let _ = c0_gi;

        for (u, repls) in u_cands {
            let new_vw = vw.xor(u);
            let (cnew, _) = new_vw.canon();
            if cnew.is_const() {
                continue;
            }
            let w_gd_lim = cons_max_gd.iter().copied().min().unwrap_or(0).saturating_sub(1);
            let w_ad_lim = cons_max_ad.iter().copied().min().unwrap_or(0);

            // Case 1: canon(new_vw) ALREADY exists in non-descendants -> INSTANT -1 GATE DROP!!
            let mut new_w_def: Option<Result<u16, (u16, u16)>> = None;
            if let Some(list) = cmap.get(&cnew) {
                for &ex in list {
                    let exu = ex as usize;
                    if exu != wi && !desc[exu] && dag.gd[exu] <= w_gd_lim && dag.ad[exu] <= w_ad_lim {
                        new_w_def = Some(Ok(ex));
                        break;
                    }
                }
            }
            // Case 2: canon(new_vw) = a ^ b for some non-descendant pair (a, b)
            if new_w_def.is_none() {
                'pair_search: for a in 0..total {
                    if desc[a] || dag.gd[a] >= w_gd_lim || dag.ad[a] > w_ad_lim {
                        continue;
                    }
                    let need_b = dag.vals[a].xor(new_vw);
                    let (cnb, _) = need_b.canon();
                    if let Some(list) = cmap.get(&cnb) {
                        for &b in list {
                            let bu = b as usize;
                            if bu > a && !desc[bu] && dag.gd[bu] < w_gd_lim && dag.ad[bu] <= w_ad_lim {
                                new_w_def = Some(Err((a as u16, b)));
                                break 'pair_search;
                            }
                        }
                    }
                }
            }

            if let Some(def) = new_w_def {
                // Reconstruct DAG in topological order: all !desc gates first, then new_w (if Err), then desc gates!
                let mut old_to_new = vec![u16::MAX; total];
                for i in 0..8 {
                    old_to_new[i] = i as u16;
                }
                let mut new_gates = Vec::with_capacity(g_cnt);
                let mut new_vals = Vec::with_capacity(total);
                for i in 0..8 {
                    new_vals.push(spec.input_tts[i]);
                }
                for gi in 0..g_cnt {
                    if !desc[8 + gi] {
                        let og = c.gates[gi];
                        let na = old_to_new[og.a as usize];
                        let nb = old_to_new[og.b as usize];
                        let nw = (8 + new_gates.len()) as u16;
                        new_vals.push(og.op.eval(new_vals[na as usize], new_vals[nb as usize]));
                        let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                        new_gates.push(SGate { op: og.op, a: pa, b: pb });
                        old_to_new[8 + gi] = nw;
                    }
                }
                let nw_idx = match def {
                    Ok(ex) => old_to_new[ex as usize],
                    Err((a, b)) => {
                        let na = old_to_new[a as usize];
                        let nb = old_to_new[b as usize];
                        let nw = (8 + new_gates.len()) as u16;
                        new_vals.push(new_vals[na as usize].xor(new_vals[nb as usize]));
                        let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                        new_gates.push(SGate { op: Op::Xor, a: pa, b: pb });
                        nw
                    }
                };
                old_to_new[wi] = nw_idx;

                // Map consumer gi -> replacement sibling wire (new index)
                let mut cons_repl: std::collections::HashMap<usize, u16> = std::collections::HashMap::new();
                for (j, &cgi) in cons.iter().enumerate() {
                    cons_repl.insert(cgi as usize, old_to_new[repls[j] as usize]);
                }

                let mut ok = true;
                for gi in (g + 1)..g_cnt {
                    if !desc[8 + gi] {
                        continue;
                    }
                    let og = c.gates[gi];
                    if let Some(&nz) = cons_repl.get(&gi) {
                        if nw_idx == u16::MAX || nz == u16::MAX || nw_idx == nz {
                            ok = false;
                            break;
                        }
                        let target_v = dag.vals[8 + gi];
                        let op = if new_vals[nw_idx as usize].xor(new_vals[nz as usize]) == target_v {
                            Op::Xor
                        } else if new_vals[nw_idx as usize].xnor(new_vals[nz as usize]) == target_v {
                            Op::Xnor
                        } else {
                            ok = false;
                            break;
                        };
                        let nw = (8 + new_gates.len()) as u16;
                        new_vals.push(target_v);
                        let (pa, pb) = if nw_idx < nz { (nw_idx, nz) } else { (nz, nw_idx) };
                        new_gates.push(SGate { op, a: pa, b: pb });
                        old_to_new[8 + gi] = nw;
                    } else {
                        let na = old_to_new[og.a as usize];
                        let nb = old_to_new[og.b as usize];
                        if na == u16::MAX || nb == u16::MAX || na == nb {
                            ok = false;
                            break;
                        }
                        let nw = (8 + new_gates.len()) as u16;
                        new_vals.push(og.op.eval(new_vals[na as usize], new_vals[nb as usize]));
                        let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                        new_gates.push(SGate { op: og.op, a: pa, b: pb });
                        old_to_new[8 + gi] = nw;
                    }
                }
                if !ok {
                    continue;
                }
                let mut new_outs = [0u16; 8];
                for oi in 0..8 {
                    new_outs[oi] = old_to_new[c.outputs[oi] as usize];
                }
                if new_outs.iter().any(|&w| w == u16::MAX) {
                    continue;
                }
                let cand = SBoxCircuit { gates: new_gates, outputs: new_outs }
                    .compact(spec)
                    .reparent_min_depth(spec, cap_ad);
                if let Ok(m) = cand.verify(spec) {
                    if m.and_depth <= cap_ad && m.gate_depth <= cap_gd {
                        let sig = sbox_sig(&cand, spec);
                        if !tabu.contains(&sig) || m.gates < c.gates.len() {
                            return Some(cand);
                        }
                    }
                }
            }
        }
    }
    None
}

#[derive(Clone, Copy)]
struct ReqWire {
    val: TT,
    canon: TT,
    old_wire: u16,
    max_gd: u8,
    max_ad: u8,
    pol_free: bool, // true iff !is_output && 0 surviving AND consumers outside window
}

/// Exact Branch-and-Bound synthesis for a window over {XOR, XNOR} + optional AND budget!
#[allow(clippy::too_many_arguments)]
fn sbox_bnb_solve(
    b_vals: &mut Vec<TT>,
    b_gd: &mut Vec<u8>,
    b_ad: &mut Vec<u8>,
    b_exact: &mut TTMap,
    b_canon: &mut TTMap,
    xor_pairs: &mut PairMap256,
    and_pairs: &mut PairMap256,
    added: &mut Vec<SGate>,
    reqs: &[ReqWire],
    solved: &mut [Option<(u16, bool)>], // (base_idx, flipped_polarity)
    rem_idx: &[usize],
    budget: usize,
    and_budget: usize,
    old_helpers: &TTMap,
    req_novel: bool,
    used_novel: bool,
    nodes_left: &mut usize,
    rng: &mut Rng,
) -> bool {
    if *nodes_left == 0 {
        return false;
    }
    *nodes_left -= 1;

    // 1. Check which remaining requirements are ALREADY in base (0 gates!)
    let mut still = Vec::with_capacity(rem_idx.len());
    let mut hit_zero = Vec::new();
    for &ri in rem_idx {
        let rq = reqs[ri];
        let mut got = None;
        if let Some(idx) = b_exact.get(rq.val) {
            if b_gd[idx as usize] <= rq.max_gd && b_ad[idx as usize] <= rq.max_ad {
                got = Some((idx as u16, false));
            }
        }
        if got.is_none() && rq.pol_free {
            if let Some(idx) = b_canon.get(rq.canon) {
                if b_gd[idx as usize] <= rq.max_gd && b_ad[idx as usize] <= rq.max_ad {
                    let flp = b_vals[idx as usize] != rq.val;
                    got = Some((idx as u16, flp));
                }
            }
        }
        if let Some(s) = got {
            solved[ri] = Some(s);
            hit_zero.push(ri);
        } else {
            still.push(ri);
        }
    }

    if still.is_empty() {
        if !req_novel || used_novel {
            return true;
        }
        for ri in hit_zero {
            solved[ri] = None;
        }
        return false;
    }

    if still.len() > budget {
        for ri in hit_zero {
            solved[ri] = None;
        }
        return false;
    }

    // 2. Check if ALL remaining requirements are 1-step hits (in xor_pairs or and_pairs)!
    let mut one_step: Vec<(usize, Op, u16, u16, u8, u8, TT, bool)> = Vec::with_capacity(still.len());
    let mut non_one = Vec::new();
    for &ri in &still {
        let rq = reqs[ri];
        let mut found = None;
        if let Some((pad, pgd, a, b)) = xor_pairs.get(rq.canon) {
            if pgd <= rq.max_gd && pad <= rq.max_ad {
                let va = b_vals[a as usize];
                let vb = b_vals[b as usize];
                let x = va.xor(vb);
                let (op, out_v, flp) = if x == rq.val {
                    (Op::Xor, x, false)
                } else {
                    (Op::Xnor, x.not(), false)
                };
                found = Some((op, a, b, pad, pgd, out_v, flp));
            }
        }
        if found.is_none() && and_budget > 0 {
            if let Some((pad, pgd, a, b)) = and_pairs.get(rq.val) {
                if pgd <= rq.max_gd && pad <= rq.max_ad {
                    found = Some((Op::And, a, b, pad, pgd, rq.val, false));
                }
            } else if rq.pol_free {
                if let Some((pad, pgd, a, b)) = and_pairs.get(rq.val.not()) {
                    if pgd <= rq.max_gd && pad <= rq.max_ad {
                        found = Some((Op::And, a, b, pad, pgd, rq.val.not(), true));
                    }
                }
            }
        }
        if let Some((op, a, b, pad, pgd, out_v, flp)) = found {
            one_step.push((ri, op, a, b, pad, pgd, out_v, flp));
        } else {
            non_one.push(ri);
        }
    }

    // If all remaining are 1-step hits and AND budget suffices:
    if non_one.is_empty() {
        let need_ands = one_step.iter().filter(|x| x.1 == Op::And).count();
        if need_ands <= and_budget {
            let any_nov = used_novel
                || one_step.iter().any(|x| old_helpers.get(x.6.canon().0).is_none());
            if !req_novel || any_nov {
                let base_len = b_vals.len();
                for (k, &(ri, op, a, b, _, _, _, flp)) in one_step.iter().enumerate() {
                    added.push(SGate { op, a, b });
                    solved[ri] = Some(((base_len + k) as u16, flp));
                }
                return true;
            }
        }
    }

    // If budget == still.len(), every remaining requirement MUST be solved in 1 step (possibly using newly created targets)!
    let max_req_gd = still.iter().map(|&ri| reqs[ri].max_gd).max().unwrap_or(20);
    let max_req_ad = still.iter().map(|&ri| reqs[ri].max_ad).max().unwrap_or(6);

    // If any 1-step target exists, try taking the tightest one immediately (forced or greedy branch)
    if !one_step.is_empty() && (budget == still.len() || non_one.is_empty()) {
        // Order: linear before AND, tightest depth first
        one_step.sort_by_key(|x| (if x.1 == Op::And { 1 } else { 0 }, x.5));
        let (ri, op, a, b, pad, pgd, out_v, flp) = one_step[0];
        let is_and = op == Op::And;
        if !is_and || and_budget > 0 {
            let new_id = b_vals.len() as u16;
            let old_len = b_vals.len();
            let (cv, _) = out_v.canon();
            let is_nov = old_helpers.get(cv).is_none();
            b_vals.push(out_v);
            b_gd.push(pgd);
            b_ad.push(pad);
            let mut n_ex = b_exact.clone();
            let mut n_ca = b_canon.clone();
            n_ex.insert(out_v, new_id as u32);
            n_ca.insert(cv, new_id as u32);
            let mut n_xp = xor_pairs.clone();
            let mut n_ap = and_pairs.clone();
            for u in 0..old_len {
                let ngd = pgd.max(b_gd[u]) + 1;
                let nad_l = pad.max(b_ad[u]);
                if ngd <= max_req_gd && nad_l <= max_req_ad {
                    let (cx, _) = out_v.xor(b_vals[u]).canon();
                    if !cx.is_const() && n_ca.get(cx).is_none() {
                        n_xp.insert_min(cx, nad_l, ngd, u as u16, new_id);
                    }
                }
                if and_budget > (if is_and { 1 } else { 0 }) {
                    let nad_a = pad.max(b_ad[u]) + 1;
                    if ngd <= max_req_gd && nad_a <= max_req_ad {
                        let av = out_v.and(b_vals[u]);
                        if !av.is_const() && n_ex.get(av).is_none() {
                            n_ap.insert_min(av, nad_a, ngd, u as u16, new_id);
                        }
                    }
                }
            }
            added.push(SGate { op, a, b });
            solved[ri] = Some((new_id, flp));
            let next_rem: Vec<usize> = still.iter().copied().filter(|&x| x != ri).collect();
            let ok = sbox_bnb_solve(
                b_vals,
                b_gd,
                b_ad,
                &mut n_ex,
                &mut n_ca,
                &mut n_xp,
                &mut n_ap,
                added,
                reqs,
                solved,
                &next_rem,
                budget - 1,
                and_budget - if is_and { 1 } else { 0 },
                old_helpers,
                req_novel,
                used_novel || is_nov,
                nodes_left,
                rng,
            );
            if ok {
                return true;
            }
            solved[ri] = None;
            added.pop();
            b_vals.pop();
            b_gd.pop();
            b_ad.pop();
        }
        if budget == still.len() {
            for r in hit_zero {
                solved[r] = None;
            }
            return false;
        }
    }

    if budget <= still.len() {
        for r in hit_zero {
            solved[r] = None;
        }
        return false;
    }

    // 3. Branch on a promising intermediate helper gate h!
    // Candidate helpers come from:
    //   (a) Any 1-step target
    //   (b) Meet-in-the-middle linear helper h = req_val ^ existing_wire (or pair) such that h = u ^ v!
    //       Specifically: for a non-1-step target r, scan pairs (u, v) where u ^ r is in xor_pairs,
    //       meaning h = u ^ v puts r at distance 1 (r = h ^ w)!
    //   (c) If and_budget > 0, candidate AND gates a & b such that (a & b) ^ req_val is in b_canon or xor_pairs!
    let blen = b_vals.len();
    let mut cands: Vec<(i32, bool, Op, TT, u8, u8, u16, u16)> = Vec::new();
    let mut seen_h = TTMap::with_capacity(96);

    // (a) 1-step targets as candidates
    for &(_, op, a, b, pad, pgd, out_v, _) in &one_step {
        if op == Op::And && and_budget == 0 {
            continue;
        }
        let (cv, _) = out_v.canon();
        if seen_h.get(cv).is_none() {
            seen_h.insert(cv, 1);
            let is_nov = old_helpers.get(cv).is_none();
            let sc = 1800 + if is_nov { 400 } else { -200 } - (pgd as i32) * 15;
            cands.push((sc, is_nov, op, out_v, pad, pgd, a, b));
        }
    }

    // (b) MITM linear helpers for non_one targets: r = (a ^ b) ^ w => h = a ^ b = r ^ w!
    // Check all w in base: if canon(r ^ w) is in xor_pairs, then h = r ^ w is computable in 1 XOR gate
    // AND immediately brings r to distance 1!!
    for &ri in &non_one {
        let rq = reqs[ri];
        for w in 0..blen {
            if b_gd[w] >= rq.max_gd || b_ad[w] > rq.max_ad {
                continue;
            }
            let (ch, _) = rq.val.xor(b_vals[w]).canon();
            if ch.is_const() || b_canon.get(ch).is_some() || seen_h.get(ch).is_some() {
                continue;
            }
            if let Some((pad, pgd, a, b)) = xor_pairs.get(ch) {
                if pgd < rq.max_gd && pad <= rq.max_ad {
                    seen_h.insert(ch, 1);
                    let h_val = b_vals[a as usize].xor(b_vals[b as usize]);
                    // Score how many remaining targets this helper brings to distance 1!
                    let mut helps = 1i32;
                    for &rj in &non_one {
                        if rj == ri {
                            continue;
                        }
                        let (ck, _) = reqs[rj].val.xor(h_val).canon();
                        if let Some(wu) = b_canon.get(ck) {
                            if b_gd[wu as usize] < reqs[rj].max_gd && pgd < reqs[rj].max_gd {
                                helps += 1;
                            }
                        }
                    }
                    let is_nov = old_helpers.get(ch).is_none();
                    let sc = helps * 1200 + if is_nov { 500 } else { -250 } - (pgd as i32) * 18;
                    cands.push((sc, is_nov, Op::Xor, h_val, pad, pgd, a, b));
                    if cands.len() >= 48 {
                        break;
                    }
                }
            }
        }
        if cands.len() >= 48 {
            break;
        }
    }

    // (c) If and_budget > 0, check MITM AND helpers: h = a & b where canon(r ^ h) is in b_canon!
    if and_budget > 0 && cands.len() < 48 {
        for &ri in &non_one {
            let rq = reqs[ri];
            for w in 0..blen {
                if b_gd[w] >= rq.max_gd || b_ad[w] > rq.max_ad {
                    continue;
                }
                let h1 = rq.val.xor(b_vals[w]);
                for &cand_h in &[h1, h1.not()] {
                    if let Some((pad, pgd, a, b)) = and_pairs.get(cand_h) {
                        if pgd < rq.max_gd && pad <= rq.max_ad {
                            let (ch, _) = cand_h.canon();
                            if seen_h.get(ch).is_none() {
                                seen_h.insert(ch, 1);
                                let is_nov = old_helpers.get(ch).is_none();
                                let sc = 1100 + if is_nov { 500 } else { -200 } - (pgd as i32) * 20;
                                cands.push((sc, is_nov, Op::And, cand_h, pad, pgd, a, b));
                            }
                        }
                    }
                }
            }
        }
    }

    // (d) Fallback: random/structured XOR pairs from low-depth wires if cands sparse
    if cands.len() < 8 && budget >= still.len() + 2 {
        for _ in 0..24 {
            let a = rng.usize(blen);
            let b = rng.usize(blen);
            if a == b {
                continue;
            }
            let (pa, pb) = if a < b { (a, b) } else { (b, a) };
            let pgd = b_gd[pa].max(b_gd[pb]) + 1;
            let pad = b_ad[pa].max(b_ad[pb]);
            if pgd >= max_req_gd || pad > max_req_ad {
                continue;
            }
            let hv = b_vals[pa].xor(b_vals[pb]);
            let (ch, _) = hv.canon();
            if ch.is_const() || b_canon.get(ch).is_some() || seen_h.get(ch).is_some() {
                continue;
            }
            seen_h.insert(ch, 1);
            let is_nov = old_helpers.get(ch).is_none();
            cands.push((if is_nov { 200 } else { 0 } - (pgd as i32) * 10, is_nov, Op::Xor, hv, pad, pgd, pa as u16, pb as u16));
        }
    }

    if cands.is_empty() {
        for r in hit_zero {
            solved[r] = None;
        }
        return false;
    }

    cands.sort_by(|x, y| y.0.cmp(&x.0));
    let bw = if budget <= still.len() + 1 {
        cands.len().min(10)
    } else {
        cands.len().min(5)
    };
    if bw > 2 && rng.usize(2) == 0 {
        let j = rng.usize(bw.min(3));
        cands.swap(0, j);
    }

    for idx_c in 0..bw {
        let (_, is_nov, op, hv, pad, pgd, a, b) = cands[idx_c];
        let is_and = op == Op::And;
        if is_and && and_budget == 0 {
            continue;
        }
        let new_id = b_vals.len() as u16;
        let old_len = b_vals.len();
        let (cv, _) = hv.canon();
        b_vals.push(hv);
        b_gd.push(pgd);
        b_ad.push(pad);
        let mut n_ex = b_exact.clone();
        let mut n_ca = b_canon.clone();
        n_ex.insert(hv, new_id as u32);
        n_ca.insert(cv, new_id as u32);
        let mut n_xp = xor_pairs.clone();
        let mut n_ap = and_pairs.clone();
        let next_ab = and_budget - if is_and { 1 } else { 0 };
        for u in 0..old_len {
            let ngd = pgd.max(b_gd[u]) + 1;
            let nad_l = pad.max(b_ad[u]);
            if ngd <= max_req_gd && nad_l <= max_req_ad {
                let (cx, _) = hv.xor(b_vals[u]).canon();
                if !cx.is_const() && n_ca.get(cx).is_none() {
                    n_xp.insert_min(cx, nad_l, ngd, u as u16, new_id);
                }
            }
            if next_ab > 0 {
                let nad_a = pad.max(b_ad[u]) + 1;
                if ngd <= max_req_gd && nad_a <= max_req_ad {
                    let av = hv.and(b_vals[u]);
                    if !av.is_const() && n_ex.get(av).is_none() {
                        n_ap.insert_min(av, nad_a, ngd, u as u16, new_id);
                    }
                }
            }
        }
        added.push(SGate { op, a, b });
        let ok = sbox_bnb_solve(
            b_vals,
            b_gd,
            b_ad,
            &mut n_ex,
            &mut n_ca,
            &mut n_xp,
            &mut n_ap,
            added,
            reqs,
            solved,
            &still,
            budget - 1,
            next_ab,
            old_helpers,
            req_novel,
            used_novel || is_nov,
            nodes_left,
            rng,
        );
        if ok {
            return true;
        }
        added.pop();
        b_vals.pop();
        b_gd.pop();
        b_ad.pop();
    }

    for r in hit_zero {
        solved[r] = None;
    }
    false
}

/// Move 3: Exact MFFC + Shared-Hub Window Resynthesis (pure linear AND mixed {AND, XOR, XNOR}).
#[allow(clippy::too_many_arguments)]
fn try_sbox_mffc_window(
    c: &SBoxCircuit,
    spec: &SBoxSpec,
    dag: &RichSDag,
    rng: &mut Rng,
    cap_a: usize,
    cap_ad: usize,
    cap_gd: usize,
    target_gd: usize,
    k_target: usize,
    linear_only: bool,
    focus_critical: bool,
    allow_equal: bool,
    allow_plus1: bool,
) -> Option<SBoxCircuit> {
    let g_cnt = c.gates.len();
    let total = 8 + g_cnt;
    if g_cnt < 6 {
        return None;
    }

    // Pick 1 or 2 root gates and grow an MFFC + Shared-Hub cone (maximizing exposed internal helpers!)
    let mut removed = vec![false; g_cnt];
    let mut rem_count = 0usize;
    let mut rem_ands = 0usize;
    let max_rem_ands = if linear_only { 0 } else { 2 };

    let pick_root = |rng: &mut Rng| -> Option<usize> {
        for _ in 0..16 {
            let g = if focus_critical && !dag.crit_gates.is_empty() && rng.usize(3) != 0 {
                dag.crit_gates[rng.usize(dag.crit_gates.len())]
            } else {
                rng.usize(g_cnt)
            };
            if linear_only && c.gates[g].op == Op::And {
                continue;
            }
            return Some(g);
        }
        None
    };

    let r0 = pick_root(rng)?;
    removed[r0] = true;
    rem_count += 1;
    if c.gates[r0].op == Op::And {
        rem_ands += 1;
    }

    // Optionally add a 2nd root that shares a parent with r0 (Shared-Hub Cluster!)
    if rng.usize(2) == 0 && rem_count < k_target {
        let (pa, pb) = (c.gates[r0].a as usize, c.gates[r0].b as usize);
        let mut siblings = Vec::new();
        for &p in &[pa, pb] {
            if p >= 8 {
                for &cg in &dag.consumers[p] {
                    let cgu = cg as usize;
                    if !removed[cgu] && (!linear_only || c.gates[cgu].op.is_linear()) {
                        siblings.push(cgu);
                    }
                }
            }
        }
        if !siblings.is_empty() {
            let r1 = siblings[rng.usize(siblings.len())];
            let add_a = if c.gates[r1].op == Op::And { 1 } else { 0 };
            if rem_ands + add_a <= max_rem_ands {
                removed[r1] = true;
                rem_count += 1;
                rem_ands += add_a;
            }
        }
    }

    // Grow cone by prioritizing MFFC parents (ALL consumers already in `removed` -> 0 new boundary wires!)
    // then parents with >=2 consumers in `removed`, then connected neighbors.
    let mut tries = 0;
    while rem_count < k_target && tries < 32 {
        tries += 1;
        let mut best_cands: Vec<(i32, usize)> = Vec::new();
        for g in 0..g_cnt {
            if !removed[g] {
                continue;
            }
            for &pw in &[c.gates[g].a as usize, c.gates[g].b as usize] {
                if pw < 8 {
                    continue;
                }
                let pg = pw - 8;
                if removed[pg] {
                    continue;
                }
                let add_a = if c.gates[pg].op == Op::And { 1 } else { 0 };
                if rem_ands + add_a > max_rem_ands {
                    continue;
                }
                let in_rem = dag.consumers[pw].iter().filter(|&&cg| removed[cg as usize]).count();
                let out_rem = dag.consumers[pw].len() - in_rem + if dag.is_output[pw] { 1 } else { 0 };
                // MFFC parent (out_rem == 0) is GOLD: adds 1 gate to window and 0 boundary outputs!
                let sc = if out_rem == 0 {
                    1000 + (in_rem as i32) * 100
                } else if in_rem >= 2 {
                    400 + (in_rem as i32) * 60 - (out_rem as i32) * 80
                } else {
                    100 - (out_rem as i32) * 50
                } + if focus_critical && (dag.gd[pw] as usize + dag.dist_gd[pw] as usize) > target_gd {
                    150
                } else {
                    0
                };
                best_cands.push((sc, pg));
            }
        }
        if best_cands.is_empty() {
            // Also try expanding downward to a consumer if upward cone exhausted
            for g in 0..g_cnt {
                if !removed[g] {
                    continue;
                }
                for &cg in &dag.consumers[8 + g] {
                    let cgu = cg as usize;
                    if !removed[cgu] {
                        let add_a = if c.gates[cgu].op == Op::And { 1 } else { 0 };
                        if rem_ands + add_a <= max_rem_ands {
                            best_cands.push((50, cgu));
                        }
                    }
                }
            }
        }
        if best_cands.is_empty() {
            break;
        }
        best_cands.sort_by(|a, b| b.0.cmp(&a.0));
        let pick_n = best_cands.len().min(3);
        let nxt = best_cands[rng.usize(pick_n)].1;
        if !removed[nxt] {
            removed[nxt] = true;
            rem_count += 1;
            if c.gates[nxt].op == Op::And {
                rem_ands += 1;
            }
        }
    }

    if rem_count < 3 {
        return None;
    }

    // Mark all descendants of removed gates (`down`)
    let mut down = vec![false; total];
    for g in 0..g_cnt {
        let wi = 8 + g;
        let gt = c.gates[g];
        if removed[g] || down[gt.a as usize] || down[gt.b as usize] {
            down[wi] = true;
        }
    }

    // Identify required boundary wires & internal old helpers
    let mut reqs: Vec<ReqWire> = Vec::new();
    let mut old_helpers = TTMap::with_capacity(rem_count * 2 + 8);
    let mut tightened_any = false;
    for g in 0..g_cnt {
        if !removed[g] {
            continue;
        }
        let wi = 8 + g;
        let has_ext_cons = dag.consumers[wi].iter().any(|&cg| !removed[cg as usize]);
        if dag.is_output[wi] || has_ext_cons {
            let ext_and = dag.consumers[wi]
                .iter()
                .any(|&cg| !removed[cg as usize] && c.gates[cg as usize].op == Op::And);
            let pol_free = !dag.is_output[wi] && !ext_and;
            let mut rgd = dag.max_gd_allowed[wi];
            let path_len = (dag.gd[wi] as usize) + (dag.dist_gd[wi] as usize);
            if focus_critical && path_len > target_gd {
                let want = (dag.gd[wi] as usize).saturating_sub(1).max(1) as u16;
                if want < rgd {
                    rgd = want;
                    tightened_any = true;
                }
            }
            let (cv, _) = dag.vals[wi].canon();
            reqs.push(ReqWire {
                val: dag.vals[wi],
                canon: cv,
                old_wire: wi as u16,
                max_gd: rgd.min(250) as u8,
                max_ad: dag.max_ad_allowed[wi].min(250) as u8,
                pol_free,
            });
        } else {
            let (cv, _) = dag.vals[wi].canon();
            old_helpers.insert(cv, 1);
        }
    }

    if reqs.is_empty() || reqs.len() > 6 {
        return None;
    }

    // Surviving non-descendant wires form the exact free base!
    let max_req_gd = reqs.iter().map(|r| r.max_gd).max().unwrap_or(20);
    let max_req_ad = reqs.iter().map(|r| r.max_ad).max().unwrap_or(6);

    let mut base_old: Vec<u16> = Vec::with_capacity(total);
    let mut b_vals: Vec<TT> = Vec::with_capacity(total + 16);
    let mut b_gd: Vec<u8> = Vec::with_capacity(total + 16);
    let mut b_ad: Vec<u8> = Vec::with_capacity(total + 16);
    let mut b_exact = TTMap::with_capacity(total + 32);
    let mut b_canon = TTMap::with_capacity(total + 32);

    for w in 0..total {
        if !down[w] && !dag.vals[w].is_const() && (dag.gd[w] as u8) <= max_req_gd && (dag.ad[w] as u8) <= max_req_ad {
            let idx = b_vals.len() as u32;
            let v = dag.vals[w];
            let (cv, _) = v.canon();
            base_old.push(w as u16);
            b_vals.push(v);
            b_gd.push(dag.gd[w] as u8);
            b_ad.push(dag.ad[w] as u8);
            b_exact.insert(v, idx);
            b_canon.insert(cv, idx);
        }
    }
    let init_blen = b_vals.len();

    // Precompute PairMap256 for XOR/XNOR pairs and (if rem_ands > 0) AND pairs
    let est = (init_blen * init_blen) / 2;
    let mut xor_pairs = PairMap256::with_capacity(est.min(16384));
    let mut and_pairs = PairMap256::with_capacity(if rem_ands > 0 { est.min(16384) } else { 32 });

    for a in 0..init_blen {
        let da = b_gd[a];
        if da >= max_req_gd {
            continue;
        }
        let aa = b_ad[a];
        let va = b_vals[a];
        for b in (a + 1)..init_blen {
            let ngd = da.max(b_gd[b]) + 1;
            if ngd > max_req_gd {
                continue;
            }
            let nad_l = aa.max(b_ad[b]);
            if nad_l <= max_req_ad {
                let (cx, _) = va.xor(b_vals[b]).canon();
                if !cx.is_const() && b_canon.get(cx).is_none() {
                    xor_pairs.insert_min(cx, nad_l, ngd, a as u16, b as u16);
                }
            }
            if rem_ands > 0 {
                let nad_a = nad_l + 1;
                if nad_a <= max_req_ad {
                    let av = va.and(b_vals[b]);
                    if !av.is_const() && b_exact.get(av).is_none() {
                        and_pairs.insert_min(av, nad_a, ngd, a as u16, b as u16);
                    }
                }
            }
        }
    }

    // Try budgets: (rem_count - 1, rem_ands), optional (rem_count, rem_ands - 1) if rem_ands > 0, (rem_count, rem_ands), (rem_count + 1)
    let mut plans: Vec<(usize, usize, bool)> = Vec::new();
    if rem_ands > 0 && reqs.len() <= rem_count {
        plans.push((rem_count, rem_ands - 1, false)); // DROP AN AND GATE!!
    }
    if rem_count > 1 && reqs.len() <= rem_count - 1 {
        plans.push((rem_count - 1, rem_ands, false)); // DROP A GATE!!
    }
    if allow_equal && reqs.len() <= rem_count {
        plans.push((rem_count, rem_ands, !tightened_any));
    }
    if allow_plus1 && reqs.len() <= rem_count + 1 {
        plans.push((rem_count + 1, rem_ands, !tightened_any));
    }

    for (b_lim, a_lim, req_nov) in plans {
        let mut bv = b_vals.clone();
        let mut bgd = b_gd.clone();
        let mut bad = b_ad.clone();
        let mut bex = b_exact.clone();
        let mut bca = b_canon.clone();
        let mut xp = xor_pairs.clone();
        let mut ap = and_pairs.clone();
        let mut added: Vec<SGate> = Vec::with_capacity(b_lim);
        let mut solved: Vec<Option<(u16, bool)>> = vec![None; reqs.len()];
        let rem_idx: Vec<usize> = (0..reqs.len()).collect();
        let mut nodes_left = 120usize;

        if sbox_bnb_solve(
            &mut bv,
            &mut bgd,
            &mut bad,
            &mut bex,
            &mut bca,
            &mut xp,
            &mut ap,
            &mut added,
            &reqs,
            &mut solved,
            &rem_idx,
            b_lim,
            a_lim,
            &old_helpers,
            req_nov,
            false,
            &mut nodes_left,
            rng,
        ) {
            // Reconstruct complete circuit with exact polarity flipping on surviving linear consumers!
            let mut old_to_new = vec![u16::MAX; total];
            let mut flipped = vec![false; total];
            for i in 0..8 {
                old_to_new[i] = i as u16;
            }
            let mut out_gates: Vec<SGate> = Vec::with_capacity(g_cnt + 2);
            for g in 0..g_cnt {
                let wi = 8 + g;
                if !down[wi] {
                    let og = c.gates[g];
                    let na = old_to_new[og.a as usize];
                    let nb = old_to_new[og.b as usize];
                    let nw = (8 + out_gates.len()) as u16;
                    let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                    out_gates.push(SGate { op: og.op, a: pa, b: pb });
                    old_to_new[wi] = nw;
                }
            }
            let mut base_to_new = vec![u16::MAX; init_blen + added.len()];
            for bi in 0..init_blen {
                base_to_new[bi] = old_to_new[base_old[bi] as usize];
            }
            for (li, ag) in added.iter().enumerate() {
                let na = base_to_new[ag.a as usize];
                let nb = base_to_new[ag.b as usize];
                if na == u16::MAX || nb == u16::MAX || na == nb {
                    return None;
                }
                let nw = (8 + out_gates.len()) as u16;
                let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                out_gates.push(SGate { op: ag.op, a: pa, b: pb });
                base_to_new[init_blen + li] = nw;
            }
            for (i, rq) in reqs.iter().enumerate() {
                let (bidx, flp) = solved[i].unwrap();
                old_to_new[rq.old_wire as usize] = base_to_new[bidx as usize];
                flipped[rq.old_wire as usize] = flp;
            }
            let mut ok_re = true;
            for g in 0..g_cnt {
                let wi = 8 + g;
                if down[wi] && !removed[g] {
                    let og = c.gates[g];
                    let na = old_to_new[og.a as usize];
                    let nb = old_to_new[og.b as usize];
                    if na == u16::MAX || nb == u16::MAX || na == nb {
                        ok_re = false;
                        break;
                    }
                    let fa = flipped[og.a as usize];
                    let fb = flipped[og.b as usize];
                    let op = if og.op == Op::And {
                        if fa || fb {
                            ok_re = false;
                            break;
                        }
                        Op::And
                    } else if fa ^ fb {
                        og.op.flip_linear()
                    } else {
                        og.op
                    };
                    let nw = (8 + out_gates.len()) as u16;
                    let (pa, pb) = if na < nb { (na, nb) } else { (nb, na) };
                    out_gates.push(SGate { op, a: pa, b: pb });
                    old_to_new[wi] = nw;
                }
            }
            if !ok_re {
                continue;
            }
            let mut new_outs = [0u16; 8];
            for oi in 0..8 {
                let ow = c.outputs[oi] as usize;
                let nw = old_to_new[ow];
                if nw == u16::MAX || flipped[ow] {
                    ok_re = false;
                    break;
                }
                new_outs[oi] = nw;
            }
            if !ok_re {
                continue;
            }
            let cand = SBoxCircuit { gates: out_gates, outputs: new_outs }
                .compact(spec)
                .reparent_min_depth(spec, cap_ad);
            if let Ok(m) = cand.verify(spec) {
                if m.ands <= cap_a && m.and_depth <= cap_ad && m.gate_depth <= cap_gd {
                    return Some(cand);
                }
            }
        }
    }
    None
}

struct SharedSBox {
    /// 4D Pareto archive keyed by (A, AD, GD) -> best G circuit
    pareto: BTreeMap<(usize, usize, usize), SBoxCircuit>,
    best_pot: SPotential,
    best_circ: SBoxCircuit,
    elite: Vec<SBoxCircuit>,
    pull_mode: bool,
    cap_a: usize,
    cap_ad: usize,
    cap_g: usize,
    cap_gd: usize,
}

impl SharedSBox {
    #[allow(clippy::too_many_arguments)]
    fn register(
        &mut self,
        c: SBoxCircuit,
        spec: &SBoxSpec,
        target_gd: usize,
        out_path: &Path,
        t0: Instant,
        moves: u64,
        tag: &str,
    ) -> bool {
        let m = match c.verify(spec) {
            Ok(v) => v,
            Err(_) => return false,
        };
        let mut improved = false;
        // Check 4D Pareto dominance across entire archive
        let dominated = self
            .pareto
            .iter()
            .any(|(&(pa, pad, pgd), pc)| pa <= m.ands && pad <= m.and_depth && pgd <= m.gate_depth && pc.gates.len() <= m.gates);
        if !dominated {
            let to_rm: Vec<(usize, usize, usize)> = self
                .pareto
                .iter()
                .filter(|(&(pa, pad, pgd), pc)| pa >= m.ands && pad >= m.and_depth && pgd >= m.gate_depth && pc.gates.len() >= m.gates)
                .map(|(&k, _)| k)
                .collect();
            for k in to_rm {
                self.pareto.remove(&k);
            }
            self.pareto.insert((m.ands, m.and_depth, m.gate_depth), c.clone());
            improved = true;
            println!(
                "[SBOX-RECORD t={:.2}s moves={} {}] NEW A={} AD={} G={} GD={} (XOR={} XNOR={})",
                t0.elapsed().as_secs_f64(),
                moves,
                tag,
                m.ands,
                m.and_depth,
                m.gates,
                m.gate_depth,
                m.xors,
                m.xnors
            );
            let stem = out_path.file_stem().and_then(|s| s.to_str()).unwrap_or("sbox");
            let pf = out_path.with_file_name(format!("{}_a{}_ad{}_g{}_gd{}.slp", stem, m.ands, m.and_depth, m.gates, m.gate_depth));
            let _ = c.save_slp(
                &pf,
                &format!("SBox A={} AD={} G={} GD={} XOR={} XNOR={} via {}", m.ands, m.and_depth, m.gates, m.gate_depth, m.xors, m.xnors, tag),
            );
        }

        if m.ands <= self.cap_a && m.and_depth <= self.cap_ad && m.gates <= self.cap_g && m.gate_depth <= self.cap_gd {
            let pot = eval_spot(&c, target_gd);
            if spot_key(pot, self.pull_mode) < spot_key(self.best_pot, self.pull_mode) {
                let old = self.best_pot;
                self.best_pot = pot;
                self.best_circ = c.clone();
                if pot.gates < old.gates || pot.gate_depth < old.gate_depth || pot.ands < old.ands || pot.outs_above < old.outs_above {
                    println!(
                        "[SBOX-GRAD t={:.2}s moves={} {}] A={} AD={} G={} GD={} outs>{}={} sumD={}",
                        t0.elapsed().as_secs_f64(),
                        moves,
                        tag,
                        pot.ands,
                        pot.and_depth,
                        pot.gates,
                        pot.gate_depth,
                        target_gd,
                        pot.outs_above,
                        pot.sum_out_gd
                    );
                }
                let _ = c.save_slp(
                    out_path,
                    &format!("SBox best A={} AD={} G={} GD={}", m.ands, m.and_depth, m.gates, m.gate_depth),
                );
                improved = true;
            }
        }
        if improved && m.ands <= self.cap_a && m.and_depth <= self.cap_ad && m.gates <= self.cap_g && m.gate_depth <= self.cap_gd {
            self.elite.push(c);
            if self.elite.len() > 24 {
                self.elite.remove(0);
            }
        }
        improved
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_parallel_sbox(
    spec: Arc<SBoxSpec>,
    initial_pool: Vec<SBoxCircuit>,
    out_path: &Path,
    dur: Duration,
    threads: usize,
    cap_a: usize,
    cap_ad: usize,
    cap_g: usize,
    cap_gd: usize,
    target_gd: usize,
    kmax: usize,
    pull_mode: bool,
) {
    let t0 = Instant::now();
    let total_moves = Arc::new(AtomicU64::new(0));
    let novel_accepts = Arc::new(AtomicU64::new(0));
    let stop = Arc::new(AtomicBool::new(false));

    let first = initial_pool[0].compact(&spec).reparent_min_depth(&spec, cap_ad);
    let first_pot = eval_spot(&first, target_gd);
    let shared = Arc::new(Mutex::new(SharedSBox {
        pareto: BTreeMap::new(),
        best_pot: first_pot,
        best_circ: first.clone(),
        elite: vec![first],
        pull_mode,
        cap_a,
        cap_ad,
        cap_g,
        cap_gd,
    }));

    {
        let mut s = shared.lock().unwrap();
        for c in &initial_pool {
            let cr = c.compact(&spec).reparent_min_depth(&spec, cap_ad);
            s.register(cr, &spec, target_gd, out_path, t0, 0, "seed");
        }
    }

    let out_arc = Arc::new(out_path.to_path_buf());
    let mut handles = Vec::new();

    for tid in 0..threads {
        let spec_c = Arc::clone(&spec);
        let shared_c = Arc::clone(&shared);
        let stop_c = Arc::clone(&stop);
        let moves_c = Arc::clone(&total_moves);
        let acc_c = Arc::clone(&novel_accepts);
        let out_c = Arc::clone(&out_arc);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0xA5A5_5A5A_1234_5678u64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let focus_role = tid % 2 == 0;

            let adopt = |rng: &mut Rng| -> SBoxCircuit {
                let s = shared_c.lock().unwrap();
                if !s.elite.is_empty() && rng.usize(3) == 0 {
                    s.elite[rng.usize(s.elite.len())].clone()
                } else {
                    s.best_circ.clone()
                }
            };

            let mut cur = adopt(&mut rng);
            let mut cur_pot = eval_spot(&cur, target_gd);
            let mut best_local = cur_pot;
            let mut tabu: HashSet<u64> = HashSet::with_capacity(1024);
            tabu.insert(sbox_sig(&cur, &spec_c));
            let mut stale = 0usize;
            let mut local_moves = 0u64;

            while !stop_c.load(Ordering::Relaxed) {
                local_moves += 1;
                if local_moves % 64 == 0 {
                    moves_c.fetch_add(64, Ordering::Relaxed);
                }

                let dag = build_rich_sdag(&cur, &spec_c, cap_ad, cap_gd, target_gd);
                let in_kick = stale > 70 && (stale % 110) < 35 && cur_pot.gates <= best_local.gates + 1;
                let allow_p1 = if pull_mode {
                    cur_pot.gates < cap_g || in_kick
                } else {
                    in_kick
                };
                let mv = rng.usize(12);

                let cand_opt: Option<(&str, SBoxCircuit)> = if mv <= 2 {
                    try_sbox_assoc(&cur, &spec_c, &dag, &mut rng, cap_ad, cap_gd, target_gd, &tabu, allow_p1)
                        .map(|c| ("assoc", c))
                } else if mv <= 4 {
                    try_sbox_gauge_shift(&cur, &spec_c, &dag, &mut rng, cap_ad, cap_gd, target_gd, &tabu)
                        .map(|c| ("gauge", c))
                } else if mv <= 8 {
                    // Pure-linear MFFC + Shared-Hub Window Resynthesis (ultra-fast!)
                    let k = 4 + rng.usize(kmax.saturating_sub(3).max(1));
                    let foc = focus_role || rng.usize(2) == 0;
                    try_sbox_mffc_window(
                        &cur,
                        &spec_c,
                        &dag,
                        &mut rng,
                        cap_a,
                        cap_ad,
                        cap_gd,
                        target_gd,
                        k,
                        true,
                        foc,
                        true,
                        allow_p1,
                    )
                    .map(|c| ("lin-mffc", c))
                } else {
                    // Mixed {AND, XOR, XNOR} MFFC Window Resynthesis (crosses AND boundaries!)
                    let k = 4 + rng.usize(kmax.saturating_sub(4).max(1).min(5));
                    let foc = focus_role || rng.usize(2) == 0;
                    try_sbox_mffc_window(
                        &cur,
                        &spec_c,
                        &dag,
                        &mut rng,
                        cap_a,
                        cap_ad,
                        cap_gd,
                        target_gd,
                        k,
                        false,
                        foc,
                        true,
                        allow_p1,
                    )
                    .map(|c| ("mix-mffc", c))
                };

                if let Some((tag, cand)) = cand_opt {
                    let pot = eval_spot(&cand, target_gd);
                    let sig = sbox_sig(&cand, &spec_c);
                    let is_new = !tabu.contains(&sig);

                    let in_caps = pot.ands <= cap_a
                        && pot.and_depth <= cap_ad
                        && pot.gates <= cap_g + if in_kick { 1 } else { 0 }
                        && pot.gate_depth <= cap_gd;
                    let accept = if !in_caps {
                        false
                    } else if pull_mode {
                        spot_key(pot, true) < spot_key(cur_pot, true)
                            || (is_new
                                && pot.ands <= cap_a
                                && pot.gates <= cap_g
                                && pot.gate_depth <= cur_pot.gate_depth
                                && pot.outs_above <= cur_pot.outs_above + 1)
                            || (in_kick
                                && is_new
                                && pot.ands <= cap_a
                                && pot.gates <= cap_g + 1
                                && (pot.gate_depth < cur_pot.gate_depth || pot.outs_above < cur_pot.outs_above))
                    } else {
                        spot_key(pot, false) < spot_key(cur_pot, false)
                            || (is_new && pot.ands <= cur_pot.ands && pot.gates <= cur_pot.gates)
                            || (in_kick && is_new && pot.ands <= best_local.ands && pot.gates <= best_local.gates + 1)
                    };

                    if accept {
                        if is_new {
                            tabu.insert(sig);
                            if tabu.len() > 4096 {
                                tabu.clear();
                                tabu.insert(sig);
                            }
                            acc_c.fetch_add(1, Ordering::Relaxed);
                        }
                        let improved_best = spot_key(pot, pull_mode) < spot_key(best_local, pull_mode);
                        cur = cand;
                        cur_pot = pot;
                        if improved_best || pot.gates < best_local.gates || pot.gate_depth < best_local.gate_depth || pot.ands < best_local.ands {
                            if improved_best {
                                best_local = pot;
                                stale = 0;
                            }
                            let tot = moves_c.load(Ordering::Relaxed) + (local_moves % 64);
                            shared_c
                                .lock()
                                .unwrap()
                                .register(cur.clone(), &spec_c, target_gd, &out_c, t0, tot, tag);
                        } else {
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                } else {
                    stale += 1;
                }

                if stale >= 350 {
                    stale = 0;
                    cur = adopt(&mut rng);
                    cur_pot = eval_spot(&cur, target_gd);
                    best_local = cur_pot;
                    tabu.clear();
                    tabu.insert(sbox_sig(&cur, &spec_c));
                }
            }
            moves_c.fetch_add(local_moves % 64, Ordering::Relaxed);
        }));
    }

    thread::sleep(dur);
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let s = shared.lock().unwrap();
    println!(
        "=== SBOX-OPT DONE ({:.2}s, {} moves, {} novel_accepts) ===",
        t0.elapsed().as_secs_f64(),
        total_moves.load(Ordering::Relaxed),
        novel_accepts.load(Ordering::Relaxed)
    );
    println!("Best potential: {:?}", s.best_pot);
    println!("4D Pareto archive:");
    for (&(a, ad, gd), pc) in &s.pareto {
        println!("  A={} AD={} G={} GD={}", a, ad, pc.gates.len(), gd);
    }
}
