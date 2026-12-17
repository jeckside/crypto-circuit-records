//! Zero-NOT {AND, XOR, XNOR} 8-bit S-box circuit representation, exact 256/256 verifier,
//! fast topological compactor, and NCFF/SLP file I/O.

use crate::bits256::{Bits256, FlatMap256, MAX_WIRES};
use std::collections::HashMap;
use std::fs;
use std::path::Path;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
#[repr(u8)]
pub enum Op {
    And = 0,
    Xor = 1,
    Xnor = 2,
}

impl Op {
    #[inline(always)]
    pub fn eval(self, a: Bits256, b: Bits256) -> Bits256 {
        match self {
            Op::And => a.and(b),
            Op::Xor => a.xor(b),
            Op::Xnor => a.xnor(b),
        }
    }

    #[inline(always)]
    pub fn flip_linear(self) -> Op {
        match self {
            Op::Xor => Op::Xnor,
            Op::Xnor => Op::Xor,
            Op::And => panic!("Cannot polarity-flip AND gate"),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Op::And => "AND",
            Op::Xor => "XOR",
            Op::Xnor => "XNOR",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Gate {
    pub op: Op,
    pub a: u16,
    pub b: u16,
}

impl Gate {
    #[inline(always)]
    pub fn new(op: Op, a: u16, b: u16) -> Self {
        if a <= b {
            Self { op, a, b }
        } else {
            Self { op, a: b, b: a }
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Metrics {
    pub a: u16,
    pub ad: u16,
    pub g: u16,
    pub gd: u16,
    pub xor: u16,
    pub xnor: u16,
    pub dead: u16,
}

impl Metrics {
    #[inline(always)]
    pub fn dominates(&self, other: &Self) -> bool {
        self.a <= other.a
            && self.ad <= other.ad
            && self.g <= other.g
            && self.gd <= other.gd
            && (self.a, self.ad, self.g, self.gd) != (other.a, other.ad, other.g, other.gd)
    }

    #[inline(always)]
    pub fn dominates_or_eq(&self, other: &Self) -> bool {
        self.a <= other.a && self.ad <= other.ad && self.g <= other.g && self.gd <= other.gd
    }
}

#[derive(Clone)]
pub struct SboxSpec {
    pub name: String,
    pub in_tt: [Bits256; 8],
    pub out_tt: [Bits256; 8],
}

impl SboxSpec {
    pub fn from_table(name: String, table: [u8; 256]) -> Self {
        let mut in_tt = [Bits256::ZERO; 8];
        let mut out_tt = [Bits256::ZERO; 8];
        for x in 0..256usize {
            let y = table[x] as usize;
            for b in 0..8usize {
                if ((x >> (7 - b)) & 1) != 0 {
                    in_tt[b].set_bit(x);
                }
                if ((y >> (7 - b)) & 1) != 0 {
                    out_tt[b].set_bit(x);
                }
            }
        }
        Self { name, in_tt, out_tt }
    }

    /// Parse S-box JSON (`{"name": ..., "table": [256 ints]}` or `[256 ints]`).
    pub fn load_json(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("read {}: {}", path.display(), e))?;
        let mut name = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("sbox")
            .to_string();
        if let Some(pos) = text.find("\"name\"") {
            if let Some(colon) = text[pos..].find(':') {
                let rest = text[pos + colon + 1..].trim_start();
                if let Some(after_q) = rest.strip_prefix('"') {
                    if let Some(end_q) = after_q.find('"') {
                        name = after_q[..end_q].to_string();
                    }
                }
            }
        }
        let search_from = if let Some(tp) = text.find("\"table\"") {
            &text[tp..]
        } else {
            &text[..]
        };
        let lb = search_from.find('[').ok_or("Missing '[' in S-box JSON")?;
        let rb = search_from[lb..].find(']').ok_or("Missing ']' in S-box JSON")?;
        let body = &search_from[lb + 1..lb + rb];
        let mut nums = Vec::with_capacity(256);
        for tok in body.split(|c: char| !c.is_ascii_digit()) {
            if !tok.is_empty() {
                let v: usize = tok.parse().map_err(|e| format!("int parse: {}", e))?;
                if v >= 256 {
                    return Err(format!("S-box entry out of range: {}", v));
                }
                nums.push(v as u8);
            }
        }
        if nums.len() != 256 {
            return Err(format!("Expected 256 S-box entries, got {}", nums.len()));
        }
        let mut table = [0u8; 256];
        table.copy_from_slice(&nums);
        Ok(Self::from_table(name, table))
    }
}

#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Circuit {
    pub gates: Vec<Gate>,
    pub outs: [u16; 8],
}

fn expand_range(tok: &str) -> Result<Vec<String>, String> {
    if !tok.contains(':') {
        return Ok(vec![tok.to_string()]);
    }
    let parts: Vec<&str> = tok.split(':').collect();
    if parts.len() != 2 {
        return Err(format!("Bad range token {}", tok));
    }
    let split_pref = |s: &str| -> Result<(String, i32), String> {
        let idx = s
            .find(|c: char| c.is_ascii_digit())
            .ok_or_else(|| format!("No digits in {}", s))?;
        let n: i32 = s[idx..].parse().map_err(|e| format!("Bad num {}: {}", s, e))?;
        Ok((s[..idx].to_string(), n))
    };
    let (pl, a) = split_pref(parts[0])?;
    let (pr, b) = split_pref(parts[1])?;
    if pl != pr {
        return Err(format!("Prefix mismatch in {}", tok));
    }
    let mut out = Vec::new();
    if b >= a {
        for k in a..=b {
            out.push(format!("{}{}", pl, k));
        }
    } else {
        let mut k = a;
        while k >= b {
            out.push(format!("{}{}", pl, k));
            k -= 1;
        }
    }
    Ok(out)
}

impl Circuit {
    pub fn load_any(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("read {}: {}", path.display(), e))?;
        if text.contains("begin SLP") {
            let mut in_names: Vec<String> = Vec::new();
            let mut out_names: Vec<String> = Vec::new();
            let mut wire_id: HashMap<String, u16> = HashMap::new();
            let mut gates: Vec<Gate> = Vec::new();
            let mut in_slp = false;

            for raw in text.lines() {
                let line = raw.split('%').next().unwrap_or("").trim();
                if line.is_empty() {
                    continue;
                }
                if let Some(rest) = line.strip_prefix("Inputs:") {
                    for tok in rest.split_whitespace() {
                        in_names.extend(expand_range(tok)?);
                    }
                    for (idx, nm) in in_names.iter().enumerate() {
                        wire_id.insert(nm.clone(), idx as u16);
                    }
                    continue;
                }
                if let Some(rest) = line.strip_prefix("Outputs:") {
                    for tok in rest.split_whitespace() {
                        out_names.extend(expand_range(tok)?);
                    }
                    continue;
                }
                if line == "begin SLP" {
                    in_slp = true;
                    continue;
                }
                if line == "end SLP" {
                    in_slp = false;
                    continue;
                }
                if !in_slp {
                    continue;
                }
                let toks: Vec<&str> = line.split_whitespace().collect();
                if toks.is_empty() {
                    continue;
                }
                let op_u = toks[0].to_ascii_uppercase();
                match op_u.as_str() {
                    "AND" | "XOR" | "XNOR" if toks.len() == 4 => {
                        let (lhs, sa, sb) = (toks[1], toks[2], toks[3]);
                        if sa == "0" || sa == "1" || sb == "0" || sb == "1" {
                            return Err(format!("Constant input forbidden (#NOT=0): {}", line));
                        }
                        let a = *wire_id.get(sa).ok_or_else(|| format!("Unknown wire {}", sa))?;
                        let b = *wire_id.get(sb).ok_or_else(|| format!("Unknown wire {}", sb))?;
                        let op = match op_u.as_str() {
                            "AND" => Op::And,
                            "XOR" => Op::Xor,
                            _ => Op::Xnor,
                        };
                        let wid = (8 + gates.len()) as u16;
                        gates.push(Gate::new(op, a, b));
                        wire_id.insert(lhs.to_string(), wid);
                    }
                    "COPY" | "BUF" if toks.len() == 3 => {
                        let src = *wire_id.get(toks[2]).ok_or_else(|| format!("Unknown copy src {}", toks[2]))?;
                        wire_id.insert(toks[1].to_string(), src);
                    }
                    _ => return Err(format!("Unsupported op in NCFF: {}", line)),
                }
            }
            if in_names.len() != 8 || out_names.len() != 8 {
                return Err(format!("Expected 8x8 S-box, got {}x{}", in_names.len(), out_names.len()));
            }
            let mut outs = [0u16; 8];
            for i in 0..8 {
                outs[i] = *wire_id.get(&out_names[i]).ok_or_else(|| format!("Missing out {}", out_names[i]))?;
            }
            return Ok(Self { gates, outs });
        }

        // Plain .slp format
        let mut wire_id: HashMap<String, u16> = HashMap::new();
        for i in 0..8u16 {
            wire_id.insert(format!("x{}", i), i);
        }
        let mut gates: Vec<Gate> = Vec::new();
        let mut out_map: [Option<u16>; 8] = [None; 8];

        for raw in text.lines() {
            let line = raw.split('#').next().unwrap_or("").trim();
            if line.is_empty() || line.starts_with("INPUTS") {
                continue;
            }
            if let Some(rest) = line.strip_prefix("OUTPUTS") {
                for (oi, tok) in rest.split_whitespace().enumerate() {
                    if oi < 8 {
                        out_map[oi] = Some(*wire_id.get(tok).ok_or_else(|| format!("Unknown out {}", tok))?);
                    }
                }
                continue;
            }
            let Some((lhs_raw, rhs_raw)) = line.split_once('=') else {
                continue;
            };
            let lhs = lhs_raw.trim();
            let rhs = rhs_raw.trim();
            let mut matched = false;
            for (sym, op) in [
                ("~^", Op::Xnor),
                (" XNOR ", Op::Xnor),
                ("^", Op::Xor),
                (" XOR ", Op::Xor),
                ("&", Op::And),
                (" AND ", Op::And),
            ] {
                if let Some((sa_r, sb_r)) = rhs.split_once(sym) {
                    let sa = sa_r.trim();
                    let sb = sb_r.trim();
                    let a = *wire_id.get(sa).ok_or_else(|| format!("Unknown wire {}", sa))?;
                    let b = *wire_id.get(sb).ok_or_else(|| format!("Unknown wire {}", sb))?;
                    let wid = (8 + gates.len()) as u16;
                    gates.push(Gate::new(op, a, b));
                    wire_id.insert(lhs.to_string(), wid);
                    if let Some(num) = lhs.strip_prefix('y') {
                        if let Ok(oi) = num.parse::<usize>() {
                            if oi < 8 {
                                out_map[oi] = Some(wid);
                            }
                        }
                    }
                    matched = true;
                    break;
                }
            }
            if !matched {
                let src = *wire_id.get(rhs).ok_or_else(|| format!("Unknown alias {}", rhs))?;
                wire_id.insert(lhs.to_string(), src);
                if let Some(num) = lhs.strip_prefix('y') {
                    if let Ok(oi) = num.parse::<usize>() {
                        if oi < 8 {
                            out_map[oi] = Some(src);
                        }
                    }
                }
            }
        }
        let mut outs = [0u16; 8];
        for i in 0..8 {
            outs[i] = out_map[i].ok_or_else(|| format!("Missing output y{}", i))?;
        }
        Ok(Self { gates, outs })
    }

    pub fn verify(&self, spec: &SboxSpec) -> Result<Metrics, String> {
        let ng = self.gates.len();
        let tot = 8 + ng;
        if tot > MAX_WIRES {
            return Err(format!("Circuit exceeds MAX_WIRES ({} > {})", tot, MAX_WIRES));
        }
        let mut tts = vec![Bits256::ZERO; tot];
        let mut gds = vec![0u16; tot];
        let mut ads = vec![0u16; tot];
        tts[..8].copy_from_slice(&spec.in_tt);

        let mut c_and = 0u16;
        let mut c_xor = 0u16;
        let mut c_xnor = 0u16;
        for (gi, g) in self.gates.iter().enumerate() {
            let w = 8 + gi;
            let a = g.a as usize;
            let b = g.b as usize;
            if a >= w || b >= w || a == b {
                return Err(format!("Invalid gate {}: {:?} (w={})", gi, g, w));
            }
            tts[w] = g.op.eval(tts[a], tts[b]);
            gds[w] = gds[a].max(gds[b]) + 1;
            ads[w] = ads[a].max(ads[b]) + if g.op == Op::And { 1 } else { 0 };
            match g.op {
                Op::And => c_and += 1,
                Op::Xor => c_xor += 1,
                Op::Xnor => c_xnor += 1,
            }
        }
        let mut max_gd = 0u16;
        let mut max_ad = 0u16;
        for oi in 0..8 {
            let ow = self.outs[oi] as usize;
            if ow >= tot {
                return Err(format!("Output y{} out of bounds: {}", oi, ow));
            }
            if tts[ow] != spec.out_tt[oi] {
                return Err(format!("Output y{} truth table mismatch", oi));
            }
            max_gd = max_gd.max(gds[ow]);
            max_ad = max_ad.max(ads[ow]);
        }
        let mut used = vec![false; tot];
        let mut stack: Vec<usize> = Vec::with_capacity(tot);
        for &o in &self.outs {
            let ou = o as usize;
            if !used[ou] {
                used[ou] = true;
                stack.push(ou);
            }
        }
        while let Some(u) = stack.pop() {
            if u >= 8 {
                let g = self.gates[u - 8];
                for p in [g.a as usize, g.b as usize] {
                    if !used[p] {
                        used[p] = true;
                        stack.push(p);
                    }
                }
            }
        }
        let dead = (0..ng).filter(|&gi| !used[8 + gi]).count() as u16;
        Ok(Metrics {
            a: c_and,
            ad: max_ad,
            g: ng as u16,
            gd: max_gd,
            xor: c_xor,
            xnor: c_xnor,
            dead,
        })
    }

    /// Fast hash signature of the set of internal wire truth tables (for elite deduplication).
    pub fn sig64(&self, spec: &SboxSpec) -> u64 {
        let tot = 8 + self.gates.len();
        let mut tts = vec![Bits256::ZERO; tot];
        tts[..8].copy_from_slice(&spec.in_tt);
        let mut acc = (self.gates.len() as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        for (gi, g) in self.gates.iter().enumerate() {
            let v = g.op.eval(tts[g.a as usize], tts[g.b as usize]);
            tts[8 + gi] = v;
            acc ^= v.hash64().wrapping_add((g.op as u64) << 56);
        }
        acc
    }

    /// Deduplicate identical truth tables + dead-code elimination + topological level sort.
    pub fn compact(&self, spec: &SboxSpec) -> Self {
        let ng = self.gates.len();
        let mut tts = Vec::with_capacity(8 + ng);
        let mut gds = Vec::with_capacity(8 + ng);
        let mut ads = Vec::with_capacity(8 + ng);
        tts.extend_from_slice(&spec.in_tt);
        gds.resize(8, 0u16);
        ads.resize(8, 0u16);

        let mut best_tt: FlatMap256<(u16, u16, u16)> = FlatMap256::with_capacity(8 + ng + 16);
        for i in 0..8usize {
            best_tt.insert_overwrite(spec.in_tt[i], (0, 0, i as u16));
        }

        let mut remap = vec![0u16; 8 + ng];
        for i in 0..8 {
            remap[i] = i as u16;
        }
        let mut new_gates: Vec<Gate> = Vec::with_capacity(ng);
        for (gi, g) in self.gates.iter().enumerate() {
            let ra = remap[g.a as usize];
            let rb = remap[g.b as usize];
            if ra == rb {
                if g.op == Op::And {
                    remap[8 + gi] = ra;
                    continue;
                } else {
                    // Constant wire shouldn't occur in valid zero-NOT circuits; keep safe fallback
                    remap[8 + gi] = ra;
                    continue;
                }
            }
            let tt = g.op.eval(tts[ra as usize], tts[rb as usize]);
            let gd = gds[ra as usize].max(gds[rb as usize]) + 1;
            let ad = ads[ra as usize].max(ads[rb as usize]) + if g.op == Op::And { 1 } else { 0 };
            if let Some((pad, pgd, pwid)) = best_tt.get(tt) {
                if pad <= ad && pgd <= gd {
                    remap[8 + gi] = pwid;
                    continue;
                }
            }
            let wid = (8 + new_gates.len()) as u16;
            new_gates.push(Gate::new(g.op, ra, rb));
            tts.push(tt);
            gds.push(gd);
            ads.push(ad);
            // Update map if strictly better or absent
            match best_tt.get(tt) {
                Some((pad, pgd, _)) if pad <= ad && pgd <= gd => {}
                _ => best_tt.insert_overwrite(tt, (ad, gd, wid)),
            }
            remap[8 + gi] = wid;
        }
        let mut nouts = [0u16; 8];
        for i in 0..8 {
            nouts[i] = remap[self.outs[i] as usize];
        }

        // DCE
        let ntot = 8 + new_gates.len();
        let mut used = vec![false; ntot];
        let mut stack: Vec<usize> = Vec::with_capacity(ntot);
        for &o in &nouts {
            let ou = o as usize;
            if !used[ou] {
                used[ou] = true;
                stack.push(ou);
            }
        }
        while let Some(u) = stack.pop() {
            if u >= 8 {
                let g = new_gates[u - 8];
                for p in [g.a as usize, g.b as usize] {
                    if !used[p] {
                        used[p] = true;
                        stack.push(p);
                    }
                }
            }
        }

        let mut live_gis: Vec<usize> = (0..new_gates.len()).filter(|&gi| used[8 + gi]).collect();
        live_gis.sort_unstable_by_key(|&gi| (gds[8 + gi], ads[8 + gi], gi));
        let mut o2n = vec![u16::MAX; ntot];
        for i in 0..8 {
            o2n[i] = i as u16;
        }
        let mut fg = Vec::with_capacity(live_gis.len());
        for gi in live_gis {
            let g = new_gates[gi];
            let na = o2n[g.a as usize];
            let nb = o2n[g.b as usize];
            o2n[8 + gi] = (8 + fg.len()) as u16;
            fg.push(Gate::new(g.op, na, nb));
        }
        let mut fouts = [0u16; 8];
        for i in 0..8 {
            fouts[i] = o2n[nouts[i] as usize];
        }
        Self { gates: fg, outs: fouts }
    }

    /// Topologically sort an arbitrarily ordered gate list (returns None on cycle or self-loop),
    /// then compact and verify against `spec`!
    pub fn from_unsorted_and_verify(
        spec: &SboxSpec,
        gates: &[Gate],
        outs: [u16; 8],
    ) -> Option<(Self, Metrics)> {
        let ng = gates.len();
        let tot = 8 + ng;
        if tot > MAX_WIRES {
            return None;
        }
        // Only traverse wires reachable from `outs` using 3-color iterative DFS!
        // state: 0=unvisited, 1=on-stack (cycle!), 2=done
        let mut state = [0u8; MAX_WIRES];
        let mut order: Vec<u16> = Vec::with_capacity(ng);
        let mut stack: Vec<(u16, bool)> = Vec::with_capacity(ng + 16);

        for &o in &outs {
            let ou = o as usize;
            if ou >= tot {
                return None;
            }
            if ou >= 8 && state[ou] == 0 {
                stack.push((o, false));
                while let Some((u, expanded)) = stack.pop() {
                    let uu = u as usize;
                    if expanded {
                        state[uu] = 2;
                        order.push(u);
                        continue;
                    }
                    if state[uu] == 2 {
                        continue;
                    }
                    if state[uu] == 1 {
                        return None; // cycle!
                    }
                    state[uu] = 1;
                    stack.push((u, true));
                    let g = gates[uu - 8];
                    if g.a as usize >= tot || g.b as usize >= tot || g.a == g.b || g.a == u || g.b == u {
                        return None;
                    }
                    for p in [g.b, g.a] {
                        let pu = p as usize;
                        if pu >= 8 {
                            if state[pu] == 1 {
                                return None;
                            }
                            if state[pu] == 0 {
                                stack.push((p, false));
                            }
                        }
                    }
                }
            }
        }

        let mut wmap = [u16::MAX; MAX_WIRES];
        for i in 0..8 {
            wmap[i] = i as u16;
        }
        let mut sg = Vec::with_capacity(order.len());
        for old_w in order {
            let g = gates[old_w as usize - 8];
            let na = wmap[g.a as usize];
            let nb = wmap[g.b as usize];
            if na == nb || na == u16::MAX || nb == u16::MAX {
                return None;
            }
            wmap[old_w as usize] = (8 + sg.len()) as u16;
            sg.push(Gate::new(g.op, na, nb));
        }
        let mut souts = [0u16; 8];
        for i in 0..8 {
            let nw = wmap[outs[i] as usize];
            if nw == u16::MAX {
                return None;
            }
            souts[i] = nw;
        }
        let raw = Self { gates: sg, outs: souts };
        let comp = raw.compact(spec);
        match comp.verify(spec) {
            Ok(m) if m.dead == 0 => Some((comp, m)),
            _ => None,
        }
    }

    pub fn save_slp(&self, path: &Path, comment: &str) -> std::io::Result<()> {
        let wn = |w: u16| -> String {
            if w < 8 {
                format!("x{}", w)
            } else {
                format!("t{}", w - 8)
            }
        };
        let mut s = String::with_capacity(self.gates.len() * 26 + 256);
        if !comment.is_empty() {
            s.push_str(&format!("# {}\n", comment));
        }
        for (gi, g) in self.gates.iter().enumerate() {
            s.push_str(&format!("t{} = {} {} {}\n", gi, wn(g.a), g.op.name(), wn(g.b)));
        }
        for oi in 0..8 {
            s.push_str(&format!("y{} = {}\n", oi, wn(self.outs[oi])));
        }
        if let Some(p) = path.parent() {
            fs::create_dir_all(p)?;
        }
        fs::write(path, s)
    }

    pub fn save_ncff(&self, path: &Path, spec: &SboxSpec, provenance: &str) -> Result<Metrics, String> {
        let comp = self.compact(spec);
        let m = comp.verify(spec)?;
        if m.dead != 0 {
            return Err(format!("Refusing to save circuit with {} dead gates", m.dead));
        }
        let ng = comp.gates.len();
        let mut gds = vec![0u16; 8 + ng];
        for (gi, g) in comp.gates.iter().enumerate() {
            gds[8 + gi] = gds[g.a as usize].max(gds[g.b as usize]) + 1;
        }
        let mut wire_name: Vec<String> = vec![String::new(); 8 + ng];
        for i in 0..8 {
            wire_name[i] = format!("U{}", i);
        }
        let mut gate_out: HashMap<usize, usize> = HashMap::new();
        let mut alias_outs: Vec<(usize, usize)> = Vec::new();
        for oi in 0..8 {
            let ow = comp.outs[oi] as usize;
            if ow >= 8 && !gate_out.contains_key(&(ow - 8)) {
                gate_out.insert(ow - 8, oi);
            } else {
                alias_outs.push((oi, ow));
            }
        }
        let mut order: Vec<usize> = (0..ng).collect();
        order.sort_by_key(|&gi| (gds[8 + gi], gi));
        let mut t_idx = 0usize;
        for &gi in &order {
            if let Some(&oi) = gate_out.get(&gi) {
                wire_name[8 + gi] = format!("S{}", oi);
            } else {
                t_idx += 1;
                wire_name[8 + gi] = format!("t{}", t_idx);
            }
        }
        let cname = format!(
            "{}-a{}-ad{}-g{}-gd{}-xx{}-{}",
            spec.name,
            m.a,
            m.ad,
            m.g,
            m.gd,
            m.xor + m.xnor,
            m.xnor
        );
        let mut per_lvl = vec![0usize; m.gd as usize];
        for &gi in &order {
            per_lvl[(gds[8 + gi] - 1) as usize] += 1;
        }
        let per_lvl_s: Vec<String> = per_lvl.iter().map(|x| x.to_string()).collect();

        let mut lines: Vec<String> = Vec::with_capacity(ng + 32);
        lines.push("%NCFF-0.1-2026 (NIST Circuit File Format)".into());
        lines.push(String::new());
        lines.push("## File source".into());
        lines.push(format!("  % Found by: {}", provenance));
        lines.push(String::new());
        lines.push("## Index of circuits (circuitName numOutputs numInputs)".into());
        lines.push(format!(
            "  % {} 8 8   % {}; 8-bit S-box; zero-NOT {{AND, XOR, XNOR}}",
            cname, spec.name
        ));
        lines.push(String::new());
        lines.push("## Circuit".into());
        lines.push(format!("begin circuit {}", cname));
        lines.push(String::new());
        lines.push(format!(
            "  % Tally of gates ({}): {} AND; {} XOR; {} XNOR; 0 NOT",
            m.g, m.a, m.xor, m.xnor
        ));
        lines.push(format!("  % Multiplicative depth {}", m.ad));
        lines.push(format!("  % Gate depth {}", m.gd));
        lines.push(format!("  % Gates per gate level: {}", per_lvl_s.join(" ")));
        lines.push(String::new());
        lines.push("Inputs: U0:U7".into());
        lines.push("Outputs: S0:S7".into());
        if t_idx >= 2 {
            lines.push(format!("Internal: t1:t{}", t_idx));
        } else if t_idx == 1 {
            lines.push("Internal: t1".into());
        }
        lines.push("GateSyntax: GateName Output Inputs".into());
        lines.push(String::new());
        lines.push("begin SLP".into());
        let mut cur_l = 0u16;
        for &gi in &order {
            let lvl = gds[8 + gi];
            if lvl != cur_l {
                cur_l = lvl;
                lines.push(format!("%%%%%%%%%%%%%%%%%%%%%%%% Gate level {}", lvl));
            }
            let g = comp.gates[gi];
            lines.push(format!(
                "{} {} {} {}",
                g.op.name(),
                wire_name[8 + gi],
                wire_name[g.a as usize],
                wire_name[g.b as usize]
            ));
        }
        for (oi, ow) in alias_outs {
            lines.push(format!("COPY S{} {}", oi, wire_name[ow]));
        }
        lines.push("end SLP".into());
        lines.push("end circuit".into());
        lines.push(String::new());

        if let Some(p) = path.parent() {
            fs::create_dir_all(p).map_err(|e| format!("mkdir: {}", e))?;
        }
        fs::write(path, lines.join("\n")).map_err(|e| format!("write: {}", e))?;
        Ok(m)
    }
}
