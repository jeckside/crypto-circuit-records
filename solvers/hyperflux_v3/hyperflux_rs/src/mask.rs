use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

/// Compile-time generic bitmask (u64 fast-path for n <= 64, u128 for 65..128).
pub trait Mask:
    Copy
    + Clone
    + Eq
    + Ord
    + std::hash::Hash
    + std::fmt::Debug
    + std::ops::BitXor<Output = Self>
    + std::ops::BitXorAssign
    + std::ops::BitOr<Output = Self>
    + std::ops::BitOrAssign
    + std::ops::BitAnd<Output = Self>
    + Send
    + Sync
    + 'static
{
    const ZERO: Self;
    const MAX_BITS: usize;
    fn bit(i: usize) -> Self;
    fn is_zero(self) -> bool;
    fn popcnt(self) -> u32;
    fn min_depth_lb(self) -> u16;
    fn trailing_zeros_u32(self) -> u32;
    fn clear_lsb(self) -> Self;
    fn hash64(self) -> u64;
    #[allow(dead_code)]
    fn from_u128(v: u128) -> Self;
    #[allow(dead_code)]
    fn to_u128(self) -> u128;
}

impl Mask for u64 {
    const ZERO: Self = 0;
    const MAX_BITS: usize = 64;
    #[inline(always)]
    fn bit(i: usize) -> Self {
        1u64 << i
    }
    #[inline(always)]
    fn is_zero(self) -> bool {
        self == 0
    }
    #[inline(always)]
    fn popcnt(self) -> u32 {
        self.count_ones()
    }
    #[inline(always)]
    fn min_depth_lb(self) -> u16 {
        let w = self.count_ones();
        if w <= 1 {
            0
        } else {
            (32 - (w - 1).leading_zeros()) as u16
        }
    }
    #[inline(always)]
    fn trailing_zeros_u32(self) -> u32 {
        self.trailing_zeros()
    }
    #[inline(always)]
    fn clear_lsb(self) -> Self {
        self & self.wrapping_sub(1)
    }
    #[inline(always)]
    fn hash64(self) -> u64 {
        let mut x = self.wrapping_mul(0x9E3779B97F4A7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
        x ^ (x >> 31)
    }
    #[inline(always)]
    fn from_u128(v: u128) -> Self {
        v as u64
    }
    #[inline(always)]
    fn to_u128(self) -> u128 {
        self as u128
    }
}

impl Mask for u128 {
    const ZERO: Self = 0;
    const MAX_BITS: usize = 128;
    #[inline(always)]
    fn bit(i: usize) -> Self {
        1u128 << i
    }
    #[inline(always)]
    fn is_zero(self) -> bool {
        self == 0
    }
    #[inline(always)]
    fn popcnt(self) -> u32 {
        self.count_ones()
    }
    #[inline(always)]
    fn min_depth_lb(self) -> u16 {
        let w = self.count_ones();
        if w <= 1 {
            0
        } else {
            (32 - (w - 1).leading_zeros()) as u16
        }
    }
    #[inline(always)]
    fn trailing_zeros_u32(self) -> u32 {
        self.trailing_zeros()
    }
    #[inline(always)]
    fn clear_lsb(self) -> Self {
        self & self.wrapping_sub(1)
    }
    #[inline(always)]
    fn hash64(self) -> u64 {
        let lo = self as u64;
        let hi = (self >> 64) as u64;
        let mut x = lo ^ hi.wrapping_mul(0x9E3779B97F4A7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
        x ^ (x >> 31)
    }
    #[inline(always)]
    fn from_u128(v: u128) -> Self {
        v
    }
    #[inline(always)]
    fn to_u128(self) -> u128 {
        self
    }
}

#[derive(Clone, Debug)]
pub struct Rng(pub u64);

impl Rng {
    #[inline(always)]
    pub fn new(seed: u64) -> Self {
        let mut s = seed ^ 0x9E3779B97F4A7C15;
        if s == 0 {
            s = 0xD6E8FEB86659FD93;
        }
        Self(s)
    }
    #[inline(always)]
    pub fn next_u64(&mut self) -> u64 {
        // SplitMix64 / xorshift64*
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    #[inline(always)]
    pub fn usize(&mut self, n: usize) -> usize {
        if n <= 1 {
            0
        } else {
            (self.next_u64() as usize) % n
        }
    }
    #[inline(always)]
    pub fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }
    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.usize(i + 1);
            slice.swap(i, j);
        }
    }
}

/// Ultra-fast flat open-addressing map M -> u16 (linear probing, zero-key sentinel = 0).
#[derive(Clone)]
pub struct FlatIdMap<M: Mask> {
    keys: Vec<M>,
    vals: Vec<u16>,
    mask: usize,
    len: usize,
}

impl<M: Mask> FlatIdMap<M> {
    pub fn with_capacity(cap: usize) -> Self {
        let sz = (cap.max(8) * 3).next_power_of_two();
        Self {
            keys: vec![M::ZERO; sz],
            vals: vec![u16::MAX; sz],
            mask: sz - 1,
            len: 0,
        }
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn clear(&mut self) {
        self.keys.fill(M::ZERO);
        self.len = 0;
    }

    fn grow(&mut self) {
        let new_sz = (self.mask + 1) * 2;
        let mut nw = Self {
            keys: vec![M::ZERO; new_sz],
            vals: vec![u16::MAX; new_sz],
            mask: new_sz - 1,
            len: 0,
        };
        for i in 0..self.keys.len() {
            let k = self.keys[i];
            if !k.is_zero() {
                nw.insert(k, self.vals[i]);
            }
        }
        *self = nw;
    }

    #[inline(always)]
    pub fn get(&self, k: M) -> Option<u16> {
        if k.is_zero() {
            return None;
        }
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == k {
                return Some(unsafe { *self.vals.get_unchecked(idx) });
            }
            if cur.is_zero() {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    pub fn insert(&mut self, k: M, v: u16) -> Option<u16> {
        if k.is_zero() {
            return None;
        }
        if (self.len + 1) * 10 >= (self.mask + 1) * 6 {
            self.grow();
        }
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur.is_zero() {
                unsafe {
                    *self.keys.get_unchecked_mut(idx) = k;
                    *self.vals.get_unchecked_mut(idx) = v;
                }
                self.len += 1;
                return None;
            }
            if cur == k {
                let old = unsafe { *self.vals.get_unchecked(idx) };
                unsafe {
                    *self.vals.get_unchecked_mut(idx) = v;
                }
                return Some(old);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Back-shift deletion (no tombstones -> constant O(1) lookup forever!).
    #[inline(always)]
    pub fn remove(&mut self, k: M) -> Option<u16> {
        if k.is_zero() {
            return None;
        }
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur.is_zero() {
                return None;
            }
            if cur == k {
                let old = unsafe { *self.vals.get_unchecked(idx) };
                self.len -= 1;
                // Back-shift cluster
                let mut hole = idx;
                let mut scan = (idx + 1) & self.mask;
                loop {
                    let sk = unsafe { *self.keys.get_unchecked(scan) };
                    if sk.is_zero() {
                        unsafe {
                            *self.keys.get_unchecked_mut(hole) = M::ZERO;
                        }
                        break;
                    }
                    let home = (sk.hash64() as usize) & self.mask;
                    let dist_scan = scan.wrapping_sub(home) & self.mask;
                    let dist_hole = hole.wrapping_sub(home) & self.mask;
                    if dist_hole < dist_scan {
                        unsafe {
                            *self.keys.get_unchecked_mut(hole) = sk;
                            *self.vals.get_unchecked_mut(hole) = *self.vals.get_unchecked(scan);
                        }
                        hole = scan;
                    }
                    scan = (scan + 1) & self.mask;
                }
                return Some(old);
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// O(1) 1-cycle clear open-addressing Mask set using epoch stamps (ZERO memset in hot loop!).
#[derive(Clone)]
pub struct EpochMaskSet<M: Mask> {
    keys: Vec<M>,
    stamps: Vec<u32>,
    epoch: u32,
    mask: usize,
    len: usize,
}

impl<M: Mask> EpochMaskSet<M> {
    pub fn with_capacity(cap: usize) -> Self {
        let sz = (cap.max(32) * 3).next_power_of_two();
        Self {
            keys: vec![M::ZERO; sz],
            stamps: vec![0; sz],
            epoch: 1,
            mask: sz - 1,
            len: 0,
        }
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub fn clear(&mut self) {
        self.len = 0;
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.stamps.fill(0);
            self.epoch = 1;
        }
    }

    fn grow(&mut self) {
        let new_sz = (self.mask + 1) * 2;
        let new_mask = new_sz - 1;
        let mut nkeys = vec![M::ZERO; new_sz];
        let mut nstamps = vec![0u32; new_sz];
        let ep = self.epoch;
        for i in 0..self.keys.len() {
            if self.stamps[i] == ep {
                let k = self.keys[i];
                let mut idx = (k.hash64() as usize) & new_mask;
                while nstamps[idx] == 1 {
                    idx = (idx + 1) & new_mask;
                }
                nkeys[idx] = k;
                nstamps[idx] = 1;
            }
        }
        self.keys = nkeys;
        self.stamps = nstamps;
        self.epoch = 1;
        self.mask = new_mask;
    }

    #[inline(always)]
    pub fn contains(&self, k: M) -> bool {
        if self.len == 0 || k.is_zero() {
            return false;
        }
        let ep = self.epoch;
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let st = unsafe { *self.stamps.get_unchecked(idx) };
            if st != ep {
                return false;
            }
            if unsafe { *self.keys.get_unchecked(idx) } == k {
                return true;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Returns `true` if newly inserted, `false` if already present.
    #[inline(always)]
    pub fn insert(&mut self, k: M) -> bool {
        if k.is_zero() {
            return false;
        }
        if (self.len + 1) * 10 >= (self.mask + 1) * 6 {
            self.grow();
        }
        let ep = self.epoch;
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let st = unsafe { *self.stamps.get_unchecked(idx) };
            if st != ep {
                unsafe {
                    *self.stamps.get_unchecked_mut(idx) = ep;
                    *self.keys.get_unchecked_mut(idx) = k;
                }
                self.len += 1;
                return true;
            }
            if unsafe { *self.keys.get_unchecked(idx) } == k {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

#[derive(Clone)]
pub struct Matrix<M: Mask> {
    pub rows: usize,
    pub cols: usize,
    pub row_masks: Vec<M>,
}

impl<M: Mask> Matrix<M> {
    pub fn load(path: &Path) -> Result<Self, String> {
        let f = File::open(path).map_err(|e| e.to_string())?;
        let r = BufReader::new(f);
        let mut lines: Vec<String> = Vec::new();
        for l in r.lines() {
            let s = l.map_err(|e| e.to_string())?;
            let t = s.trim();
            if !t.is_empty() && !t.starts_with('#') && !t.starts_with('%') {
                lines.push(t.to_string());
            }
        }
        if lines.is_empty() {
            return Err("Empty matrix file".into());
        }
        let mut idx = 0;
        if lines[0] == "1" {
            idx = 1;
        }
        let clean0 = lines[idx].replace(['[', ']', ','], " ");
        let t0: Vec<&str> = clean0.split_whitespace().collect();
        let (m_rows, n_cols, data_start) =
            if t0.len() == 2 && t0.iter().all(|x| x.chars().all(|c| c.is_ascii_digit())) {
                (t0[0].parse::<usize>().unwrap(), t0[1].parse::<usize>().unwrap(), idx + 1)
            } else {
                let nc = if t0.len() == 1 { t0[0].len() } else { t0.len() };
                (lines.len() - idx, nc, idx)
            };
        if n_cols > M::MAX_BITS {
            return Err(format!("Matrix cols {} exceeds Mask width {}", n_cols, M::MAX_BITS));
        }
        let mut row_masks = Vec::with_capacity(m_rows);
        for ln in &lines[data_start..data_start + m_rows] {
            let clean = ln.replace(['[', ']', ','], " ");
            let toks: Vec<&str> = clean.split_whitespace().collect();
            let bits: String = if toks.len() == 1 && toks[0].len() == n_cols {
                toks[0].to_string()
            } else {
                toks.concat()
            };
            if bits.len() != n_cols {
                return Err(format!("Row width mismatch: {} != {}", bits.len(), n_cols));
            }
            let mut mask = M::ZERO;
            for (j, ch) in bits.bytes().enumerate() {
                if ch == b'1' {
                    mask |= M::bit(j);
                }
            }
            row_masks.push(mask);
        }
        Ok(Matrix {
            rows: m_rows,
            cols: n_cols,
            row_masks,
        })
    }

    pub fn transpose(&self) -> Matrix<M> {
        assert!(self.rows <= M::MAX_BITS);
        let mut t = vec![M::ZERO; self.cols];
        for (i, &rm) in self.row_masks.iter().enumerate() {
            let mut x = rm;
            while !x.is_zero() {
                let j = x.trailing_zeros_u32() as usize;
                t[j] |= M::bit(i);
                x = x.clear_lsb();
            }
        }
        Matrix {
            rows: self.cols,
            cols: self.rows,
            row_masks: t,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Circuit {
    pub n_in: usize,
    pub gates: Vec<(u16, u16)>,
    pub outputs: Vec<u16>,
}

impl Circuit {
    pub fn load_any(path: &Path, n_in: usize, m_out: usize) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        // Detect NCFF (.circ.txt)
        if text.contains("begin SLP") {
            let mut wire_id: HashMap<String, u16> = HashMap::new();
            let mut in_names: Vec<String> = Vec::new();
            let mut out_names: Vec<String> = Vec::new();
            let mut gates: Vec<(u16, u16)> = Vec::new();
            let mut in_slp = false;
            for raw in text.lines() {
                let line = raw.split('%').next().unwrap_or("").trim();
                if line.is_empty() {
                    continue;
                }
                if let Some(rest) = line.strip_prefix("Inputs:") {
                    for tok in rest.split_whitespace() {
                        expand_range(tok, &mut in_names)?;
                    }
                    for (idx, nm) in in_names.iter().enumerate() {
                        wire_id.insert(nm.clone(), idx as u16);
                    }
                    continue;
                }
                if let Some(rest) = line.strip_prefix("Outputs:") {
                    for tok in rest.split_whitespace() {
                        expand_range(tok, &mut out_names)?;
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
                if toks.len() == 4 && toks[0].eq_ignore_ascii_case("XOR") {
                    let a = *wire_id.get(toks[2]).ok_or_else(|| format!("undef {}", toks[2]))?;
                    let b = *wire_id.get(toks[3]).ok_or_else(|| format!("undef {}", toks[3]))?;
                    let wid = (in_names.len() + gates.len()) as u16;
                    gates.push(if a < b { (a, b) } else { (b, a) });
                    wire_id.insert(toks[1].to_string(), wid);
                } else if toks.len() == 3
                    && (toks[0].eq_ignore_ascii_case("COPY") || toks[0].eq_ignore_ascii_case("BUF"))
                {
                    let a = *wire_id.get(toks[2]).ok_or_else(|| format!("undef {}", toks[2]))?;
                    wire_id.insert(toks[1].to_string(), a);
                }
            }
            if in_names.len() != n_in || out_names.len() != m_out {
                return Err(format!("NCFF dim mismatch {}x{} vs {}x{}", out_names.len(), in_names.len(), m_out, n_in));
            }
            let mut outputs = Vec::with_capacity(m_out);
            for nm in &out_names {
                outputs.push(*wire_id.get(nm).ok_or_else(|| format!("missing output {}", nm))?);
            }
            return Ok(Circuit { n_in, gates, outputs });
        }

        // Plain .slp
        let mut wire_id: HashMap<String, u16> = HashMap::new();
        for i in 0..n_in {
            wire_id.insert(format!("x{}", i), i as u16);
        }
        let mut gates: Vec<(u16, u16)> = Vec::new();
        let mut out_map: HashMap<usize, u16> = HashMap::new();
        for raw in text.lines() {
            let line = raw.split('#').next().unwrap_or("").trim();
            if line.is_empty() || line.starts_with("INPUTS") {
                continue;
            }
            if let Some(rest) = line.strip_prefix("OUTPUTS") {
                for (oi, tok) in rest.split_whitespace().enumerate() {
                    out_map.insert(oi, *wire_id.get(tok).ok_or_else(|| format!("undef {}", tok))?);
                }
                continue;
            }
            if let Some((lhs_s, rhs_s)) = line.split_once('=') {
                let lhs = lhs_s.trim();
                let rhs = rhs_s.trim();
                let wid = if let Some((sa, sb)) = rhs.split_once('^').or_else(|| rhs.split_once(" XOR ")) {
                    let a = *wire_id.get(sa.trim()).ok_or_else(|| format!("undef {}", sa.trim()))?;
                    let b = *wire_id.get(sb.trim()).ok_or_else(|| format!("undef {}", sb.trim()))?;
                    let w = (n_in + gates.len()) as u16;
                    gates.push(if a < b { (a, b) } else { (b, a) });
                    w
                } else {
                    *wire_id.get(rhs).ok_or_else(|| format!("undef {}", rhs))?
                };
                wire_id.insert(lhs.to_string(), wid);
                if let Some(num) = lhs.strip_prefix('y') {
                    if let Ok(oi) = num.parse::<usize>() {
                        out_map.insert(oi, wid);
                    }
                }
            }
        }
        let mut outputs = Vec::with_capacity(m_out);
        for oi in 0..m_out {
            outputs.push(*out_map.get(&oi).ok_or_else(|| format!("missing y{}", oi))?);
        }
        Ok(Circuit { n_in, gates, outputs })
    }

    pub fn eval<M: Mask>(&self) -> (Vec<M>, Vec<u16>) {
        let total = self.n_in + self.gates.len();
        let mut vals = vec![M::ZERO; total];
        let mut depths = vec![0u16; total];
        for i in 0..self.n_in {
            vals[i] = M::bit(i);
        }
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            let w = self.n_in + gi;
            vals[w] = vals[a as usize] ^ vals[b as usize];
            depths[w] = depths[a as usize].max(depths[b as usize]) + 1;
        }
        (vals, depths)
    }

    pub fn verify<M: Mask>(&self, mat: &Matrix<M>) -> Result<(usize, usize), String> {
        if self.n_in != mat.cols || self.outputs.len() != mat.rows {
            return Err("Dimension mismatch".into());
        }
        let total = self.n_in + self.gates.len();
        let mut vals = vec![M::ZERO; total];
        let mut depths = vec![0u16; total];
        for i in 0..self.n_in {
            vals[i] = M::bit(i);
        }
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            let w = self.n_in + gi;
            if a as usize >= w || b as usize >= w || a == b {
                return Err(format!("Bad gate {} ({}, {})", gi, a, b));
            }
            vals[w] = vals[a as usize] ^ vals[b as usize];
            depths[w] = depths[a as usize].max(depths[b as usize]) + 1;
        }
        let mut max_d = 0usize;
        for (oi, &ow) in self.outputs.iter().enumerate() {
            if ow as usize >= total {
                return Err(format!("Output {} out of range", oi));
            }
            if vals[ow as usize] != mat.row_masks[oi] {
                return Err(format!("Output row {} mismatch", oi));
            }
            max_d = max_d.max(depths[ow as usize] as usize);
        }
        Ok((self.gates.len(), max_d))
    }

    pub fn compact<M: Mask>(&self) -> Circuit {
        let (vals, depths) = self.eval::<M>();
        let total = self.n_in + self.gates.len();
        // Deduplicate masks keeping shallowest
        let mut best: HashMap<M, (u16, u16)> = HashMap::with_capacity(total);
        for i in 0..self.n_in {
            best.insert(M::bit(i), (0, i as u16));
        }
        let mut remap = vec![0u16; total];
        for i in 0..self.n_in {
            remap[i] = i as u16;
        }
        let mut ng: Vec<(u16, u16)> = Vec::with_capacity(self.gates.len());
        let mut nd: Vec<u16> = vec![0; self.n_in];
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            let ra = remap[a as usize];
            let rb = remap[b as usize];
            let v = vals[self.n_in + gi];
            let d = nd[ra as usize].max(nd[rb as usize]) + 1;
            if v.is_zero() {
                remap[self.n_in + gi] = 0;
                continue;
            }
            if let Some(&(pd, pw)) = best.get(&v) {
                if pd <= d {
                    remap[self.n_in + gi] = pw;
                    continue;
                }
            }
            let nw = (self.n_in + ng.len()) as u16;
            ng.push(if ra < rb { (ra, rb) } else { (rb, ra) });
            nd.push(d);
            best.insert(v, (d, nw));
            remap[self.n_in + gi] = nw;
        }
        if self.outputs.iter().any(|&o| (o as usize) >= total) {
            return self.clone();
        }
        let nouts: Vec<u16> = self.outputs.iter().map(|&o| remap[o as usize]).collect();
        // DCE
        let ntot = self.n_in + ng.len();
        let mut used = vec![false; ntot];
        let mut stack = nouts.clone();
        for &o in &nouts {
            used[o as usize] = true;
        }
        while let Some(u) = stack.pop() {
            if (u as usize) >= self.n_in {
                let (a, b) = ng[(u as usize) - self.n_in];
                if !used[a as usize] {
                    used[a as usize] = true;
                    stack.push(a);
                }
                if !used[b as usize] {
                    used[b as usize] = true;
                    stack.push(b);
                }
            }
        }
        let mut live_gis: Vec<usize> = (0..ng.len()).filter(|&gi| used[self.n_in + gi]).collect();
        live_gis.sort_by_key(|&gi| (nd[self.n_in + gi], gi));
        let mut o2n = vec![0u16; ntot];
        for i in 0..self.n_in {
            o2n[i] = i as u16;
        }
        let mut fg: Vec<(u16, u16)> = Vec::with_capacity(live_gis.len());
        for gi in live_gis {
            let (a, b) = ng[gi];
            let na = o2n[a as usize];
            let nb = o2n[b as usize];
            o2n[self.n_in + gi] = (self.n_in + fg.len()) as u16;
            fg.push(if na < nb { (na, nb) } else { (nb, na) });
        }
        let fo: Vec<u16> = nouts.iter().map(|&o| o2n[o as usize]).collect();
        let _ = depths;
        Circuit {
            n_in: self.n_in,
            gates: fg,
            outputs: fo,
        }
    }

    /// Exact Generalized Rectangular Tellegen Transposition with Huffman min-depth merging!
    pub fn dualize_rectangular(&self) -> Circuit {
        let m_out = self.outputs.len();
        let g_cnt = self.gates.len();
        let total = self.n_in + g_cnt;
        let mut incoming: Vec<Vec<(u16, u16)>> = vec![Vec::new(); total];
        for (oi, &ow) in self.outputs.iter().enumerate() {
            if (ow as usize) < total {
                incoming[ow as usize].push((0, oi as u16));
            }
        }
        let mut dual_gates: Vec<(u16, u16)> = Vec::with_capacity(g_cnt + self.n_in);
        let reduce = |terms: &[(u16, u16)], dg: &mut Vec<(u16, u16)>| -> Option<(u16, u16)> {
            if terms.is_empty() {
                return None;
            }
            if terms.len() == 1 {
                return Some(terms[0]);
            }
            let mut heap: BinaryHeap<Reverse<(u16, u16)>> =
                terms.iter().map(|&x| Reverse(x)).collect();
            while heap.len() > 1 {
                let Reverse((da, wa)) = heap.pop().unwrap();
                let Reverse((db, wb)) = heap.pop().unwrap();
                let wid = (m_out + dg.len()) as u16;
                dg.push(if wa < wb { (wa, wb) } else { (wb, wa) });
                heap.push(Reverse((da.max(db) + 1, wid)));
            }
            Some(heap.pop().unwrap().0)
        };
        for gi in (0..g_cnt).rev() {
            let w = self.n_in + gi;
            if let Some((d, rw)) = reduce(&incoming[w], &mut dual_gates) {
                let (a, b) = self.gates[gi];
                incoming[a as usize].push((d, rw));
                incoming[b as usize].push((d, rw));
            }
        }
        let mut dual_outputs = Vec::with_capacity(self.n_in);
        for i in 0..self.n_in {
            let (_, rw) = reduce(&incoming[i], &mut dual_gates).unwrap_or((0, 0));
            dual_outputs.push(rw);
        }
        Circuit {
            n_in: m_out,
            gates: dual_gates,
            outputs: dual_outputs,
        }
    }

    pub fn save_slp(&self, path: &Path, comment: &str) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
        let mut f = File::create(path).map_err(|e| e.to_string())?;
        if !comment.is_empty() {
            writeln!(f, "# {}", comment).map_err(|e| e.to_string())?;
        }
        let wn = |w: u16| -> String {
            if (w as usize) < self.n_in {
                format!("x{}", w)
            } else {
                format!("t{}", (w as usize) - self.n_in)
            }
        };
        for (gi, &(a, b)) in self.gates.iter().enumerate() {
            writeln!(f, "t{} = {} ^ {}", gi, wn(a), wn(b)).map_err(|e| e.to_string())?;
        }
        for (oi, &ow) in self.outputs.iter().enumerate() {
            writeln!(f, "y{} = {}", oi, wn(ow)).map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

fn expand_range(tok: &str, out: &mut Vec<String>) -> Result<(), String> {
    if let Some((l, r)) = tok.split_once(':') {
        let pl = l.trim_end_matches(|c: char| c.is_ascii_digit());
        let pr = r.trim_end_matches(|c: char| c.is_ascii_digit());
        if pl != pr {
            return Err(format!("Bad range {}", tok));
        }
        let a: i32 = l[pl.len()..].parse().map_err(|_| format!("Bad range {}", tok))?;
        let b: i32 = r[pr.len()..].parse().map_err(|_| format!("Bad range {}", tok))?;
        let step = if b >= a { 1 } else { -1 };
        let mut k = a;
        loop {
            out.push(format!("{}{}", pl, k));
            if k == b {
                break;
            }
            k += step;
        }
    } else {
        out.push(tok.to_string());
    }
    Ok(())
}
