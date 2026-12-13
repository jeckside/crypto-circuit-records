use std::collections::BinaryHeap;
use std::fs;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub rows_bits: Vec<u128>,
}

pub fn load_matrix(path: &Path) -> Result<Matrix, String> {
    let txt = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut lines = txt.lines().map(|l| l.trim()).filter(|l| !l.is_empty() && !l.starts_with('#'));
    let header = lines.next().ok_or("Empty matrix file")?;
    let parts: Vec<&str> = header.split_whitespace().collect();
    if parts.len() != 2 {
        return Err(format!("Bad header: {}", header));
    }
    let rows: usize = parts[0].parse().map_err(|_| "bad rows")?;
    let cols: usize = parts[1].parse().map_err(|_| "bad cols")?;
    if cols > 128 {
        return Err(format!("cols={} > 128 unsupported", cols));
    }
    let mut rows_bits = Vec::with_capacity(rows);
    for l in lines {
        let mut mask: u128 = 0;
        let bytes = l.as_bytes();
        if bytes.len() == cols {
            for (j, &b) in bytes.iter().enumerate() {
                if b == b'1' {
                    mask |= 1u128 << j;
                }
            }
        } else {
            for (j, tok) in l.split_whitespace().enumerate() {
                if tok == "1" {
                    mask |= 1u128 << j;
                }
            }
        }
        rows_bits.push(mask);
    }
    if rows_bits.len() != rows {
        return Err(format!("Row count mismatch: {} vs {}", rows_bits.len(), rows));
    }
    Ok(Matrix { rows, cols, rows_bits })
}

pub fn transpose_matrix(m: &Matrix) -> Matrix {
    let mut rows_bits = vec![0u128; m.cols];
    for i in 0..m.rows {
        let row = m.rows_bits[i];
        for j in 0..m.cols {
            if (row >> j) & 1 != 0 {
                rows_bits[j] |= 1u128 << i;
            }
        }
    }
    Matrix {
        rows: m.cols,
        cols: m.rows,
        rows_bits,
    }
}

/// Fast open-addressing hash map for u128 -> u32 (zero SipHash overhead).
#[derive(Clone)]
pub struct FastMap {
    keys: Vec<u128>,
    vals: Vec<u32>,
    mask: usize,
}

impl FastMap {
    #[inline]
    pub fn with_capacity(cap: usize) -> Self {
        let sz = (cap * 2 + 16).next_power_of_two();
        Self {
            keys: vec![0u128; sz],
            vals: vec![0u32; sz],
            mask: sz - 1,
        }
    }

    #[inline]
    fn hash(k: u128) -> usize {
        let lo = k as u64;
        let hi = (k >> 64) as u64;
        let mut x = lo ^ hi.wrapping_mul(0x9E3779B97F4A7C15);
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
        (x ^ (x >> 31)) as usize
    }

    #[inline]
    pub fn clear(&mut self) {
        self.keys.fill(0);
    }

    /// Note: key 0 is forbidden (all circuit wire values are nonzero).
    #[inline]
    pub fn insert(&mut self, k: u128, v: u32) {
        debug_assert!(k != 0);
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == 0 || cur == k {
                unsafe {
                    *self.keys.get_unchecked_mut(idx) = k;
                    *self.vals.get_unchecked_mut(idx) = v;
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn get(&self, k: u128) -> Option<u32> {
        if k == 0 {
            return None;
        }
        let mut idx = Self::hash(k) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == k {
                return Some(unsafe { *self.vals.get_unchecked(idx) });
            }
            if cur == 0 {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

#[derive(Clone, Debug)]
pub struct Circuit {
    pub n_in: usize,
    pub gates: Vec<(u16, u16)>, // wire (n_in + g) = wire[a] ^ wire[b], a < b < n_in + g
    pub outputs: Vec<u16>,      // wire index for each output y_0..y_{m-1}
}

impl Circuit {
    #[inline]
    pub fn eval_values_and_depths(&self) -> (Vec<u128>, Vec<u16>) {
        let total = self.n_in + self.gates.len();
        let mut vals = vec![0u128; total];
        let mut depths = vec![0u16; total];
        for i in 0..self.n_in {
            vals[i] = 1u128 << i;
        }
        for (g, &(a, b)) in self.gates.iter().enumerate() {
            let wi = self.n_in + g;
            vals[wi] = vals[a as usize] ^ vals[b as usize];
            depths[wi] = depths[a as usize].max(depths[b as usize]) + 1;
        }
        (vals, depths)
    }

    pub fn max_output_depth(&self) -> usize {
        let (_, depths) = self.eval_values_and_depths();
        self.outputs.iter().map(|&o| depths[o as usize] as usize).max().unwrap_or(0)
    }

    pub fn verify(&self, mat: &Matrix) -> Result<(usize, usize), String> {
        if self.n_in != mat.cols {
            return Err(format!("n_in {} != mat.cols {}", self.n_in, mat.cols));
        }
        if self.outputs.len() != mat.rows {
            return Err(format!("outputs {} != mat.rows {}", self.outputs.len(), mat.rows));
        }
        let total = self.n_in + self.gates.len();
        let mut vals = vec![0u128; total];
        let mut depths = vec![0u16; total];
        for i in 0..self.n_in {
            vals[i] = 1u128 << i;
        }
        for (g, &(a, b)) in self.gates.iter().enumerate() {
            let wi = self.n_in + g;
            if a as usize >= wi || b as usize >= wi || a == b {
                return Err(format!("Invalid gate {}: ({}, {}) at wire {}", g, a, b, wi));
            }
            vals[wi] = vals[a as usize] ^ vals[b as usize];
            depths[wi] = depths[a as usize].max(depths[b as usize]) + 1;
        }
        let mut max_d = 0usize;
        for (r, &ow) in self.outputs.iter().enumerate() {
            if ow as usize >= total {
                return Err(format!("Output {} wire {} out of range", r, ow));
            }
            if vals[ow as usize] != mat.rows_bits[r] {
                return Err(format!("Row {} mismatch", r));
            }
            max_d = max_d.max(depths[ow as usize] as usize);
        }
        Ok((self.gates.len(), max_d))
    }

    /// Deduplicate identical wire values and eliminate dead gates via backward reachability.
    pub fn compact(&self, mat: &Matrix) -> Circuit {
        let total = self.n_in + self.gates.len();
        let (vals, depths) = self.eval_values_and_depths();

        // Map each value to the shallowest wire computing it
        let mut best_wire = FastMap::with_capacity(total + 16);
        let mut best_d = vec![u16::MAX; total];
        let mut canon = vec![0u16; total];
        for i in 0..total {
            let v = vals[i];
            if v == 0 {
                canon[i] = 0;
                continue;
            }
            if let Some(prev) = best_wire.get(v) {
                let p = prev as usize;
                if depths[i] < depths[p] {
                    best_wire.insert(v, i as u32);
                    canon[i] = i as u16;
                    best_d[i] = depths[i];
                } else {
                    canon[i] = p as u16;
                }
            } else {
                best_wire.insert(v, i as u32);
                canon[i] = i as u16;
                best_d[i] = depths[i];
            }
        }

        // First rewrite gates to use canonical shallowest earlier wires when valid
        let mut rw_gates = Vec::with_capacity(self.gates.len());
        let mut first_wire = FastMap::with_capacity(total + 16);
        for i in 0..self.n_in {
            first_wire.insert(1u128 << i, i as u32);
        }
        let mut old_to_mid = vec![0u16; total];
        for i in 0..self.n_in {
            old_to_mid[i] = i as u16;
        }
        for (g, &(a, b)) in self.gates.iter().enumerate() {
            let wi = self.n_in + g;
            let v = vals[wi];
            if v == 0 {
                continue;
            }
            if let Some(ex) = first_wire.get(v) {
                old_to_mid[wi] = ex as u16;
            } else {
                let na = old_to_mid[a as usize];
                let nb = old_to_mid[b as usize];
                let (u, w) = if na < nb { (na, nb) } else { (nb, na) };
                let new_idx = (self.n_in + rw_gates.len()) as u16;
                rw_gates.push((u, w));
                first_wire.insert(v, new_idx as u32);
                old_to_mid[wi] = new_idx;
            }
        }

        let mut mid_outputs = Vec::with_capacity(mat.rows);
        for r in 0..mat.rows {
            if let Some(w) = first_wire.get(mat.rows_bits[r]) {
                mid_outputs.push(w as u16);
            } else {
                mid_outputs.push(old_to_mid[self.outputs[r] as usize]);
            }
        }

        // Backward liveness from mid_outputs
        let mid_total = self.n_in + rw_gates.len();
        let mut live = vec![false; mid_total];
        for &o in &mid_outputs {
            live[o as usize] = true;
        }
        for g in (0..rw_gates.len()).rev() {
            let wi = self.n_in + g;
            if live[wi] {
                let (a, b) = rw_gates[g];
                live[a as usize] = true;
                live[b as usize] = true;
            }
        }

        let mut remap = vec![0u16; mid_total];
        for i in 0..self.n_in {
            remap[i] = i as u16;
        }
        let mut new_gates = Vec::with_capacity(rw_gates.len());
        for g in 0..rw_gates.len() {
            let wi = self.n_in + g;
            if live[wi] {
                let (a, b) = rw_gates[g];
                let na = remap[a as usize];
                let nb = remap[b as usize];
                let (u, w) = if na < nb { (na, nb) } else { (nb, na) };
                remap[wi] = (self.n_in + new_gates.len()) as u16;
                new_gates.push((u, w));
            }
        }
        let new_outputs: Vec<u16> = mid_outputs.iter().map(|&o| remap[o as usize]).collect();
        Circuit {
            n_in: self.n_in,
            gates: new_gates,
            outputs: new_outputs,
        }
    }

    /// EXACT minimum-depth DAG reconstruction over the EXACT SAME wire value set V.
    /// Provably finds the minimum possible circuit depth achievable using only the values in `self`!
    pub fn reparent_min_depth(&self, mat: &Matrix) -> Circuit {
        let (vals, _) = self.eval_values_and_depths();
        let mut pool: Vec<u128> = Vec::with_capacity(self.gates.len());
        let mut seen = FastMap::with_capacity(self.n_in + self.gates.len() + 16);
        for i in 0..self.n_in {
            seen.insert(1u128 << i, i as u32);
        }
        for g in 0..self.gates.len() {
            let v = vals[self.n_in + g];
            if v != 0 && seen.get(v).is_none() {
                seen.insert(v, (self.n_in + pool.len()) as u32);
                pool.push(v);
            }
        }

        // Level-by-level exact closure: assigned_vals holds wires already placed by increasing depth
        let mut assigned_vals: Vec<u128> = Vec::with_capacity(self.n_in + pool.len());
        let mut assigned_map = FastMap::with_capacity(self.n_in + pool.len() + 16);
        for i in 0..self.n_in {
            let v = 1u128 << i;
            assigned_vals.push(v);
            assigned_map.insert(v, i as u32);
        }

        let mut remaining: Vec<u128> = pool;
        let mut new_gates: Vec<(u16, u16)> = Vec::with_capacity(remaining.len());
        let mut prev_level_start = 0usize;
        let mut prev_level_end = self.n_in;

        while !remaining.is_empty() {
            let mut next_level: Vec<(u128, u16, u16)> = Vec::new();
            let mut still_rem: Vec<u128> = Vec::new();
            for &v in &remaining {
                let mut found: Option<(u16, u16)> = None;
                // To be placed at current depth L, at least one parent must come from level L-1
                for idx_a in prev_level_start..prev_level_end {
                    let va = assigned_vals[idx_a];
                    let need = v ^ va;
                    if let Some(idx_b) = assigned_map.get(need) {
                        let a = idx_a as u16;
                        let b = idx_b as u16;
                        if a != b {
                            found = Some(if a < b { (a, b) } else { (b, a) });
                            break;
                        }
                    }
                }
                if let Some((a, b)) = found {
                    next_level.push((v, a, b));
                } else {
                    still_rem.push(v);
                }
            }
            if next_level.is_empty() {
                // Fallback: shouldn't happen for valid circuit, return self
                return self.clone();
            }
            prev_level_start = assigned_vals.len();
            for (v, a, b) in next_level {
                let wid = assigned_vals.len() as u32;
                assigned_vals.push(v);
                assigned_map.insert(v, wid);
                new_gates.push((a, b));
            }
            prev_level_end = assigned_vals.len();
            remaining = still_rem;
        }

        let mut new_outputs = Vec::with_capacity(mat.rows);
        for r in 0..mat.rows {
            if let Some(w) = assigned_map.get(mat.rows_bits[r]) {
                new_outputs.push(w as u16);
            } else {
                return self.clone();
            }
        }
        let c = Circuit {
            n_in: self.n_in,
            gates: new_gates,
            outputs: new_outputs,
        };
        c.compact(mat)
    }

    /// Exact Algebraic Circuit Dualization (Transposition Principle):
    /// Given a circuit for an m x n matrix M (with G gates), constructs an exact circuit
    /// for M^T (n x m) using exact Huffman min-depth fanout trees.
    /// For square matrices (m == n) with all inputs live, produces <= G gates and often LOWER depth!
    pub fn dualize_square(&self, mat: &Matrix) -> Circuit {
        let m = mat.rows;
        let n = mat.cols;
        let g_cnt = self.gates.len();
        let total = n + g_cnt;

        // Dual circuit has m inputs (u_0..u_{m-1} at wires 0..m-1, depth 0)
        // Each primal wire w accumulates a list of dual wire indices (and their depths) to be XORed together.
        let mut accum: Vec<Vec<(u16, u16)>> = vec![Vec::new(); total]; // (dual_wire, depth)
        for j in 0..m {
            let ow = self.outputs[j] as usize;
            accum[ow].push((j as u16, 0u16));
        }

        let mut dual_gates: Vec<(u16, u16)> = Vec::with_capacity(g_cnt + m);
        let mut dual_depths: Vec<u16> = vec![0u16; m];

        // Helper: combine list of (wire, depth) into a single dual wire using Huffman min-depth XOR tree
        let combine = |items: &[(u16, u16)],
                       dual_gates: &mut Vec<(u16, u16)>,
                       dual_depths: &mut Vec<u16>,
                       m_in: usize|
         -> Option<(u16, u16)> {
            if items.is_empty() {
                return None;
            }
            if items.len() == 1 {
                return Some(items[0]);
            }
            // Min-heap by depth (negated via Reverse)
            let mut heap: BinaryHeap<(std::cmp::Reverse<u16>, u16)> = BinaryHeap::new();
            for &(w, d) in items {
                heap.push((std::cmp::Reverse(d), w));
            }
            while heap.len() > 1 {
                let (std::cmp::Reverse(d1), w1) = heap.pop().unwrap();
                let (std::cmp::Reverse(d2), w2) = heap.pop().unwrap();
                if w1 == w2 {
                    // Self-cancellation! Drop both!
                    continue;
                }
                let (a, b) = if w1 < w2 { (w1, w2) } else { (w2, w1) };
                let nw = (m_in + dual_gates.len()) as u16;
                let nd = d1.max(d2) + 1;
                dual_gates.push((a, b));
                dual_depths.push(nd);
                heap.push((std::cmp::Reverse(nd), nw));
            }
            heap.pop().map(|(std::cmp::Reverse(d), w)| (w, d))
        };

        // Traverse primal gates in reverse topological order
        for g in (0..g_cnt).rev() {
            let wi = n + g;
            let items = std::mem::take(&mut accum[wi]);
            if let Some((sw, sd)) = combine(&items, &mut dual_gates, &mut dual_depths, m) {
                let (pa, pb) = self.gates[g];
                accum[pa as usize].push((sw, sd));
                accum[pb as usize].push((sw, sd));
            }
        }

        // Combine dual signals at each primal input i = 0..n-1 -> dual output z_i
        let mut dual_outputs = Vec::with_capacity(n);
        for i in 0..n {
            let items = std::mem::take(&mut accum[i]);
            if let Some((zw, _)) = combine(&items, &mut dual_gates, &mut dual_depths, m) {
                dual_outputs.push(zw);
            } else {
                // Zero row in M^T shouldn't occur for non-degenerate cipher matrices
                dual_outputs.push(0);
            }
        }

        Circuit {
            n_in: m,
            gates: dual_gates,
            outputs: dual_outputs,
        }
    }
}

pub fn load_slp(path: &Path, n_in: usize) -> Result<Circuit, String> {
    let txt = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut name_to_id: std::collections::HashMap<String, u16> = std::collections::HashMap::new();
    for i in 0..n_in {
        name_to_id.insert(format!("x{}", i), i as u16);
    }
    let mut gates: Vec<(u16, u16)> = Vec::new();
    let mut out_map: Vec<(usize, u16)> = Vec::new();

    for (lineno, raw) in txt.lines().enumerate() {
        let line = raw.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        if let Some((lhs_raw, rhs_raw)) = line.split_once('=') {
            let lhs = lhs_raw.trim();
            let rhs = rhs_raw.trim();
            if let Some((a_raw, b_raw)) = rhs.split_once('^') {
                let a = *name_to_id
                    .get(a_raw.trim())
                    .ok_or_else(|| format!("Line {}: unknown wire {}", lineno + 1, a_raw.trim()))?;
                let b = *name_to_id
                    .get(b_raw.trim())
                    .ok_or_else(|| format!("Line {}: unknown wire {}", lineno + 1, b_raw.trim()))?;
                let wid = (n_in + gates.len()) as u16;
                let (u, v) = if a < b { (a, b) } else { (b, a) };
                gates.push((u, v));
                name_to_id.insert(lhs.to_string(), wid);
            } else if let Some(rest) = lhs.strip_prefix('y') {
                let idx: usize = rest.parse().map_err(|_| format!("Bad output {}", lhs))?;
                let src = *name_to_id
                    .get(rhs)
                    .ok_or_else(|| format!("Line {}: unknown output src {}", lineno + 1, rhs))?;
                out_map.push((idx, src));
            }
        }
    }
    out_map.sort_by_key(|&(idx, _)| idx);
    let outputs: Vec<u16> = out_map.into_iter().map(|(_, w)| w).collect();
    Ok(Circuit { n_in, gates, outputs })
}

pub fn save_slp(c: &Circuit, path: &Path, comment: &str) -> Result<(), String> {
    let mut out = String::new();
    out.push_str(&format!("# {}\n", comment));
    out.push_str(&format!("# inputs={} outputs={} gates={} depth={}\n", c.n_in, c.outputs.len(), c.gates.len(), c.max_output_depth()));
    let wname = |w: u16| -> String {
        if (w as usize) < c.n_in {
            format!("x{}", w)
        } else {
            format!("t{}", (w as usize) - c.n_in)
        }
    };
    for (g, &(a, b)) in c.gates.iter().enumerate() {
        out.push_str(&format!("t{} = {} ^ {}\n", g, wname(a), wname(b)));
    }
    for (i, &ow) in c.outputs.iter().enumerate() {
        out.push_str(&format!("y{} = {}\n", i, wname(ow)));
    }
    if let Some(parent) = path.parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(path, out).map_err(|e| e.to_string())
}
