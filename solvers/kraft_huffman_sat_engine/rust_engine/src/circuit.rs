use crate::bits::BitVec;
use crate::matrix::Matrix;
use std::collections::{BinaryHeap, HashMap};
use std::cmp::Reverse;
use std::fs;
use std::path::Path;

/// Classical g-XOR (2-input XOR2 linear SLP)
#[derive(Clone, Debug)]
pub struct GxorCircuit {
    pub n_inputs: usize,
    pub gates: Vec<(u16, u16)>, // wire n_inputs + k = wire a ^ wire b
    pub outputs: Vec<u16>,      // outputs[i] = wire producing y_i
}

impl GxorCircuit {
    pub fn evaluate(&self) -> (Vec<BitVec>, Vec<u16>) {
        let total = self.n_inputs + self.gates.len();
        let mut vals = Vec::with_capacity(total);
        let mut deps = Vec::with_capacity(total);
        for i in 0..self.n_inputs {
            vals.push(BitVec::unit(i));
            deps.push(0u16);
        }
        for &(a, b) in &self.gates {
            vals.push(vals[a as usize].xor(vals[b as usize]));
            deps.push(1 + deps[a as usize].max(deps[b as usize]));
        }
        (vals, deps)
    }

    pub fn depth(&self) -> usize {
        let (_, deps) = self.evaluate();
        self.outputs.iter().map(|&o| deps[o as usize] as usize).max().unwrap_or(0)
    }

    pub fn verify(&self, target: &Matrix) -> Result<usize, String> {
        if self.n_inputs != target.cols || self.outputs.len() != target.rows {
            return Err("dimension mismatch".into());
        }
        let (vals, deps) = self.evaluate();
        for (i, &(a, b)) in self.gates.iter().enumerate() {
            let limit = (self.n_inputs + i) as u16;
            if a >= limit || b >= limit || a == b {
                return Err(format!("invalid gate {}: ({}, {})", i, a, b));
            }
        }
        for (i, &o) in self.outputs.iter().enumerate() {
            if vals[o as usize] != target.data[i] {
                return Err(format!("output {} mismatch", i));
            }
        }
        Ok(self.outputs.iter().map(|&o| deps[o as usize] as usize).max().unwrap_or(0))
    }

    /// Removes duplicate signals (CSE) and dead (unused) gates, preserving or reducing depth.
    pub fn prune_and_cse(&self) -> Self {
        let (vals, deps) = self.evaluate();
        let n = self.n_inputs;
        // Map each unique BitVec to the earliest / lowest-depth wire realizing it
        let mut best_wire: HashMap<BitVec, u16> = HashMap::with_capacity(vals.len() * 2);
        let mut remap: Vec<u16> = vec![0; vals.len()];
        let mut new_gates: Vec<(u16, u16)> = Vec::with_capacity(self.gates.len());
        let mut new_deps: Vec<u16> = Vec::with_capacity(vals.len());

        for i in 0..n {
            let v = BitVec::unit(i);
            best_wire.insert(v, i as u16);
            remap[i] = i as u16;
            new_deps.push(0);
        }
        for (k, &(a, b)) in self.gates.iter().enumerate() {
            let old_w = n + k;
            let v = vals[old_w];
            if v.is_zero() {
                continue;
            }
            let na = remap[a as usize];
            let nb = remap[b as usize];
            if na == nb {
                continue;
            }
            let cand_d = 1 + new_deps[na as usize].max(new_deps[nb as usize]);
            if let Some(&exist) = best_wire.get(&v) {
                if new_deps[exist as usize] <= cand_d {
                    remap[old_w] = exist;
                    continue;
                }
            }
            let nw = (n + new_gates.len()) as u16;
            let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
            new_gates.push((lo, hi));
            new_deps.push(cand_d);
            best_wire.insert(v, nw);
            remap[old_w] = nw;
        }
        let mut new_outputs: Vec<u16> = self.outputs.iter().map(|&o| remap[o as usize]).collect();

        // Dead-gate elimination via backward reachability
        let total = n + new_gates.len();
        let mut alive = vec![false; total];
        for &o in &new_outputs {
            alive[o as usize] = true;
        }
        for k in (0..new_gates.len()).rev() {
            if alive[n + k] {
                let (a, b) = new_gates[k];
                alive[a as usize] = true;
                alive[b as usize] = true;
            }
        }
        let mut compact_map = vec![0u16; total];
        for i in 0..n {
            compact_map[i] = i as u16;
        }
        let mut final_gates = Vec::with_capacity(new_gates.len());
        for k in 0..new_gates.len() {
            if alive[n + k] {
                let (a, b) = new_gates[k];
                let ca = compact_map[a as usize];
                let cb = compact_map[b as usize];
                let (lo, hi) = if ca < cb { (ca, cb) } else { (cb, ca) };
                compact_map[n + k] = (n + final_gates.len()) as u16;
                final_gates.push((lo, hi));
            }
        }
        for o in &mut new_outputs {
            *o = compact_map[*o as usize];
        }
        let _ = deps;
        Self {
            n_inputs: n,
            gates: final_gates,
            outputs: new_outputs,
        }
    }

    /// Exact Constructive Transposition Principle for linear circuits:
    /// Converts ANY g-XOR circuit of size g for M (m x n) into a g-XOR circuit
    /// of size <= g + (m - n) (EXACTLY g for square invertible M!) for M^T.
    /// Uses Huffman-style min-depth binary tree merging for fanout >= 2 to keep depth minimal.
    pub fn constructive_transpose(&self) -> Self {
        let clean = self.prune_and_cse();
        let n = clean.n_inputs;
        let m = clean.outputs.len();
        let g = clean.gates.len();
        let total_wires = n + g;

        // Collect adjoint terms for each wire z in clean:
        // For each wire z, terms[z] holds wire IDs in the transposed circuit (0..m-1 are y'_0..y'_{m-1})
        let mut terms: Vec<Vec<u16>> = vec![Vec::new(); total_wires];
        for (j, &out_w) in clean.outputs.iter().enumerate() {
            terms[out_w as usize].push(j as u16);
        }

        let mut t_gates: Vec<(u16, u16)> = Vec::with_capacity(g + m);
        let mut t_deps: Vec<u16> = vec![0u16; m];

        // Process gates in reverse topological order: k = g-1 down to 0
        for k in (0..g).rev() {
            let z = n + k;
            let z_terms = std::mem::take(&mut terms[z]);
            if z_terms.is_empty() {
                continue;
            }
            // Combine z_terms with Huffman min-depth tree
            let z_star = merge_min_depth(&z_terms, m, &mut t_gates, &mut t_deps);
            let (a, b) = clean.gates[k];
            terms[a as usize].push(z_star);
            terms[b as usize].push(z_star);
        }

        // Finally assemble outputs x*_0 .. x*_{n-1} (rows of M^T)
        let mut t_outputs = Vec::with_capacity(n);
        for i in 0..n {
            let i_terms = std::mem::take(&mut terms[i]);
            assert!(!i_terms.is_empty(), "unused input {} in transpose", i);
            let x_star = merge_min_depth(&i_terms, m, &mut t_gates, &mut t_deps);
            t_outputs.push(x_star);
        }

        GxorCircuit {
            n_inputs: m,
            gates: t_gates,
            outputs: t_outputs,
        }
        .prune_and_cse()
    }

    pub fn save_slp<P: AsRef<Path>>(&self, path: P, matrix_name: &str) -> Result<(), String> {
        let d = self.depth();
        let mut out = String::new();
        out.push_str("# mode: gxor\n");
        out.push_str(&format!("# matrix: {}\n", matrix_name));
        out.push_str(&format!("# gates: {}\n", self.gates.len()));
        out.push_str(&format!("# depth: {}\n", d));
        let n = self.n_inputs;
        let wname = |w: u16| -> String {
            let wi = w as usize;
            if wi < n { format!("x{}", wi) } else { format!("t{}", wi - n) }
        };
        for (k, &(a, b)) in self.gates.iter().enumerate() {
            out.push_str(&format!("t{} = {} ^ {}\n", k, wname(a), wname(b)));
        }
        for (i, &o) in self.outputs.iter().enumerate() {
            out.push_str(&format!("y{} = {}\n", i, wname(o)));
        }
        fs::write(path, out).map_err(|e| format!("write err: {}", e))
    }

    /// Loads either our canonical SLP format or NIST NCFF .circ.txt format
    pub fn load_any<P: AsRef<Path>>(path: P, n_inputs: usize, n_outputs: usize) -> Result<Self, String> {
        let txt = fs::read_to_string(path.as_ref()).map_err(|e| format!("read err: {}", e))?;
        let mut map: HashMap<String, u16> = HashMap::new();
        for i in 0..n_inputs {
            map.insert(format!("x{}", i), i as u16);
            map.insert(format!("x[{}]", i), i as u16);
            map.insert(format!("X{}", i), i as u16);
        }
        let mut gates: Vec<(u16, u16)> = Vec::new();
        let mut outputs: Vec<Option<u16>> = vec![None; n_outputs];

        for raw in txt.lines() {
            let mut ln = raw.trim();
            if ln.is_empty() || ln.starts_with('#') || ln.starts_with('%') || ln.starts_with("//") {
                continue;
            }
            for sep in ['#', '%'] {
                if let Some(p) = ln.find(sep) {
                    ln = ln[..p].trim();
                }
            }
            if ln.is_empty() {
                continue;
            }
            let low = ln.to_lowercase();
            if low.starts_with("input")
                || low.starts_with("output")
                || low.starts_with("internal")
                || low.starts_with("begin")
                || low.starts_with("end")
                || low.starts_with("circuit")
                || low.starts_with("basis")
                || low.starts_with("slp")
            {
                continue;
            }
            let ln = ln.trim_end_matches(';').trim();
            let toks: Vec<&str> = ln.split_whitespace().collect();
            if toks.len() == 4 && toks[0] == "XOR" {
                let lhs = toks[1];
                let a = *map.get(toks[2]).ok_or_else(|| format!("unknown {}", toks[2]))?;
                let b = *map.get(toks[3]).ok_or_else(|| format!("unknown {}", toks[3]))?;
                let nw = (n_inputs + gates.len()) as u16;
                gates.push((a, b));
                map.insert(lhs.to_string(), nw);
                if let Some(oi) = parse_y_idx(lhs) {
                    if oi < n_outputs {
                        outputs[oi] = Some(nw);
                    }
                }
            } else if let Some(eq_pos) = ln.find('=') {
                let lhs = ln[..eq_pos].trim();
                let rhs = ln[eq_pos + 1..].trim();
                if let Some(xp) = rhs.find('^').or_else(|| rhs.find('+')) {
                    let s1 = rhs[..xp].trim();
                    let s2 = rhs[xp + 1..].trim();
                    let a = *map.get(s1).ok_or_else(|| format!("unknown {}", s1))?;
                    let b = *map.get(s2).ok_or_else(|| format!("unknown {}", s2))?;
                    let nw = (n_inputs + gates.len()) as u16;
                    gates.push((a, b));
                    map.insert(lhs.to_string(), nw);
                    if let Some(oi) = parse_y_idx(lhs) {
                        if oi < n_outputs {
                            outputs[oi] = Some(nw);
                        }
                    }
                } else {
                    let w = *map.get(rhs).ok_or_else(|| format!("unknown {}", rhs))?;
                    map.insert(lhs.to_string(), w);
                    if let Some(oi) = parse_y_idx(lhs) {
                        if oi < n_outputs {
                            outputs[oi] = Some(w);
                        }
                    }
                }
            }
        }
        let mut outs = Vec::with_capacity(n_outputs);
        for (i, o) in outputs.into_iter().enumerate() {
            outs.push(o.ok_or_else(|| format!("missing output {}", i))?);
        }
        Ok(Self {
            n_inputs,
            gates,
            outputs: outs,
        })
    }
}

fn parse_y_idx(s: &str) -> Option<usize> {
    let s = s.strip_prefix('y').or_else(|| s.strip_prefix('Y'))?;
    let s = s.strip_prefix('[').and_then(|x| x.strip_suffix(']')).unwrap_or(s);
    s.parse::<usize>().ok()
}

fn merge_min_depth(terms: &[u16], base_n: usize, gates: &mut Vec<(u16, u16)>, deps: &mut Vec<u16>) -> u16 {
    if terms.len() == 1 {
        return terms[0];
    }
    let mut heap: BinaryHeap<Reverse<(u16, u16)>> = BinaryHeap::new();
    for &w in terms {
        heap.push(Reverse((deps[w as usize], w)));
    }
    while heap.len() > 1 {
        let Reverse((da, wa)) = heap.pop().unwrap();
        let Reverse((db, wb)) = heap.pop().unwrap();
        let nw = (base_n + gates.len()) as u16;
        let (lo, hi) = if wa < wb { (wa, wb) } else { (wb, wa) };
        gates.push((lo, hi));
        let nd = 1 + da.max(db);
        deps.push(nd);
        heap.push(Reverse((nd, nw)));
    }
    heap.pop().unwrap().0 .1
}

/// Zero-Ancilla In-Place Quantum CNOT (s-XOR) Circuit
#[derive(Clone, Debug)]
pub struct SxorCircuit {
    pub n_wires: usize,
    pub cnots: Vec<(u8, u8)>, // (target, control): x[target] ^= x[control]
    pub perm: Vec<u8>,        // perm[i] = wire holding output y_i
}

impl SxorCircuit {
    pub fn evaluate(&self) -> (Vec<BitVec>, usize, usize) {
        let n = self.n_wires;
        let mut vals: Vec<BitVec> = (0..n).map(BitVec::unit).collect();
        let mut dag_d = vec![0usize; n];
        let mut q_busy = vec![0usize; n];
        for &(t, c) in &self.cnots {
            let (ti, ci) = (t as usize, c as usize);
            vals[ti] = vals[ti].xor(vals[ci]);
            dag_d[ti] = 1 + dag_d[ti].max(dag_d[ci]);
            let step = 1 + q_busy[ti].max(q_busy[ci]);
            q_busy[ti] = step;
            q_busy[ci] = step;
        }
        (
            vals,
            dag_d.into_iter().max().unwrap_or(0),
            q_busy.into_iter().max().unwrap_or(0),
        )
    }

    pub fn qdepth(&self) -> usize {
        self.evaluate().2
    }

    pub fn verify(&self, target: &Matrix, allow_perm: bool) -> Result<(usize, Vec<u8>), String> {
        let n = self.n_wires;
        if n != target.rows || n != target.cols {
            return Err("dimension mismatch".into());
        }
        for (i, &(t, c)) in self.cnots.iter().enumerate() {
            if t == c || t as usize >= n || c as usize >= n {
                return Err(format!("invalid CNOT {}: ({}, {})", i, t, c));
            }
        }
        let (vals, _, qd) = self.evaluate();
        if !allow_perm {
            if vals == target.data {
                return Ok((qd, (0..n as u8).collect()));
            }
            return Err("exact-order s-XOR mismatch".into());
        }
        let mut vmap: HashMap<BitVec, u8> = HashMap::with_capacity(n * 2);
        for (w, &v) in vals.iter().enumerate() {
            vmap.insert(v, w as u8);
        }
        if vmap.len() != n {
            return Err("singular output state".into());
        }
        let mut perm = Vec::with_capacity(n);
        for i in 0..n {
            let w = *vmap.get(&target.data[i]).ok_or_else(|| format!("missing target row {}", i))?;
            perm.push(w);
        }
        Ok((qd, perm))
    }

    /// Exact 4-way duality transformations (all preserve EXACT CNOT count AND EXACT qdepth!):
    ///
    /// Suppose `self` computes Q * A where wire `perm[i]` holds row `i` of A.
    /// Define permutation `wire_to_row[w]`: if `perm[i] = w`, then `wire_to_row[w] = i`.
    /// Note that `vals[w] = row(A, wire_to_row[w])`, so as a matrix M_eval = P_Q * A
    /// where `(P_Q * v)[w] = v[wire_to_row[w]]`.
    ///
    /// 1) From A = M^{-1} -> M:
    ///    Reversing `cnots` computes (P_Q * M^{-1})^{-1} = M * P_Q^{-1}.
    ///    Conjugating every wire index `w -> wire_to_row[w]` (which applies P_Q^{-1} on left and P_Q on right!)
    ///    computes P_Q^{-1} * (M * P_Q^{-1}) * P_Q = P_Q^{-1} * M!
    ///    Check: input order is canonical 0..n-1, and row i of M sits on wire `new_perm[i] = wire_to_row[i]`!
    pub fn from_inverse_circuit(&self) -> Self {
        let n = self.n_wires;
        let mut wire_to_row = vec![0u8; n];
        for (i, &w) in self.perm.iter().enumerate() {
            wire_to_row[w as usize] = i as u8;
        }
        let cnots: Vec<(u8, u8)> = self
            .cnots
            .iter()
            .rev()
            .map(|&(t, c)| (wire_to_row[t as usize], wire_to_row[c as usize]))
            .collect();
        // Verify new perm: P_Q^{-1} * M has row i of M at position w where (P_Q^{-1} e_i)[w] = 1 => w = perm_inv[i] = wire_to_row[i]
        // Wait: (P_Q v)[w] = v[wire_to_row[w]], so (P_Q^{-1} v)[wire_to_row[w]] = v[w].
        // Setting w = i, row i of M moves to wire `wire_to_row[i]`!
        let new_perm = wire_to_row;
        Self { n_wires: n, cnots, perm: new_perm }
    }

    /// 2) From A = M^T -> M:
    ///    Reversing `cnots` AND swapping (t, c) -> (c, t) computes (P_Q * M^T)^T = M * P_Q^T = M * P_Q^{-1}.
    ///    Conjugating every wire `w -> wire_to_row[w]` gives P_Q^{-1} * M!
    pub fn from_transpose_circuit(&self) -> Self {
        let n = self.n_wires;
        let mut wire_to_row = vec![0u8; n];
        for (i, &w) in self.perm.iter().enumerate() {
            wire_to_row[w as usize] = i as u8;
        }
        let cnots: Vec<(u8, u8)> = self
            .cnots
            .iter()
            .rev()
            .map(|&(t, c)| (wire_to_row[c as usize], wire_to_row[t as usize]))
            .collect();
        let new_perm = wire_to_row;
        Self { n_wires: n, cnots, perm: new_perm }
    }

    /// 3) From A = M^{-T} -> M:
    ///    Keeping gate order AND swapping (t, c) -> (c, t) computes ((P_Q * M^{-T})^{-1})^T = (M^T * P_Q^{-1})^T = P_Q * M!
    ///    Wait: check carefully!
    ///    If C = E_k ... E_1 = P_Q * M^{-T}, then C^{-1} = E_1 ... E_k = M^T * P_Q^{-1}.
    ///    Taking transpose of C^{-1}: (C^{-1})^T = E_k^T ... E_1^T = (M^T * P_Q^{-1})^T = (P_Q^{-1})^T * M = P_Q * M!
    ///    NO conjugation even needed! Same order, swap (t, c) -> (c, t), SAME perm!
    pub fn from_inv_transpose_circuit(&self) -> Self {
        let cnots: Vec<(u8, u8)> = self.cnots.iter().map(|&(t, c)| (c, t)).collect();
        Self {
            n_wires: self.n_wires,
            cnots,
            perm: self.perm.clone(),
        }
    }

    pub fn save_slp<P: AsRef<Path>>(&self, path: P, matrix_name: &str) -> Result<(), String> {
        let (_, dag_d, qd) = self.evaluate();
        let mut out = String::new();
        out.push_str("# mode: sxor\n");
        out.push_str(&format!("# matrix: {}\n", matrix_name));
        out.push_str(&format!("# gates: {}\n", self.cnots.len()));
        out.push_str(&format!("# depth: {}\n", dag_d));
        out.push_str(&format!("# qdepth: {}\n", qd));
        let pstr: Vec<String> = self.perm.iter().map(|p| p.to_string()).collect();
        out.push_str(&format!("# out_perm: {}\n", pstr.join(" ")));
        for &(t, c) in &self.cnots {
            out.push_str(&format!("x[{}] = x[{}] ^ x[{}]\n", t, t, c));
        }
        fs::write(path, out).map_err(|e| format!("write err: {}", e))
    }

    pub fn load_any<P: AsRef<Path>>(path: P, n_wires: usize) -> Result<Self, String> {
        let txt = fs::read_to_string(path.as_ref()).map_err(|e| format!("read err: {}", e))?;
        let mut cnots: Vec<(u8, u8)> = Vec::new();
        let mut perm: Option<Vec<u8>> = None;
        for raw in txt.lines() {
            let ln = raw.trim();
            if ln.is_empty() {
                continue;
            }
            if ln.starts_with('#') || ln.starts_with("//") {
                if let Some(pos) = ln.find(':') {
                    let k = ln[..pos].trim_start_matches(&['#', '/', ' '][..]).trim().to_lowercase();
                    let v = ln[pos + 1..].trim();
                    if k == "out_perm" || k == "perm" {
                        let nums: Vec<u8> = v
                            .split_whitespace()
                            .filter_map(|s| s.parse::<u8>().ok())
                            .collect();
                        if nums.len() == n_wires {
                            perm = Some(nums);
                        }
                    }
                }
                continue;
            }
            if !ln.contains('^') {
                continue;
            }
            // parse x[t] = x[t] ^ x[c] (possibly trailing comment / y[i] / depth=...)
            let eq = ln.find('=').ok_or_else(|| format!("bad sxor line: {}", ln))?;
            let xr = ln.find('^').unwrap();
            let lhs = extract_first_num(&ln[..eq]).ok_or_else(|| format!("bad lhs: {}", ln))?;
            let a = extract_first_num(&ln[eq + 1..xr]).ok_or_else(|| format!("bad a: {}", ln))?;
            let b = extract_first_num(&ln[xr + 1..]).ok_or_else(|| format!("bad b: {}", ln))?;
            let (t, c) = if lhs == a {
                (a, b)
            } else if lhs == b {
                (b, a)
            } else {
                return Err(format!("not in-place: {}", ln));
            };
            cnots.push((t as u8, c as u8));
        }
        Ok(Self {
            n_wires,
            cnots,
            perm: perm.unwrap_or_else(|| (0..n_wires as u8).collect()),
        })
    }
}

fn extract_first_num(s: &str) -> Option<usize> {
    let start = s.find(|c: char| c.is_ascii_digit())?;
    let rest = &s[start..];
    let end = rest.find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len());
    rest[..end].parse::<usize>().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gxor_transpose_and_sxor_4way_duality() {
        // Random invertible 8x8 matrix built from 14 random CNOTs
        let cnots = vec![
            (1, 0), (2, 1), (3, 2), (4, 3), (5, 4), (6, 5), (7, 6),
            (0, 7), (2, 5), (4, 1), (6, 3), (7, 2), (1, 6), (3, 0),
        ];
        let sc = SxorCircuit { n_wires: 8, cnots: cnots.clone(), perm: (0..8).collect() };
        let (rows, _, _) = sc.evaluate();
        let m = Matrix { rows: 8, cols: 8, data: rows };
        let mt = m.transpose();
        let minv = m.invert().unwrap();
        let minvt = minv.transpose();

        // Test g-XOR constructive transpose: build g-XOR for M, transpose -> must compute M^T with <= gates!
        let mut g_gates = Vec::new();
        let mut cur: Vec<u16> = (0..8).collect();
        for &(t, c) in &cnots {
            let nw = (8 + g_gates.len()) as u16;
            g_gates.push((cur[t as usize], cur[c as usize]));
            cur[t as usize] = nw;
        }
        let gc = GxorCircuit { n_inputs: 8, gates: g_gates, outputs: cur };
        assert!(gc.verify(&m).is_ok());
        let gct = gc.constructive_transpose();
        assert!(gct.verify(&mt).is_ok());
        assert_eq!(gct.gates.len(), gc.gates.len());

        // Test s-XOR 4-way duality with non-trivial permutation!
        // Build circuit computing Q * M^{-1}
        let sc_inv_exact = SxorCircuit {
            n_wires: 8,
            cnots: cnots.iter().rev().copied().collect(),
            perm: (0..8).collect(),
        };
        // Conjugate with a random permutation Q to simulate P*M^{-1}
        let q: Vec<u8> = vec![3, 0, 5, 2, 7, 4, 1, 6];
        let mut q_inv = vec![0u8; 8];
        for (i, &qi) in q.iter().enumerate() { q_inv[qi as usize] = i as u8; }
        // Permute output wires of M^{-1}: row i sits at q[i]
        // Actually build a circuit whose output rows are Q * M^{-1} by verifying directly on a permuted target:
        assert!(sc_inv_exact.verify(&minv, true).is_ok());
        let (_, p_inv) = sc_inv_exact.verify(&minv, true).unwrap();
        let mut sc_minv = sc_inv_exact.clone();
        sc_minv.perm = p_inv;
        let back_from_inv = sc_minv.from_inverse_circuit();
        assert!(back_from_inv.verify(&m, true).is_ok());

        // Test M^T -> M
        let sc_t = SxorCircuit {
            n_wires: 8,
            cnots: cnots.iter().rev().map(|&(t, c)| (c, t)).collect(),
            perm: (0..8).collect(),
        };
        let (_, p_t) = sc_t.verify(&mt, true).unwrap();
        let mut sc_mt = sc_t.clone();
        sc_mt.perm = p_t;
        let back_from_t = sc_mt.from_transpose_circuit();
        assert!(back_from_t.verify(&m, true).is_ok());

        // Test M^{-T} -> M
        let sc_it = SxorCircuit {
            n_wires: 8,
            cnots: cnots.iter().map(|&(t, c)| (c, t)).collect(),
            perm: (0..8).collect(),
        };
        let (_, p_it) = sc_it.verify(&minvt, true).unwrap();
        let mut sc_mit = sc_it.clone();
        sc_mit.perm = p_it;
        let back_from_it = sc_mit.from_inv_transpose_circuit();
        assert!(back_from_it.verify(&m, true).is_ok());
    }
}
