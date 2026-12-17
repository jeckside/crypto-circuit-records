//! Fast zero-alloc DAG analysis & EXACT 256-bit Observability Don't-Care (`care[w]`) computation.
//!
//! Mathematical speedup theorem for `care[w]`:
//!   In reverse topological order (`w = tot-1` down to `8`):
//!   - If `w` is a primary output: `care[w] = Bits256::ALL` (O(1))
//!   - Else if `fo[w] == 1` with single gate consumer `z`:
//!       * If `z` is XOR/XNOR: `care[w] = care[z]` (EXACT! 1 copy)
//!       * If `z = w & other` is AND: `care[w] = care[z] & vals[other]` (EXACT! 1 AVX2 AND)
//!       (Proof: `other` cannot be a descendant of `w` in a DAG, so flipping `w` affects ONLY `z`
//!        and nothing else outside `z`'s cone.)
//!   - Else (`fo[w] >= 2`, reconvergent fanout possible):
//!       Exact bit-parallel forward toggle simulation restricted strictly to `desc[w]` using
//!       `trailing_zeros()` bitset iteration!

use crate::bits256::{Bits256, WireSet, MAX_WIRES, WSET_WORDS};
use crate::circuit::{Circuit, Op, SboxSpec};

pub struct DagInfo {
    pub ng: usize,
    pub tot: usize,
    pub n_words: usize,
    pub n_and: u16,
    pub max_gd: u16,
    pub max_ad: u16,
    pub vals: Vec<Bits256>,
    pub gd: Vec<u16>,
    pub ad: Vec<u16>,
    pub req_gd: Vec<u16>,
    pub req_ad: Vec<u16>,
    pub fo: Vec<u16>,
    pub is_out: Vec<bool>,
    pub can_flip: Vec<bool>,
    pub kids_off: Vec<u32>,
    pub kids_flat: Vec<u16>,
    pub desc: Vec<WireSet>,
    pub care: Vec<Bits256>,
    pub care_valid: bool,
    // Reusable scratch buffer for exact forward toggle simulation
    sim_buf: Vec<Bits256>,
}

impl DagInfo {
    pub fn new() -> Self {
        Self {
            ng: 0,
            tot: 0,
            n_words: 1,
            n_and: 0,
            max_gd: 0,
            max_ad: 0,
            vals: Vec::with_capacity(256),
            gd: Vec::with_capacity(256),
            ad: Vec::with_capacity(256),
            req_gd: Vec::with_capacity(256),
            req_ad: Vec::with_capacity(256),
            fo: Vec::with_capacity(256),
            is_out: Vec::with_capacity(256),
            can_flip: Vec::with_capacity(256),
            kids_off: Vec::with_capacity(257),
            kids_flat: Vec::with_capacity(512),
            desc: Vec::with_capacity(256),
            care: Vec::with_capacity(256),
            care_valid: false,
            sim_buf: Vec::with_capacity(256),
        }
    }

    /// Analyze DAG structure, truth tables, depths, fanout, descendants, required depths.
    /// Does NOT compute `care` yet (call `ensure_care()` when ODC is needed).
    pub fn analyze(&mut self, spec: &SboxSpec, circ: &Circuit) {
        let ng = circ.gates.len();
        let tot = 8 + ng;
        debug_assert!(tot <= MAX_WIRES);
        self.ng = ng;
        self.tot = tot;
        self.n_words = ((tot + 63) / 64).min(WSET_WORDS);
        self.care_valid = false;

        self.vals.resize(tot, Bits256::ZERO);
        self.gd.resize(tot, 0);
        self.ad.resize(tot, 0);
        self.fo.resize(tot, 0);
        self.is_out.resize(tot, false);
        self.can_flip.resize(tot, true);
        self.desc.resize(tot, WireSet::EMPTY);

        self.vals[..8].copy_from_slice(&spec.in_tt);
        self.gd[..8].fill(0);
        self.ad[..8].fill(0);
        self.fo.fill(0);
        self.is_out.fill(false);
        self.can_flip.fill(true);

        let mut n_and = 0u16;
        for (gi, g) in circ.gates.iter().enumerate() {
            let w = 8 + gi;
            let a = g.a as usize;
            let b = g.b as usize;
            self.vals[w] = g.op.eval(self.vals[a], self.vals[b]);
            self.gd[w] = self.gd[a].max(self.gd[b]) + 1;
            let is_a = g.op == Op::And;
            if is_a {
                n_and += 1;
                self.can_flip[a] = false;
                self.can_flip[b] = false;
            }
            if a == b {
                self.can_flip[a] = false;
            }
            self.ad[w] = self.ad[a].max(self.ad[b]) + if is_a { 1 } else { 0 };
            self.fo[a] += 1;
            self.fo[b] += 1;
        }
        self.n_and = n_and;

        let mut max_gd = 0u16;
        let mut max_ad = 0u16;
        for &o in &circ.outs {
            let ou = o as usize;
            self.is_out[ou] = true;
            self.can_flip[ou] = false;
            self.fo[ou] += 1;
            max_gd = max_gd.max(self.gd[ou]);
            max_ad = max_ad.max(self.ad[ou]);
        }
        self.max_gd = max_gd;
        self.max_ad = max_ad;

        // Build CSR children lists (gate consumers only, excluding primary output flag)
        self.kids_off.resize(tot + 1, 0);
        self.kids_off[0] = 0;
        let mut deg = [0u32; MAX_WIRES];
        for g in &circ.gates {
            deg[g.a as usize] += 1;
            deg[g.b as usize] += 1;
        }
        let mut sum = 0u32;
        for w in 0..tot {
            self.kids_off[w] = sum;
            sum += deg[w];
        }
        self.kids_off[tot] = sum;
        self.kids_flat.resize(sum as usize, 0);
        let mut cur_pos = [0u32; MAX_WIRES];
        for w in 0..tot {
            cur_pos[w] = self.kids_off[w];
        }
        for (gi, g) in circ.gates.iter().enumerate() {
            let w = (8 + gi) as u16;
            let pa = cur_pos[g.a as usize] as usize;
            self.kids_flat[pa] = w;
            cur_pos[g.a as usize] += 1;
            let pb = cur_pos[g.b as usize] as usize;
            self.kids_flat[pb] = w;
            cur_pos[g.b as usize] += 1;
        }

        // Bottom-up exact descendants bitset (including self) & exact required depths!
        self.req_gd.resize(tot, max_gd);
        self.req_ad.resize(tot, max_ad);
        self.req_gd.fill(max_gd);
        self.req_ad.fill(max_ad);

        let nw = self.n_words;
        for w in 0..tot {
            self.desc[w] = WireSet::EMPTY;
            self.desc[w].set(w);
        }
        for gi in (0..ng).rev() {
            let w = 8 + gi;
            let g = circ.gates[gi];
            let a = g.a as usize;
            let b = g.b as usize;
            let dw = self.desc[w];
            self.desc[a].union_with(&dw, nw);
            self.desc[b].union_with(&dw, nw);

            let rg = self.req_gd[w].saturating_sub(1);
            if rg < self.req_gd[a] {
                self.req_gd[a] = rg;
            }
            if rg < self.req_gd[b] {
                self.req_gd[b] = rg;
            }
            let ra = if g.op == Op::And {
                self.req_ad[w].saturating_sub(1)
            } else {
                self.req_ad[w]
            };
            if ra < self.req_ad[a] {
                self.req_ad[a] = ra;
            }
            if ra < self.req_ad[b] {
                self.req_ad[b] = ra;
            }
        }
    }

    #[inline(always)]
    pub fn kids(&self, w: usize) -> &[u16] {
        let s = self.kids_off[w] as usize;
        let e = self.kids_off[w + 1] as usize;
        &self.kids_flat[s..e]
    }

    /// Compute exact 256-bit observability care-sets `care[w]` for all wires `w = 8..tot`!
    pub fn ensure_care(&mut self, circ: &Circuit) {
        if self.care_valid {
            return;
        }
        let tot = self.tot;
        let nw = self.n_words;
        self.care.resize(tot, Bits256::ZERO);
        self.sim_buf.resize(tot, Bits256::ZERO);

        // Process in reverse topological order so FO1 gates inherit care[child] in O(1)!
        for w in (8..tot).rev() {
            if self.is_out[w] {
                self.care[w] = Bits256::ALL;
                continue;
            }
            let ks = self.kids_off[w] as usize;
            let ke = self.kids_off[w + 1] as usize;
            if ke == ks {
                self.care[w] = Bits256::ZERO;
                continue;
            }
            if ke - ks == 1 {
                let z = self.kids_flat[ks] as usize;
                let gz = circ.gates[z - 8];
                if gz.op == Op::And {
                    let other = if gz.a as usize == w {
                        gz.b as usize
                    } else {
                        gz.a as usize
                    };
                    self.care[w] = self.care[z].and(self.vals[other]);
                } else {
                    self.care[w] = self.care[z];
                }
                continue;
            }

            // Reconvergent fanout (`fo >= 2`): exact forward toggle restricted to `desc[w]`!
            // Initialize `sim_buf` only on `w` and changed nodes, using `changed` bitset.
            let mut changed = WireSet::EMPTY;
            changed.set(w);
            self.sim_buf[w] = self.vals[w].not();

            let dw = &self.desc[w];
            let start_word = (w + 1) >> 6;
            for word_idx in start_word..nw {
                let mut bits = dw.w[word_idx];
                if word_idx == (w >> 6) {
                    let shift = (w & 63) + 1;
                    if shift >= 64 {
                        bits = 0;
                    } else {
                        bits &= !((1u64 << shift) - 1);
                    }
                }
                while bits != 0 {
                    let tz = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let u = (word_idx << 6) + tz;
                    let g = circ.gates[u - 8];
                    let a = g.a as usize;
                    let b = g.b as usize;
                    let ca = changed.contains(a);
                    let cb = changed.contains(b);
                    if ca || cb {
                        let va = if ca { self.sim_buf[a] } else { self.vals[a] };
                        let vb = if cb { self.sim_buf[b] } else { self.vals[b] };
                        let nv = g.op.eval(va, vb);
                        if nv != self.vals[u] {
                            self.sim_buf[u] = nv;
                            changed.set(u);
                        }
                    }
                }
            }

            let mut cm = Bits256::ZERO;
            for &o in &circ.outs {
                let ou = o as usize;
                if changed.contains(ou) {
                    cm = cm.or(self.sim_buf[ou].xor(self.vals[ou]));
                }
            }
            self.care[w] = cm;
        }
        self.care_valid = true;
    }

    /// Naive reference brute-force care-set computation (for selftest verification only!).
    pub fn compute_care_bruteforce(&self, circ: &Circuit) -> Vec<Bits256> {
        let tot = self.tot;
        let mut out = vec![Bits256::ZERO; tot];
        for w in 8..tot {
            let mut sim = self.vals.clone();
            sim[w] = sim[w].not();
            for gi in (w - 8 + 1)..self.ng {
                let g = circ.gates[gi];
                sim[8 + gi] = g.op.eval(sim[g.a as usize], sim[g.b as usize]);
            }
            let mut cm = Bits256::ZERO;
            for &o in &circ.outs {
                let ou = o as usize;
                cm = cm.or(sim[ou].xor(self.vals[ou]));
            }
            out[w] = cm;
        }
        out
    }
}
