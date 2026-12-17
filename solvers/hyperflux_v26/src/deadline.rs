use crate::flat_vset::{FlatValueSet, INF_LVL};
use crate::mask::{Mask, Rng};
use std::collections::HashSet;

#[derive(Clone)]
struct EpochMap<T: Copy> {
    val: Vec<T>,
    stamp: Vec<u32>,
    ep: u32,
}

impl<T: Copy + Default> EpochMap<T> {
    fn new(n: usize) -> Self {
        Self {
            val: vec![T::default(); n],
            stamp: vec![0; n],
            ep: 1,
        }
    }
    #[inline(always)]
    fn reset(&mut self, n: usize) {
        if self.val.len() < n {
            self.val.resize(n, T::default());
            self.stamp.resize(n, 0);
        }
        self.ep = self.ep.wrapping_add(1);
        if self.ep == 0 {
            self.stamp.fill(0);
            self.ep = 1;
        }
    }
    #[inline(always)]
    fn has(&self, s: u16) -> bool {
        self.stamp[s as usize] == self.ep
    }
    #[inline(always)]
    fn at(&self, s: u16) -> T {
        self.val[s as usize]
    }
    #[inline(always)]
    fn set(&mut self, s: u16, v: T) {
        self.stamp[s as usize] = self.ep;
        self.val[s as usize] = v;
    }
    #[inline(always)]
    fn erase(&mut self, s: u16) {
        self.stamp[s as usize] = 0;
    }
}

#[derive(Clone)]
struct Branch {
    chosen: Vec<(u16, u16, u16)>, // (node, a, b)
    needed: Vec<(u16, u16)>,      // (node, deadline)
    mc: Vec<(u16, i32)>,          // (unassigned node, mincost)
    sig: u64,
    mcsum: i64,
    prefsum: f64,
}

#[derive(Clone)]
struct Child {
    s0: f64,
    s1: usize,
    s2: f64,
    s3: f64,
    parent: usize,
    node: u16,
    a: u16,
    b: u16,
    nmod0: usize,
    nmod1: usize,
    mmod0: usize,
    mmod1: usize,
    sig: u64,
    mcsum: i64,
    prefsum: f64,
}

#[derive(Clone)]
struct Completer {
    inc_a: Vec<u16>,
    inc_b: Vec<u16>,
    has_inc: bool,
    ref_cnt: Vec<i32>,
    count: usize,
    valid: bool,
}

#[inline(always)]
fn mix_sig(tag: u64, a: u64, b: u64) -> u64 {
    let mut h = tag
        .wrapping_mul(0x9E3779B97F4A7C15)
        ^ a.wrapping_mul(0xBF58476D1CE4E5B9)
        ^ b.wrapping_mul(0x94D049BB133111EB);
    h ^= h >> 30;
    h = h.wrapping_mul(0xBF58476D1CE4E5B9);
    h ^ (h >> 31)
}

/// Pure-Rust Non-Earliest Deadline-Aware Beam Reconstructor (zero CPython overhead!).
/// Escapes earliest-level witness bias by assigning explicit per-node deadlines `dl[v] <= cap`
/// and using fast incremental completion counting over both the live witness and the greedy incumbent.
pub struct DeadlineBeam {
    alts_idx: EpochMap<(usize, usize)>,
    alts_pool: Vec<(u16, u16)>,
    ch_a: EpochMap<u16>,
    ch_b: EpochMap<u16>,
    nd: EpochMap<u16>,
    mcm: EpochMap<i32>,
    dep: EpochMap<u16>,
    grey: EpochMap<u8>,
    seen_r: EpochMap<u8>,
    delta: EpochMap<i32>,
    cnt_a: EpochMap<u16>,
    cnt_b: EpochMap<u16>,
    pos: EpochMap<usize>,
    nd_chg_mark: EpochMap<u8>,
}

impl DeadlineBeam {
    pub fn new(cap_slots: usize) -> Self {
        let n = cap_slots.max(512);
        Self {
            alts_idx: EpochMap::new(n),
            alts_pool: Vec::with_capacity(n * 8),
            ch_a: EpochMap::new(n),
            ch_b: EpochMap::new(n),
            nd: EpochMap::new(n),
            mcm: EpochMap::new(n),
            dep: EpochMap::new(n),
            grey: EpochMap::new(n),
            seen_r: EpochMap::new(n),
            delta: EpochMap::new(n),
            cnt_a: EpochMap::new(n),
            cnt_b: EpochMap::new(n),
            pos: EpochMap::new(n),
            nd_chg_mark: EpochMap::new(n),
        }
    }

    fn alts_range<M: Mask>(&mut self, vs: &FlatValueSet<M>, m: u16) -> (usize, usize) {
        if self.alts_idx.has(m) {
            return self.alts_idx.at(m);
        }
        let cap = vs.depth_cap;
        let b = self.alts_pool.len();
        for &tid in &vs.tri[m as usize] {
            let (x, y) = vs.triple_others(tid, m);
            if vs.level[x as usize] <= cap && vs.level[y as usize] <= cap {
                self.alts_pool.push((x, y));
            }
        }
        let e = self.alts_pool.len();
        self.alts_idx.set(m, (b, e));
        (b, e)
    }

    fn mincost<M: Mask>(&mut self, vs: &FlatValueSet<M>, m: u16) -> Option<i32> {
        let dl = self.nd.at(m);
        if dl == 0 {
            return None;
        }
        let lim = dl - 1;
        let (b, e) = self.alts_range(vs, m);
        let mut best: Option<i32> = None;
        for i in b..e {
            let (x, y) = self.alts_pool[i];
            if vs.level[x as usize] > lim || vs.level[y as usize] > lim {
                continue;
            }
            let c = (((x as usize) >= vs.n_in && !self.nd.has(x)) as i32)
                + (((y as usize) >= vs.n_in && !self.nd.has(y)) as i32);
            if best.map_or(true, |prev| c < prev) {
                best = Some(c);
                if c == 0 {
                    break;
                }
            }
        }
        best
    }

    #[inline(always)]
    fn default_pair<M: Mask>(vs: &FlatValueSet<M>, c: &Completer, x: u16) -> (u16, u16) {
        if c.has_inc {
            let a = c.inc_a[x as usize];
            if a != u16::MAX {
                return (a, c.inc_b[x as usize]);
            }
        }
        (vs.par_a[x as usize], vs.par_b[x as usize])
    }

    fn build_completer<M: Mask>(
        &self,
        vs: &FlatValueSet<M>,
        targets: &[u16],
        inc: Option<&[(u16, u16, u16)]>,
        nslots: usize,
    ) -> Completer {
        let mut c = Completer {
            inc_a: Vec::new(),
            inc_b: Vec::new(),
            has_inc: inc.is_some(),
            ref_cnt: vec![0i32; nslots],
            count: 0,
            valid: true,
        };
        if let Some(recs) = inc {
            c.inc_a.resize(nslots, u16::MAX);
            c.inc_b.resize(nslots, u16::MAX);
            for &(v, a, b) in recs {
                c.inc_a[v as usize] = a;
                c.inc_b[v as usize] = b;
            }
        }
        let mut stack: Vec<u16> = targets.to_vec();
        while let Some(x) = stack.pop() {
            if (x as usize) < vs.n_in {
                continue;
            }
            let r = c.ref_cnt[x as usize];
            c.ref_cnt[x as usize] = r + 1;
            if r > 0 {
                continue;
            }
            c.count += 1;
            let (a, b) = Self::default_pair(vs, &c, x);
            if a == u16::MAX {
                c.valid = false;
                break;
            }
            stack.push(a);
            stack.push(b);
        }
        c
    }

    fn evaluate<M: Mask>(
        &mut self,
        vs: &FlatValueSet<M>,
        targets: &[u16],
        deadline: u16,
        use_chosen: bool,
        inc_a: Option<&[u16]>,
        inc_b: Option<&[u16]>,
        out_rec: &mut Vec<(u16, u16, u16)>,
    ) -> Option<(usize, u16)> {
        let nslots = vs.vals.len();
        self.dep.reset(nslots);
        self.grey.reset(nslots);
        out_rec.clear();
        let mut ndep = 0usize;
        let mut top = 0u16;
        let mut stack: Vec<u16> = Vec::with_capacity(64);
        for &t in targets {
            if self.dep.has(t) {
                continue;
            }
            stack.clear();
            stack.push(t);
            while let Some(v) = stack.last().copied() {
                if self.dep.has(v) {
                    stack.pop();
                    continue;
                }
                let (mut a, mut b) = (u16::MAX, u16::MAX);
                if use_chosen && self.ch_a.has(v) {
                    a = self.ch_a.at(v);
                    b = self.ch_b.at(v);
                }
                if a == u16::MAX {
                    if let (Some(ia), Some(ib)) = (inc_a, inc_b) {
                        if ia[v as usize] != u16::MAX {
                            a = ia[v as usize];
                            b = ib[v as usize];
                        }
                    }
                }
                if a == u16::MAX {
                    a = vs.par_a[v as usize];
                    b = vs.par_b[v as usize];
                    if a == u16::MAX {
                        return None;
                    }
                }
                if self.grey.has(v) {
                    let da = if (a as usize) < vs.n_in { 0 } else { self.dep.at(a) };
                    let db = if (b as usize) < vs.n_in { 0 } else { self.dep.at(b) };
                    let d = 1 + da.max(db);
                    if d > deadline {
                        return None;
                    }
                    self.dep.set(v, d);
                    ndep += 1;
                    out_rec.push((v, a, b));
                    if d > top {
                        top = d;
                    }
                    self.grey.erase(v);
                    stack.pop();
                    continue;
                }
                self.grey.set(v, 1);
                for p in [a, b] {
                    if (p as usize) >= vs.n_in && !self.dep.has(p) {
                        if self.grey.has(p) {
                            return None;
                        }
                        stack.push(p);
                    }
                }
            }
        }
        Some((ndep, top))
    }

    fn count_with<M: Mask>(
        &mut self,
        vs: &FlatValueSet<M>,
        c: &Completer,
        order: &[(u16, u16, u16)],
        xv: u16,
        xa: u16,
        xb: u16,
    ) -> Option<usize> {
        if !c.valid {
            return None;
        }
        let nslots = vs.vals.len();
        self.delta.reset(nslots);
        self.cnt_a.reset(nslots);
        self.cnt_b.reset(nslots);
        let mut n = c.count as isize;
        let mut cstack: Vec<u16> = Vec::with_capacity(32);
        let total = order.len() + 1;
        for i in 0..total {
            let (v, an, bn) = if i < order.len() { order[i] } else { (xv, xa, xb) };
            let (da, db) = Self::default_pair(vs, c, v);
            if (an == da && bn == db) || (an == db && bn == da) {
                continue;
            }
            let r = if self.delta.has(v) { self.delta.at(v) } else { c.ref_cnt[v as usize] };
            if r == 0 {
                continue;
            }
            let (ao, bo) = if self.cnt_a.has(v) {
                (self.cnt_a.at(v), self.cnt_b.at(v))
            } else {
                (da, db)
            };
            if (ao == an && bo == bn) || (ao == bn && bo == an) {
                continue;
            }
            self.cnt_a.set(v, an);
            self.cnt_b.set(v, bn);
            cstack.clear();
            cstack.push(an);
            cstack.push(bn);
            while let Some(x) = cstack.pop() {
                if (x as usize) < vs.n_in {
                    continue;
                }
                let rx = if self.delta.has(x) { self.delta.at(x) } else { c.ref_cnt[x as usize] };
                self.delta.set(x, rx + 1);
                if rx > 0 {
                    continue;
                }
                n += 1;
                let (pa, pb) = if self.ch_a.has(x) {
                    (self.ch_a.at(x), self.ch_b.at(x))
                } else {
                    Self::default_pair(vs, c, x)
                };
                if pa == u16::MAX {
                    return None;
                }
                self.cnt_a.set(x, pa);
                self.cnt_b.set(x, pb);
                cstack.push(pa);
                cstack.push(pb);
            }
            if ao == u16::MAX {
                return None;
            }
            cstack.clear();
            cstack.push(ao);
            cstack.push(bo);
            while let Some(x) = cstack.pop() {
                if (x as usize) < vs.n_in {
                    continue;
                }
                let rx = (if self.delta.has(x) { self.delta.at(x) } else { c.ref_cnt[x as usize] }) - 1;
                self.delta.set(x, rx);
                if rx > 0 {
                    continue;
                }
                n -= 1;
                let (pa, pb) = if self.cnt_a.has(x) {
                    let pair = (self.cnt_a.at(x), self.cnt_b.at(x));
                    self.cnt_a.erase(x);
                    self.cnt_b.erase(x);
                    pair
                } else {
                    Self::default_pair(vs, c, x)
                };
                if pa == u16::MAX {
                    return None;
                }
                cstack.push(pa);
                cstack.push(pb);
            }
        }
        if n < 0 { None } else { Some(n as usize) }
    }

    fn reaches<M: Mask>(&mut self, vs: &FlatValueSet<M>, x: u16, y: u16, goal: u16) -> bool {
        let nslots = vs.vals.len();
        self.seen_r.reset(nslots);
        let mut stack: Vec<u16> = Vec::with_capacity(16);
        if (x as usize) >= vs.n_in {
            stack.push(x);
        }
        if (y as usize) >= vs.n_in {
            stack.push(y);
        }
        while let Some(u) = stack.pop() {
            if u == goal {
                return true;
            }
            if self.seen_r.has(u) {
                continue;
            }
            self.seen_r.set(u, 1);
            if self.ch_a.has(u) {
                let a = self.ch_a.at(u);
                let b = self.ch_b.at(u);
                if (a as usize) >= vs.n_in {
                    stack.push(a);
                }
                if (b as usize) >= vs.n_in {
                    stack.push(b);
                }
            }
        }
        false
    }

    /// Run non-earliest deadline-aware beam extraction over `vs`!
    /// Returns `Some(chosen_slots)` if a valid circuit <= `depth_cap` is extracted.
    pub fn run<M: Mask>(
        &mut self,
        vs: &FlatValueSet<M>,
        pref: &[f64],
        greedy_inc: Option<&[u16]>,
        rng: &mut Rng,
        beam_width: usize,
        max_states: usize,
        out_slots: &mut Vec<u16>,
    ) -> bool {
        out_slots.clear();
        let cap = vs.depth_cap;
        let nslots = vs.vals.len();
        let mut targets: Vec<u16> = Vec::with_capacity(vs.target_ids.len());
        for &t in &vs.target_ids {
            if (t as usize) >= vs.n_in {
                if vs.level[t as usize] > cap {
                    return false;
                }
                if !targets.contains(&t) {
                    targets.push(t);
                }
            }
        }
        if targets.is_empty() {
            return false;
        }

        // Baseline: live witness DAG
        let mut best_rec: Vec<(u16, u16, u16)> = Vec::new();
        let Some((mut best_cnt, mut best_dep)) =
            self.evaluate(vs, &targets, cap, false, None, None, &mut best_rec)
        else {
            return false;
        };

        // Also evaluate greedy incumbent if provided!
        let mut inc_a = vec![u16::MAX; nslots];
        let mut inc_b = vec![u16::MAX; nslots];
        let mut scratch: Vec<(u16, u16, u16)> = Vec::new();
        if let Some(gslots) = greedy_inc {
            let mut in_g = vec![false; nslots];
            for &s in gslots {
                in_g[s as usize] = true;
            }
            for &v in gslots {
                let lv = vs.level[v as usize];
                if lv > cap {
                    continue;
                }
                for &tid in &vs.tri[v as usize] {
                    let (x, y) = vs.triple_others(tid, v);
                    if ((x as usize) < vs.n_in || in_g[x as usize])
                        && ((y as usize) < vs.n_in || in_g[y as usize])
                        && vs.level[x as usize] < lv
                        && vs.level[y as usize] < lv
                    {
                        inc_a[v as usize] = x;
                        inc_b[v as usize] = y;
                        break;
                    }
                }
            }
            if let Some((gc, gd)) =
                self.evaluate(vs, &targets, cap, false, Some(&inc_a), Some(&inc_b), &mut scratch)
            {
                if gc < best_cnt || (gc == best_cnt && gd < best_dep) {
                    best_cnt = gc;
                    best_dep = gd;
                    best_rec = scratch.clone();
                }
            }
        }

        self.alts_idx.reset(nslots);
        self.alts_pool.clear();

        // Build root branch
        self.nd.reset(nslots);
        let mut root = Branch {
            chosen: Vec::new(),
            needed: Vec::with_capacity(targets.len() * 2),
            mc: Vec::with_capacity(targets.len() * 2),
            sig: 0,
            mcsum: 0,
            prefsum: 0.0,
        };
        for &t in &targets {
            root.needed.push((t, cap));
            self.nd.set(t, cap);
            root.sig ^= mix_sig(1, t as u64, cap as u64);
            root.prefsum += pref[t as usize];
        }
        for &t in &targets {
            let Some(c) = self.mincost(vs, t) else {
                for &(v, _, _) in &best_rec {
                    out_slots.push(v);
                }
                return true;
            };
            root.mc.push((t, c));
            root.mcsum += c as i64;
        }

        let fill_base = self.build_completer(vs, &targets, None, nslots);
        let mut fill_best = self.build_completer(vs, &targets, Some(&best_rec), nslots);

        let mut beam: Vec<Branch> = vec![root];
        let mut seen: HashSet<u64> = HashSet::with_capacity(max_states * 2);
        let mut states = 0usize;
        let head = 4 * beam_width;
        let every = 6usize;
        let lookahead = 0.45f64;

        let mut children: Vec<Child> = Vec::with_capacity(beam_width * 12);
        let mut nmods: Vec<(u16, u16)> = Vec::with_capacity(256);
        let mut mmods: Vec<(u16, i32)> = Vec::with_capacity(256);
        let mut choices: Vec<(u16, u16)> = Vec::with_capacity(32);
        let mut nd_undo: Vec<(u16, u16)> = Vec::with_capacity(32);
        let mut mc_undo: Vec<(u16, i32)> = Vec::with_capacity(32);
        let mut nd_changed: Vec<u16> = Vec::with_capacity(32);
        let mut changed: Vec<(u16, bool)> = Vec::with_capacity(32);
        let mut queue: Vec<u16> = Vec::with_capacity(32);
        let mut touch: Vec<u16> = Vec::with_capacity(64);

        while !beam.is_empty() && states < max_states {
            children.clear();
            nmods.clear();
            mmods.clear();

            for bi in 0..beam.len() {
                if states >= max_states {
                    break;
                }
                let br = &beam[bi];
                self.ch_a.reset(nslots);
                self.ch_b.reset(nslots);
                for &(v, a, b) in &br.chosen {
                    self.ch_a.set(v, a);
                    self.ch_b.set(v, b);
                }
                if br.mc.is_empty() {
                    if let Some((cc, cd)) =
                        self.evaluate(vs, &targets, cap, true, None, None, &mut scratch)
                    {
                        if cc < best_cnt || (cc == best_cnt && cd < best_dep) {
                            best_cnt = cc;
                            best_dep = cd;
                            best_rec = scratch.clone();
                            fill_best = self.build_completer(vs, &targets, Some(&best_rec), nslots);
                        }
                    }
                    continue;
                }

                self.nd.reset(nslots);
                for &(v, dl) in &br.needed {
                    self.nd.set(v, dl);
                }
                let nd_size = br.needed.len();
                self.mcm.reset(nslots);
                for &(v, c) in &br.mc {
                    self.mcm.set(v, c);
                }

                // Pick most-constrained unassigned node: min (deadline - level, -level)
                let mut value = u16::MAX;
                let mut best_k = (i32::MAX, i32::MAX);
                for &(m, _) in &br.mc {
                    let lm = vs.level[m as usize] as i32;
                    let slack = (self.nd.at(m) as i32) - lm;
                    let k = (slack, -lm);
                    if k < best_k {
                        best_k = k;
                        value = m;
                    }
                }
                let pd = self.nd.at(value).saturating_sub(1);
                let (ab, ae) = self.alts_range(vs, value);
                choices.clear();
                for i in ab..ae {
                    let (x, y) = self.alts_pool[i];
                    if vs.level[x as usize] <= pd && vs.level[y as usize] <= pd {
                        choices.push((x, y));
                    }
                }
                if choices.is_empty() {
                    continue;
                }
                rng.shuffle(&mut choices);
                choices.sort_unstable_by(|&(x1, y1), &(x2, y2)| {
                    let c1 = (((x1 as usize) >= vs.n_in && !self.nd.has(x1)) as u8)
                        + (((y1 as usize) >= vs.n_in && !self.nd.has(y1)) as u8);
                    let c2 = (((x2 as usize) >= vs.n_in && !self.nd.has(x2)) as u8)
                        + (((y2 as usize) >= vs.n_in && !self.nd.has(y2)) as u8);
                    c1.cmp(&c2).then_with(|| {
                        let p1 = if (x1 as usize) >= vs.n_in && !self.nd.has(x1) { pref[x1 as usize] } else { 0.0 }
                            + if (y1 as usize) >= vs.n_in && !self.nd.has(y1) { pref[y1 as usize] } else { 0.0 };
                        let p2 = if (x2 as usize) >= vs.n_in && !self.nd.has(x2) { pref[x2 as usize] } else { 0.0 }
                            + if (y2 as usize) >= vs.n_in && !self.nd.has(y2) { pref[y2 as usize] } else { 0.0 };
                        p1.total_cmp(&p2)
                    })
                });

                let max_branch_try = choices.len().min(8);
                for ci in 0..max_branch_try {
                    let (x, y) = choices[ci];
                    if states >= max_states {
                        break;
                    }
                    states += 1;
                    if self.reaches(vs, x, y, value) {
                        continue;
                    }

                    // Extend tentatively
                    self.ch_a.set(value, x);
                    self.ch_b.set(value, y);
                    nd_undo.clear();
                    mc_undo.clear();
                    nd_changed.clear();
                    self.nd_chg_mark.reset(nslots);
                    changed.clear();
                    let mut nd_size2 = nd_size;
                    let mut sig2 = br.sig ^ mix_sig(0, value as u64, (x.min(y) as u64) << 16 | (x.max(y) as u64));
                    let mut ok = true;
                    queue.clear();
                    queue.push(value);

                    while let Some(node) = queue.pop() {
                        if !self.ch_a.has(node) {
                            continue;
                        }
                        let dl_n = self.nd.at(node);
                        if dl_n == 0 {
                            ok = false;
                            break;
                        }
                        let ndl = dl_n - 1;
                        let ps = [self.ch_a.at(node), self.ch_b.at(node)];
                        for p in ps {
                            if (p as usize) < vs.n_in {
                                continue;
                            }
                            if vs.level[p as usize] > ndl {
                                ok = false;
                                break;
                            }
                            let present = self.nd.has(p);
                            let prev = if present { self.nd.at(p) } else { INF_LVL };
                            if !present || ndl < prev {
                                nd_undo.push((p, prev));
                                self.nd.set(p, ndl);
                                if !present {
                                    nd_size2 += 1;
                                }
                                if !self.nd_chg_mark.has(p) {
                                    self.nd_chg_mark.set(p, 1);
                                    nd_changed.push(p);
                                }
                                if present {
                                    sig2 ^= mix_sig(1, p as u64, prev as u64);
                                }
                                sig2 ^= mix_sig(1, p as u64, ndl as u64);
                                changed.push((p, !present));
                                if self.ch_a.has(p) {
                                    queue.push(p);
                                }
                            }
                        }
                        if !ok {
                            break;
                        }
                    }

                    let mut keep_child = false;
                    if ok && nd_size2 <= best_cnt && seen.insert(sig2) {
                        let pending_left = nd_size2.saturating_sub(br.chosen.len() + 1);
                        if pending_left == 0 {
                            if let Some((cc, cd)) =
                                self.evaluate(vs, &targets, cap, true, None, None, &mut scratch)
                            {
                                if cc < best_cnt || (cc == best_cnt && cd < best_dep) {
                                    best_cnt = cc;
                                    best_dep = cd;
                                    best_rec = scratch.clone();
                                    fill_best =
                                        self.build_completer(vs, &targets, Some(&best_rec), nslots);
                                }
                            }
                        } else {
                            if states <= head || states % every == 0 {
                                // Fast incremental completion check against fill_best and fill_base!
                                let c_best = self.count_with(vs, &fill_best, &br.chosen, value, x, y);
                                if let Some(c) = c_best {
                                    if c < best_cnt {
                                        let ia = if fill_best.has_inc { Some(fill_best.inc_a.as_slice()) } else { None };
                                        let ib = if fill_best.has_inc { Some(fill_best.inc_b.as_slice()) } else { None };
                                        if let Some((cc, cd)) = self.evaluate(vs, &targets, cap, true, ia, ib, &mut scratch) {
                                            if cc < best_cnt || (cc == best_cnt && cd < best_dep) {
                                                best_cnt = cc;
                                                best_dep = cd;
                                                best_rec = scratch.clone();
                                                fill_best = self.build_completer(vs, &targets, Some(&best_rec), nslots);
                                            }
                                        }
                                    }
                                }
                                let c_base = self.count_with(vs, &fill_base, &br.chosen, value, x, y);
                                if let Some(c) = c_base {
                                    if c < best_cnt {
                                        if let Some((cc, cd)) = self.evaluate(vs, &targets, cap, true, None, None, &mut scratch) {
                                            if cc < best_cnt || (cc == best_cnt && cd < best_dep) {
                                                best_cnt = cc;
                                                best_dep = cd;
                                                best_rec = scratch.clone();
                                                fill_best = self.build_completer(vs, &targets, Some(&best_rec), nslots);
                                            }
                                        }
                                    }
                                }
                            }

                            // Incremental lookahead update
                            let mm0 = mmods.len();
                            let mut mcsum2 = br.mcsum - (self.mcm.at(value) as i64);
                            mc_undo.push((value, self.mcm.at(value)));
                            self.mcm.erase(value);
                            let mut prefsum2 = br.prefsum;
                            touch.clear();
                            for &(p, was_new) in &changed {
                                if !self.ch_a.has(p) {
                                    touch.push(p);
                                }
                                if was_new {
                                    prefsum2 += pref[p as usize];
                                    for &tid in &vs.tri[p as usize] {
                                        let (ta, tb) = vs.triple_others(tid, p);
                                        touch.push(ta);
                                        touch.push(tb);
                                    }
                                }
                            }
                            let mut mc_ok = true;
                            for ti in 0..touch.len() {
                                let m = touch[ti];
                                if self.ch_a.has(m) || !self.nd.has(m) {
                                    continue;
                                }
                                let Some(c) = self.mincost(vs, m) else {
                                    mc_ok = false;
                                    break;
                                };
                                if !self.mcm.has(m) {
                                    mcsum2 += c as i64;
                                    mc_undo.push((m, -1));
                                } else {
                                    let old_c = self.mcm.at(m);
                                    mcsum2 += (c - old_c) as i64;
                                    mc_undo.push((m, old_c));
                                }
                                self.mcm.set(m, c);
                                mmods.push((m, c));
                            }
                            if mc_ok {
                                let nmod0 = nmods.len();
                                for &p in &nd_changed {
                                    nmods.push((p, self.nd.at(p)));
                                }
                                let nmod1 = nmods.len();
                                children.push(Child {
                                    s0: (nd_size2 as f64) + lookahead * (mcsum2 as f64),
                                    s1: nd_size2,
                                    s2: prefsum2,
                                    s3: rng.f64(),
                                    parent: bi,
                                    node: value,
                                    a: x,
                                    b: y,
                                    nmod0,
                                    nmod1,
                                    mmod0: mm0,
                                    mmod1: mmods.len(),
                                    sig: sig2,
                                    mcsum: mcsum2,
                                    prefsum: prefsum2,
                                });
                                keep_child = true;
                            } else {
                                mmods.truncate(mm0);
                            }
                        }
                    }

                    // Undo scratch edits
                    let _ = keep_child;
                    for &(m, old_c) in mc_undo.iter().rev() {
                        if old_c < 0 {
                            self.mcm.erase(m);
                        } else {
                            self.mcm.set(m, old_c);
                        }
                    }
                    for &(p, prev) in nd_undo.iter().rev() {
                        if prev == INF_LVL {
                            self.nd.erase(p);
                        } else {
                            self.nd.set(p, prev);
                        }
                    }
                    self.ch_a.erase(value);
                    self.ch_b.erase(value);
                }
            }

            if children.is_empty() {
                break;
            }
            children.sort_unstable_by(|a, b| {
                a.s0.total_cmp(&b.s0)
                    .then_with(|| a.s1.cmp(&b.s1))
                    .then_with(|| a.s2.total_cmp(&b.s2))
                    .then_with(|| a.s3.total_cmp(&b.s3))
            });
            let keep = children.len().min(beam_width);
            let mut nbeam: Vec<Branch> = Vec::with_capacity(keep);
            for c in &children[..keep] {
                let p = &beam[c.parent];
                let mut ch = p.chosen.clone();
                ch.push((c.node, c.a, c.b));

                let mut needed = p.needed.clone();
                self.pos.reset(nslots);
                for (k, &(slot, _)) in needed.iter().enumerate() {
                    self.pos.set(slot, k);
                }
                for &(slot, dl) in &nmods[c.nmod0..c.nmod1] {
                    if self.pos.has(slot) {
                        needed[self.pos.at(slot)].1 = dl;
                    } else {
                        self.pos.set(slot, needed.len());
                        needed.push((slot, dl));
                    }
                }

                let mut mc = Vec::with_capacity(p.mc.len() + (c.mmod1 - c.mmod0));
                self.pos.reset(nslots);
                for &r in &p.mc {
                    if r.0 == c.node {
                        continue;
                    }
                    self.pos.set(r.0, mc.len());
                    mc.push(r);
                }
                for &(slot, cv) in &mmods[c.mmod0..c.mmod1] {
                    if self.pos.has(slot) {
                        mc[self.pos.at(slot)].1 = cv;
                    } else {
                        self.pos.set(slot, mc.len());
                        mc.push((slot, cv));
                    }
                }
                nbeam.push(Branch {
                    chosen: ch,
                    needed,
                    mc,
                    sig: c.sig,
                    mcsum: c.mcsum,
                    prefsum: c.prefsum,
                });
            }
            beam = nbeam;
        }

        for &(v, _, _) in &best_rec {
            out_slots.push(v);
        }
        true
    }
}
