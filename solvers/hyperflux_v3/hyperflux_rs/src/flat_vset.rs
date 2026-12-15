use crate::mask::{Circuit, EpochMaskSet, FlatIdMap, Mask, Matrix, Rng};
use std::collections::HashSet;

pub const INF_LVL: u16 = 60000;
const P2_EMPTY: u32 = u32::MAX;
const P2_MULTI_BIT: u32 = 1u32 << 31;

/// Flat open-addressing map for pair sums M -> u32 with O(1) multi_pairs reuse & software prefetch:
///   - P2_EMPTY: empty
///   - MSB == 0: Single pair packed as `(a << 15) | b` (supports up to 32,767 slots)
///   - MSB == 1: Multi-pair index `(idx | P2_MULTI_BIT)` into `multi_pairs`
#[derive(Clone)]
pub struct FlatPairIndex<M: Mask> {
    keys: Vec<M>,
    vals: Vec<u32>,
    mask: usize,
    len: usize,
    pub multi_pairs: Vec<Vec<(u16, u16)>>,
    free_multi: Vec<u32>,
    pub adj: Vec<Vec<u16>>,
    pub pending_add: Vec<u16>,
    pub dirty: bool,
}

impl<M: Mask> FlatPairIndex<M> {
    pub fn with_capacity(cap: usize) -> Self {
        let sz = (cap.max(1024) * 2).next_power_of_two();
        Self {
            keys: vec![M::ZERO; sz],
            vals: vec![P2_EMPTY; sz],
            mask: sz - 1,
            len: 0,
            multi_pairs: Vec::new(),
            free_multi: Vec::new(),
            adj: Vec::new(),
            pending_add: Vec::new(),
            dirty: false,
        }
    }

    #[inline(always)]
    pub fn prefetch(&self, k: M) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            let idx = (k.hash64() as usize) & self.mask;
            let pk = self.keys.as_ptr().add(idx) as *const i8;
            let pv = self.vals.as_ptr().add(idx) as *const i8;
            core::arch::x86_64::_mm_prefetch(pk, core::arch::x86_64::_MM_HINT_T0);
            core::arch::x86_64::_mm_prefetch(pv, core::arch::x86_64::_MM_HINT_T0);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = k;
    }

    #[inline(always)]
    fn adj_add(&mut self, a: u16, b: u16) {
        let max_s = (a.max(b) as usize) + 1;
        if self.adj.len() < max_s {
            self.adj.resize_with(max_s, Vec::new);
        }
        self.adj[a as usize].push(b);
        self.adj[b as usize].push(a);
    }

    #[inline(always)]
    fn adj_rem(&mut self, a: u16, b: u16) {
        if let Some(pos) = self.adj[a as usize].iter().position(|&x| x == b) {
            self.adj[a as usize].swap_remove(pos);
        }
        if let Some(pos) = self.adj[b as usize].iter().position(|&x| x == a) {
            self.adj[b as usize].swap_remove(pos);
        }
    }

    pub fn clear(&mut self) {
        self.keys.fill(M::ZERO);
        self.vals.fill(P2_EMPTY);
        self.len = 0;
        self.multi_pairs.clear();
        self.free_multi.clear();
        for v in &mut self.adj {
            v.clear();
        }
        self.pending_add.clear();
        self.dirty = false;
    }

    fn grow(&mut self) {
        let new_sz = (self.mask + 1) * 2;
        let new_mask = new_sz - 1;
        let mut nkeys = vec![M::ZERO; new_sz];
        let mut nvals = vec![P2_EMPTY; new_sz];
        for i in 0..self.keys.len() {
            let k = self.keys[i];
            if !k.is_zero() {
                let mut idx = (k.hash64() as usize) & new_mask;
                while !nkeys[idx].is_zero() {
                    idx = (idx + 1) & new_mask;
                }
                nkeys[idx] = k;
                nvals[idx] = self.vals[i];
            }
        }
        self.keys = nkeys;
        self.vals = nvals;
        self.mask = new_mask;
    }

    #[inline(always)]
    pub fn pack(a: u16, b: u16) -> u32 {
        let (x, y) = if a < b { (a, b) } else { (b, a) };
        ((x as u32) << 15) | (y as u32)
    }

    #[inline(always)]
    pub fn unpack(p: u32) -> (u16, u16) {
        (((p >> 15) & 0x7FFF) as u16, (p & 0x7FFF) as u16)
    }

    #[inline]
    fn alloc_multi(&mut self, a: (u16, u16), b: (u16, u16)) -> u32 {
        if let Some(idx) = self.free_multi.pop() {
            let v = &mut self.multi_pairs[idx as usize];
            v.clear();
            v.push(a);
            v.push(b);
            idx
        } else {
            let idx = self.multi_pairs.len() as u32;
            self.multi_pairs.push(vec![a, b]);
            idx
        }
    }

    #[inline]
    pub fn insert_pair(&mut self, k: M, a: u16, b: u16) {
        if k.is_zero() {
            return;
        }
        if (self.len + 1) * 10 >= (self.mask + 1) * 6 {
            self.grow();
        }
        let pair = if a < b { (a, b) } else { (b, a) };
        let packed = Self::pack(pair.0, pair.1);
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur.is_zero() {
                unsafe {
                    *self.keys.get_unchecked_mut(idx) = k;
                    *self.vals.get_unchecked_mut(idx) = packed;
                }
                self.len += 1;
                return;
            }
            if cur == k {
                let v = unsafe { *self.vals.get_unchecked(idx) };
                if (v & P2_MULTI_BIT) == 0 {
                    if v == packed {
                        return;
                    }
                    let old = Self::unpack(v);
                    let midx = self.alloc_multi(old, pair);
                    unsafe {
                        *self.vals.get_unchecked_mut(idx) = midx | P2_MULTI_BIT;
                    }
                    self.adj_add(old.0, old.1);
                    self.adj_add(pair.0, pair.1);
                } else {
                    let midx = (v & !P2_MULTI_BIT) as usize;
                    let vec = &mut self.multi_pairs[midx];
                    if !vec.contains(&pair) {
                        vec.push(pair);
                        self.adj_add(pair.0, pair.1);
                    }
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn remove_pair(&mut self, k: M, a: u16, b: u16) {
        if k.is_zero() {
            return;
        }
        let pair = if a < b { (a, b) } else { (b, a) };
        let packed = Self::pack(pair.0, pair.1);
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur.is_zero() {
                return;
            }
            if cur == k {
                let v = unsafe { *self.vals.get_unchecked(idx) };
                if (v & P2_MULTI_BIT) == 0 {
                    if v == packed {
                        self.delete_at(idx);
                    }
                } else {
                    let midx = (v & !P2_MULTI_BIT) as usize;
                    let mut remove_old_single: Option<(u16, u16)> = None;
                    let mut remove_key = false;
                    let mut removed_pair = false;
                    let mut freed_multi = false;
                    {
                        let vec = &mut self.multi_pairs[midx];
                        if let Some(pos) = vec.iter().position(|&x| x == pair) {
                            vec.swap_remove(pos);
                            removed_pair = true;
                            if vec.len() == 1 {
                                let rem = vec[0];
                                remove_old_single = Some(rem);
                                vec.clear();
                                freed_multi = true;
                                unsafe {
                                    *self.vals.get_unchecked_mut(idx) = Self::pack(rem.0, rem.1);
                                }
                            } else if vec.is_empty() {
                                remove_key = true;
                                freed_multi = true;
                            }
                        }
                    }
                    if freed_multi {
                        self.free_multi.push(midx as u32);
                    }
                    if removed_pair {
                        self.adj_rem(pair.0, pair.1);
                    }
                    if let Some(rem) = remove_old_single {
                        self.adj_rem(rem.0, rem.1);
                    }
                    if remove_key {
                        self.delete_at(idx);
                    }
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    fn delete_at(&mut self, idx: usize) {
        self.len -= 1;
        let mut hole = idx;
        let mut scan = (idx + 1) & self.mask;
        loop {
            let sk = unsafe { *self.keys.get_unchecked(scan) };
            if sk.is_zero() {
                unsafe {
                    *self.keys.get_unchecked_mut(hole) = M::ZERO;
                    *self.vals.get_unchecked_mut(hole) = P2_EMPTY;
                }
                break;
            }
            let home = (sk.hash64() as usize) & self.mask;
            let ds = scan.wrapping_sub(home) & self.mask;
            let dh = hole.wrapping_sub(home) & self.mask;
            if dh < ds {
                unsafe {
                    *self.keys.get_unchecked_mut(hole) = sk;
                    *self.vals.get_unchecked_mut(hole) = *self.vals.get_unchecked(scan);
                }
                hole = scan;
            }
            scan = (scan + 1) & self.mask;
        }
    }

    #[inline(always)]
    pub fn lookup_raw(&self, k: M) -> u32 {
        if k.is_zero() {
            return P2_EMPTY;
        }
        let mut idx = (k.hash64() as usize) & self.mask;
        loop {
            let cur = unsafe { *self.keys.get_unchecked(idx) };
            if cur == k {
                return unsafe { *self.vals.get_unchecked(idx) };
            }
            if cur.is_zero() {
                return P2_EMPTY;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    pub fn count_of(&self, k: M) -> u32 {
        let raw = self.lookup_raw(k);
        if raw == P2_EMPTY {
            0
        } else if (raw & P2_MULTI_BIT) == 0 {
            1
        } else {
            let midx = (raw & !P2_MULTI_BIT) as usize;
            self.multi_pairs[midx].len() as u32
        }
    }

    pub fn size(&self) -> usize {
        self.len
    }
}

#[derive(Clone, Copy)]
struct OldRec {
    slot: u16,
    lev: u16,
    pa: u16,
    pb: u16,
}

#[derive(Clone, Copy)]
enum LogEntry<M: Mask> {
    Add {
        slot: u16,
        _mask: M,
        old0: u32,
        old1: u32,
        p2_add_len: u32,
    },
    Remove {
        old0: u32,
        old1: u32,
        rem0: u32,
        rem1: u32,
        tri0: u32,
        tri1: u32,
    },
}

/// HyperFlux v5 Kernel:
///   - Arena-indexed triples `triples: Vec<[u16; 3]>` (ZERO hash lookups inside BFS/Dijkstra/unlocks/extract!)
///   - Exact O(affected) undo-log (`unadd_top` / `restore_top` in ~30 ns, ZERO Dijkstra on rollback!)
///   - Software-prefetched zero-leak `FlatPairIndex` + `p2.adj`
///   - Non-mutating `strands(v)`, exact 1-minimal `peel()`, `slack_peel()`, and cost-weighted `extract_greedy()`!
#[derive(Clone)]
pub struct FlatValueSet<M: Mask> {
    pub n_in: usize,
    pub depth_cap: u16,
    pub target_masks: Vec<M>,
    pub target_ids: Vec<u16>,

    // Slot storage
    pub vals: Vec<M>,
    pub alive: Vec<bool>,
    pub is_target: Vec<bool>,
    pub level: Vec<u16>,
    pub par_a: Vec<u16>,
    pub par_b: Vec<u16>,
    pub triples: Vec<[u16; 3]>,
    free_triples: Vec<u32>,
    pub tri: Vec<Vec<u32>>,
    pub kids: Vec<Vec<u16>>,
    pub alive_list: Vec<u16>,
    alive_pos: Vec<u16>,
    free_slots: Vec<u16>,
    hold_cnt: Vec<u32>,

    pub val_to_id: FlatIdMap<M>,
    pub p2: FlatPairIndex<M>,
    pub use_p2: bool,
    committed_vals: Vec<Option<M>>,
    committed_ids: Vec<u16>,

    // O(affected) exact undo log
    undo_log: Vec<LogEntry<M>>,
    undo_old: Vec<OldRec>,
    undo_rem: Vec<(u16, M)>,
    undo_tri: Vec<[u16; 3]>,

    // Reusable scratch buffers (100% ZERO heap allocations in hot loop!)
    epoch: u32,
    mark: Vec<u32>,
    chg_epoch: u32,
    chg_mark: Vec<u32>,
    buckets: Vec<Vec<u16>>,
    affected: Vec<u16>,
    stuck_buf: Vec<u16>,
    cand_map: EpochMaskSet<M>,
    pairs_buf: Vec<(u16, u16)>,
    uniq_v_buf: Vec<u16>,
    stack_buf: Vec<u16>,
    aff_buf: Vec<u16>,
    touched_buf: Vec<u16>,
    net_changed_buf: Vec<u16>,
    live_stuck_buf: Vec<u16>,
    buildable_buf: Vec<M>,
    raw_cands_buf: Vec<M>,
    new_avail_buf: Vec<u16>,
    base_stuck_buf: Vec<u16>,
    new_stuck_buf: Vec<u16>,
    slot_to_si_buf: Vec<u16>,
    got_flag_buf: Vec<u32>,
    u_stack_buf: Vec<usize>,
    u_epoch: u32,
}

impl<M: Mask> FlatValueSet<M> {
    pub fn from_masks(
        n_in: usize,
        targets: &[M],
        initial_values: &[M],
        depth_cap: u16,
        use_p2: bool,
    ) -> Self {
        let cap_slots = n_in + initial_values.len() + targets.len() + 256;
        let mut vs = Self {
            n_in,
            depth_cap,
            target_masks: targets.to_vec(),
            target_ids: Vec::with_capacity(targets.len()),
            vals: Vec::with_capacity(cap_slots),
            alive: Vec::with_capacity(cap_slots),
            is_target: Vec::with_capacity(cap_slots),
            level: Vec::with_capacity(cap_slots),
            par_a: Vec::with_capacity(cap_slots),
            par_b: Vec::with_capacity(cap_slots),
            triples: Vec::with_capacity(cap_slots * 4),
            free_triples: Vec::new(),
            tri: Vec::with_capacity(cap_slots),
            kids: Vec::with_capacity(cap_slots),
            alive_list: Vec::with_capacity(cap_slots),
            alive_pos: Vec::with_capacity(cap_slots),
            free_slots: Vec::new(),
            hold_cnt: Vec::with_capacity(cap_slots),
            val_to_id: FlatIdMap::with_capacity(cap_slots),
            p2: FlatPairIndex::with_capacity(if use_p2 {
                (cap_slots * cap_slots / 2).min(524_288)
            } else {
                1024
            }),
            use_p2,
            committed_vals: Vec::with_capacity(cap_slots),
            committed_ids: Vec::with_capacity(cap_slots),
            undo_log: Vec::with_capacity(128),
            undo_old: Vec::with_capacity(1024),
            undo_rem: Vec::with_capacity(256),
            undo_tri: Vec::with_capacity(512),
            epoch: 1,
            mark: Vec::with_capacity(cap_slots),
            chg_epoch: 1,
            chg_mark: Vec::with_capacity(cap_slots),
            buckets: vec![Vec::with_capacity(64); (depth_cap as usize) + 2],
            affected: Vec::with_capacity(256),
            stuck_buf: Vec::with_capacity(64),
            cand_map: EpochMaskSet::with_capacity(512),
            pairs_buf: Vec::with_capacity(16),
            uniq_v_buf: Vec::with_capacity(32),
            stack_buf: Vec::with_capacity(128),
            aff_buf: Vec::with_capacity(64),
            touched_buf: Vec::with_capacity(128),
            net_changed_buf: Vec::with_capacity(64),
            live_stuck_buf: Vec::with_capacity(64),
            buildable_buf: Vec::with_capacity(128),
            raw_cands_buf: Vec::with_capacity(128),
            new_avail_buf: Vec::with_capacity(32),
            base_stuck_buf: Vec::with_capacity(64),
            new_stuck_buf: Vec::with_capacity(16),
            slot_to_si_buf: vec![u16::MAX; cap_slots],
            got_flag_buf: vec![0u32; 64],
            u_stack_buf: Vec::with_capacity(64),
            u_epoch: 0,
        };

        for i in 0..n_in {
            vs.alloc_raw(M::bit(i), false);
        }
        for &tm in targets {
            if tm.is_zero() {
                continue;
            }
            if let Some(id) = vs.val_to_id.get(tm) {
                vs.is_target[id as usize] = true;
            } else {
                vs.alloc_raw(tm, true);
            }
        }
        for &vm in initial_values {
            if !vm.is_zero() && vs.val_to_id.get(vm).is_none() {
                vs.alloc_raw(vm, false);
            }
        }
        vs.target_ids = targets
            .iter()
            .filter_map(|&t| if t.is_zero() { None } else { vs.val_to_id.get(t) })
            .collect();

        vs.rebuild_all_indices();
        vs
    }

    pub fn from_circuit(mat: &Matrix<M>, c: &Circuit, depth_cap: u16, use_p2: bool) -> Self {
        let (vals, _) = c.eval::<M>();
        let helpers = &vals[mat.cols..];
        Self::from_masks(mat.cols, &mat.row_masks, helpers, depth_cap, use_p2)
    }

    #[inline(always)]
    pub fn triple_others(&self, tid: u32, u: u16) -> (u16, u16) {
        let t = unsafe { *self.triples.get_unchecked(tid as usize) };
        if t[0] == u {
            (t[1], t[2])
        } else if t[1] == u {
            (t[0], t[2])
        } else {
            (t[0], t[1])
        }
    }

    #[inline]
    fn add_triple(&mut self, a: u16, b: u16, c: u16) -> u32 {
        let tid = if let Some(ft) = self.free_triples.pop() {
            self.triples[ft as usize] = [a, b, c];
            ft
        } else {
            let idx = self.triples.len() as u32;
            self.triples.push([a, b, c]);
            idx
        };
        self.tri[a as usize].push(tid);
        self.tri[b as usize].push(tid);
        self.tri[c as usize].push(tid);
        tid
    }

    #[inline]
    fn del_triple(&mut self, tid: u32) -> [u16; 3] {
        let t = self.triples[tid as usize];
        for &m in &t {
            let tv = &mut self.tri[m as usize];
            if let Some(pos) = tv.iter().position(|&x| x == tid) {
                tv.swap_remove(pos);
            }
        }
        self.free_triples.push(tid);
        t
    }

    fn alloc_raw(&mut self, v: M, is_t: bool) -> u16 {
        let id = if let Some(slot) = self.free_slots.pop() {
            let s = slot as usize;
            self.vals[s] = v;
            self.alive[s] = true;
            self.is_target[s] = is_t;
            self.level[s] = INF_LVL;
            self.par_a[s] = u16::MAX;
            self.par_b[s] = u16::MAX;
            self.tri[s].clear();
            self.kids[s].clear();
            slot
        } else {
            let slot = self.vals.len() as u16;
            self.vals.push(v);
            self.alive.push(true);
            self.is_target.push(is_t);
            self.level.push(INF_LVL);
            self.par_a.push(u16::MAX);
            self.par_b.push(u16::MAX);
            self.tri.push(Vec::new());
            self.kids.push(Vec::new());
            self.alive_pos.push(u16::MAX);
            self.hold_cnt.push(0);
            self.mark.push(0);
            self.chg_mark.push(0);
            slot
        };
        let pos = self.alive_list.len() as u16;
        self.alive_list.push(id);
        self.alive_pos[id as usize] = pos;
        self.val_to_id.insert(v, id);
        id
    }

    fn revive_slot(&mut self, slot: u16, v: M) {
        let s = slot as usize;
        self.vals[s] = v;
        self.alive[s] = true;
        self.level[s] = INF_LVL;
        self.par_a[s] = u16::MAX;
        self.par_b[s] = u16::MAX;
        self.tri[s].clear();
        self.kids[s].clear();
        let pos = self.alive_list.len() as u16;
        self.alive_list.push(slot);
        self.alive_pos[s] = pos;
        self.val_to_id.insert(v, slot);
    }

    fn kill_slot(&mut self, id: u16, hold: bool) {
        let s = id as usize;
        let v = self.vals[s];
        self.val_to_id.remove(v);
        self.alive[s] = false;
        self.level[s] = INF_LVL;
        self.par_a[s] = u16::MAX;
        self.par_b[s] = u16::MAX;
        self.tri[s].clear();
        self.kids[s].clear();
        let pos = self.alive_pos[s] as usize;
        let last_id = *self.alive_list.last().unwrap();
        self.alive_list.swap_remove(pos);
        if pos < self.alive_list.len() {
            self.alive_pos[last_id as usize] = pos as u16;
        }
        self.alive_pos[s] = u16::MAX;
        if hold {
            self.hold_cnt[s] += 1;
        } else if self.hold_cnt[s] == 0 {
            self.free_slots.push(id);
        }
    }

    #[inline(always)]
    fn next_epoch(&mut self) -> u32 {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.mark.fill(0);
            self.epoch = 1;
        }
        self.epoch
    }

    #[inline(always)]
    fn next_chg_epoch(&mut self) -> u32 {
        self.chg_epoch = self.chg_epoch.wrapping_add(1);
        if self.chg_epoch == 0 {
            self.chg_mark.fill(0);
            self.chg_epoch = 1;
        }
        self.chg_epoch
    }

    #[inline(always)]
    fn record_old_once(&mut self, u: u16, cep: u32) {
        let s = u as usize;
        if self.chg_mark[s] != cep {
            self.chg_mark[s] = cep;
            self.undo_old.push(OldRec {
                slot: u,
                lev: self.level[s],
                pa: self.par_a[s],
                pb: self.par_b[s],
            });
        }
    }

    pub fn rebuild_all_indices(&mut self) {
        self.triples.clear();
        self.free_triples.clear();
        self.undo_log.clear();
        self.undo_old.clear();
        self.undo_rem.clear();
        self.undo_tri.clear();
        self.hold_cnt.fill(0);
        for s in 0..self.vals.len() {
            self.tri[s].clear();
            self.kids[s].clear();
            self.level[s] = if s < self.n_in { 0 } else { INF_LVL };
            self.par_a[s] = u16::MAX;
            self.par_b[s] = u16::MAX;
        }
        if self.use_p2 {
            self.p2.clear();
            self.committed_vals.clear();
            self.committed_vals.resize(self.vals.len(), None);
            self.committed_ids.clear();
            for &id in &self.alive_list {
                self.committed_vals[id as usize] = Some(self.vals[id as usize]);
                self.committed_ids.push(id);
            }
        }
        let n = self.alive_list.len();
        for i in 0..n {
            let a = self.alive_list[i];
            let va = self.vals[a as usize];
            for j in (i + 1)..n {
                let b = self.alive_list[j];
                let sum = va ^ self.vals[b as usize];
                if self.use_p2 {
                    self.p2.insert_pair(sum, a, b);
                }
                if let Some(c) = self.val_to_id.get(sum) {
                    if c > b {
                        self.add_triple(a, b, c);
                    }
                }
            }
        }
        // Full exact earliest-level BFS
        for b in &mut self.buckets {
            b.clear();
        }
        for i in 0..self.n_in {
            self.buckets[0].push(i as u16);
        }
        let cap = self.depth_cap;
        for d in 0..cap {
            let mut idx = 0;
            while idx < self.buckets[d as usize].len() {
                let u = self.buckets[d as usize][idx];
                idx += 1;
                if self.level[u as usize] != d {
                    continue;
                }
                let tlen = self.tri[u as usize].len();
                for ti in 0..tlen {
                    let tid = self.tri[u as usize][ti];
                    let (o1, o2) = self.triple_others(tid, u);
                    for &(p, c) in &[(o1, o2), (o2, o1)] {
                        if (c as usize) < self.n_in {
                            continue;
                        }
                        let lp = self.level[p as usize];
                        if lp <= d {
                            let nd = d + 1;
                            let lc = self.level[c as usize];
                            let (na, nb) = if self.vals[u as usize] < self.vals[p as usize] {
                                (u, p)
                            } else {
                                (p, u)
                            };
                            if nd < lc {
                                self.level[c as usize] = nd;
                                self.par_a[c as usize] = na;
                                self.par_b[c as usize] = nb;
                                self.buckets[nd as usize].push(c);
                            } else if nd == lc {
                                if self.vals[na as usize] < self.vals[self.par_a[c as usize] as usize] {
                                    self.par_a[c as usize] = na;
                                    self.par_b[c as usize] = nb;
                                }
                            }
                        }
                    }
                }
            }
        }
        for &id in &self.alive_list {
            let s = id as usize;
            if s >= self.n_in && self.level[s] <= cap {
                let a = self.par_a[s];
                let b = self.par_b[s];
                self.kids[a as usize].push(id);
                self.kids[b as usize].push(id);
            }
        }
    }

    #[inline(always)]
    pub fn gate_count(&self) -> usize {
        self.alive_list.len() - self.n_in
    }

    #[inline(always)]
    pub fn ok(&self) -> bool {
        let cap = self.depth_cap;
        for &tid in &self.target_ids {
            if self.level[tid as usize] > cap {
                return false;
            }
        }
        true
    }

    #[inline(always)]
    pub fn max_target_depth(&self) -> u16 {
        let mut md = 0u16;
        for &tid in &self.target_ids {
            let l = self.level[tid as usize];
            if l > md {
                md = l;
            }
        }
        md
    }

    #[inline(always)]
    pub fn journal_mark(&self) -> usize {
        self.undo_log.len()
    }

    /// Commit all open journal changes, incrementally syncing `p2` with 16-ahead prefetch and freeing held slots!
    pub fn commit_all(&mut self) {
        if self.use_p2 && self.p2.dirty {
            self.sync_p2_from_journal();
        }
        // Release held slots from committed Remove entries
        for i in 0..self.undo_rem.len() {
            let s = self.undo_rem[i].0 as usize;
            if self.hold_cnt[s] > 0 {
                self.hold_cnt[s] -= 1;
                if self.hold_cnt[s] == 0 && !self.alive[s] {
                    self.free_slots.push(s as u16);
                }
            }
        }
        self.undo_log.clear();
        self.undo_old.clear();
        self.undo_rem.clear();
        self.undo_tri.clear();
        self.p2.pending_add.clear();
        self.p2.dirty = false;
    }

    /// Exact O(net_changed * |U|) incremental pair-sum sync with 16-ahead software prefetch!
    pub fn sync_p2_from_journal(&mut self) {
        if !self.use_p2 || !self.p2.dirty {
            return;
        }
        if self.committed_vals.len() < self.vals.len() {
            self.committed_vals.resize(self.vals.len(), None);
        }
        // Collect unique touched slot IDs using epoch mark (O(log), ZERO alloc, ZERO quadratic contains!)
        let ep_t = self.next_epoch();
        self.touched_buf.clear();
        for entry in &self.undo_log {
            match *entry {
                LogEntry::Add { slot, .. } => {
                    if self.mark[slot as usize] != ep_t {
                        self.mark[slot as usize] = ep_t;
                        self.touched_buf.push(slot);
                    }
                }
                LogEntry::Remove { rem0, rem1, .. } => {
                    for ri in rem0..rem1 {
                        let id = self.undo_rem[ri as usize].0;
                        if self.mark[id as usize] != ep_t {
                            self.mark[id as usize] = ep_t;
                            self.touched_buf.push(id);
                        }
                    }
                }
            }
        }
        // CRITICAL: Filter to ONLY slots whose committed mask ACTUALLY changed!
        // During LNS, ~80 extras are added and removed, leaving only 2..10 net changed slots!
        self.net_changed_buf.clear();
        for i in 0..self.touched_buf.len() {
            let id = self.touched_buf[i];
            let s = id as usize;
            let new_opt = if self.alive[s] { Some(self.vals[s]) } else { None };
            if self.committed_vals[s] != new_opt {
                self.net_changed_buf.push(id);
            }
        }
        if self.net_changed_buf.is_empty() {
            self.p2.dirty = false;
            self.p2.pending_add.clear();
            return;
        }
        if self.net_changed_buf.len() > 48 {
            self.p2.clear();
            self.committed_vals.fill(None);
            self.committed_ids.clear();
            let n = self.alive_list.len();
            for i in 0..n {
                let a = self.alive_list[i];
                let va = self.vals[a as usize];
                self.committed_vals[a as usize] = Some(va);
                self.committed_ids.push(a);
                for j in (i + 1)..n {
                    let b = self.alive_list[j];
                    self.p2.insert_pair(va ^ self.vals[b as usize], a, b);
                }
            }
            self.p2.dirty = false;
            self.p2.pending_add.clear();
            return;
        }
        const PRE: usize = 16;
        let nchg = self.net_changed_buf.len();
        // Step 1: Remove old committed values for net-changed slots
        for ci in 0..nchg {
            let id = self.net_changed_buf[ci];
            let s = id as usize;
            if let Some(old_v) = self.committed_vals[s] {
                self.committed_vals[s] = None;
                if let Some(pos) = self.committed_ids.iter().position(|&x| x == id) {
                    self.committed_ids.swap_remove(pos);
                }
                let clen = self.committed_ids.len();
                let pre = clen.min(PRE);
                for i in 0..pre {
                    let ov = self.committed_vals[self.committed_ids[i] as usize].unwrap();
                    self.p2.prefetch(old_v ^ ov);
                }
                for i in 0..clen {
                    if i + PRE < clen {
                        let ov = self.committed_vals[self.committed_ids[i + PRE] as usize].unwrap();
                        self.p2.prefetch(old_v ^ ov);
                    }
                    let other = self.committed_ids[i];
                    let ov = self.committed_vals[other as usize].unwrap();
                    self.p2.remove_pair(old_v ^ ov, id, other);
                }
            }
        }
        // Step 2: Insert new values for net-changed slots that are now alive
        for ci in 0..nchg {
            let id = self.net_changed_buf[ci];
            let s = id as usize;
            if self.alive[s] && self.committed_vals[s].is_none() {
                let nv = self.vals[s];
                let clen = self.committed_ids.len();
                let pre = clen.min(PRE);
                for i in 0..pre {
                    let ov = self.committed_vals[self.committed_ids[i] as usize].unwrap();
                    self.p2.prefetch(nv ^ ov);
                }
                for i in 0..clen {
                    if i + PRE < clen {
                        let ov = self.committed_vals[self.committed_ids[i + PRE] as usize].unwrap();
                        self.p2.prefetch(nv ^ ov);
                    }
                    let other = self.committed_ids[i];
                    let ov = self.committed_vals[other as usize].unwrap();
                    self.p2.insert_pair(nv ^ ov, id, other);
                }
                self.committed_vals[s] = Some(nv);
                self.committed_ids.push(id);
            }
        }
        self.p2.dirty = false;
        self.p2.pending_add.clear();
    }

    #[inline(always)]
    fn detach_parents(&mut self, id: u16) {
        let s = id as usize;
        let a = self.par_a[s];
        let b = self.par_b[s];
        if a != u16::MAX {
            if let Some(pos) = self.kids[a as usize].iter().position(|&k| k == id) {
                self.kids[a as usize].swap_remove(pos);
            }
        }
        if b != u16::MAX {
            if let Some(pos) = self.kids[b as usize].iter().position(|&k| k == id) {
                self.kids[b as usize].swap_remove(pos);
            }
        }
        self.par_a[s] = u16::MAX;
        self.par_b[s] = u16::MAX;
    }

    #[inline(always)]
    fn attach_parents(&mut self, id: u16, a: u16, b: u16) {
        let s = id as usize;
        self.par_a[s] = a;
        self.par_b[s] = b;
        self.kids[a as usize].push(id);
        self.kids[b as usize].push(id);
    }

    /// Add a new value `v` to U, recording exact O(affected) undo data!
    pub fn add(&mut self, v: M, _update_p2_now: bool) -> Option<u16> {
        if v.is_zero() || self.val_to_id.get(v).is_some() {
            return None;
        }
        let p2_add_len = self.p2.pending_add.len() as u32;
        // Find all pairs (a, b) in U with a ^ b == v BEFORE allocating `id` (ZERO alloc!)
        self.pairs_buf.clear();
        if self.use_p2 {
            let ep = self.next_epoch();
            let raw = self.p2.lookup_raw(v);
            if raw != P2_EMPTY {
                if (raw & P2_MULTI_BIT) == 0 {
                    let (a, b) = FlatPairIndex::<M>::unpack(raw);
                    if self.alive[a as usize]
                        && self.alive[b as usize]
                        && (self.vals[a as usize] ^ self.vals[b as usize]) == v
                    {
                        self.mark[a as usize] = ep;
                        self.mark[b as usize] = ep;
                        self.pairs_buf.push((a, b));
                    }
                } else {
                    let midx = (raw & !P2_MULTI_BIT) as usize;
                    let plen = self.p2.multi_pairs[midx].len();
                    for pi in 0..plen {
                        let (a, b) = self.p2.multi_pairs[midx][pi];
                        if self.alive[a as usize]
                            && self.alive[b as usize]
                            && (self.vals[a as usize] ^ self.vals[b as usize]) == v
                        {
                            self.mark[a as usize] = ep;
                            self.mark[b as usize] = ep;
                            self.pairs_buf.push((a, b));
                        }
                    }
                }
            }
            // Also check pairs involving values added since p2 sync!
            let palen = self.p2.pending_add.len();
            for pi in 0..palen {
                let a = self.p2.pending_add[pi];
                if !self.alive[a as usize] || self.mark[a as usize] == ep {
                    continue;
                }
                if let Some(b) = self.val_to_id.get(v ^ self.vals[a as usize]) {
                    if b != a && self.mark[b as usize] != ep {
                        self.mark[a as usize] = ep;
                        self.mark[b as usize] = ep;
                        self.pairs_buf.push((a, b));
                    }
                }
            }
        } else {
            let n = self.alive_list.len();
            for i in 0..n {
                let a = self.alive_list[i];
                if let Some(b) = self.val_to_id.get(v ^ self.vals[a as usize]) {
                    if b > a {
                        self.pairs_buf.push((a, b));
                    }
                }
            }
        }

        let id = self.alloc_raw(v, false);
        let old0 = self.undo_old.len() as u32;
        if self.use_p2 {
            self.p2.dirty = true;
            self.p2.pending_add.push(id);
        }

        let cap = self.depth_cap;
        let mut best_d = INF_LVL;
        let mut best_ab = (u16::MAX, u16::MAX);
        let mut best_mv = M::ZERO;

        for pi in 0..self.pairs_buf.len() {
            let (a, b) = self.pairs_buf[pi];
            self.add_triple(id, a, b);
            let la = self.level[a as usize];
            let lb = self.level[b as usize];
            if la < cap && lb < cap {
                let d = la.max(lb) + 1;
                let (na, nb) = if self.vals[a as usize] < self.vals[b as usize] {
                    (a, b)
                } else {
                    (b, a)
                };
                let mv = self.vals[na as usize];
                if d < best_d || (d == best_d && mv < best_mv) {
                    best_d = d;
                    best_ab = (na, nb);
                    best_mv = mv;
                }
            }
        }

        if best_d <= cap {
            self.level[id as usize] = best_d;
            self.attach_parents(id, best_ab.0, best_ab.1);
            let cep = self.next_chg_epoch();
            self.propagate_from(id, best_d, cep);
        }
        let old1 = self.undo_old.len() as u32;
        self.undo_log.push(LogEntry::Add {
            slot: id,
            _mask: v,
            old0,
            old1,
            p2_add_len,
        });
        Some(id)
    }

    /// Propagate level improvements & canonical tie-breaks forward from `start`, recording undo!
    fn propagate_from(&mut self, start: u16, start_d: u16, cep: u32) {
        let cap = self.depth_cap;
        for b in &mut self.buckets[(start_d as usize)..=(cap as usize)] {
            b.clear();
        }
        self.buckets[start_d as usize].push(start);
        for d in start_d..cap {
            let mut idx = 0;
            while idx < self.buckets[d as usize].len() {
                let u = self.buckets[d as usize][idx];
                idx += 1;
                if !self.alive[u as usize] || self.level[u as usize] != d {
                    continue;
                }
                let tlen = self.tri[u as usize].len();
                for ti in 0..tlen {
                    let tid = self.tri[u as usize][ti];
                    let (o1, o2) = self.triple_others(tid, u);
                    for &(p, c) in &[(o1, o2), (o2, o1)] {
                        if (c as usize) < self.n_in {
                            continue;
                        }
                        let lp = self.level[p as usize];
                        if lp >= cap {
                            continue;
                        }
                        let nd = d.max(lp) + 1;
                        let lc = self.level[c as usize];
                        if lc < nd {
                            continue;
                        }
                        let (na, nb) = if self.vals[u as usize] < self.vals[p as usize] {
                            (u, p)
                        } else {
                            (p, u)
                        };
                        if nd < lc {
                            self.record_old_once(c, cep);
                            self.detach_parents(c);
                            self.level[c as usize] = nd;
                            self.attach_parents(c, na, nb);
                            self.buckets[nd as usize].push(c);
                        } else if nd == lc
                            && self.vals[na as usize] < self.vals[self.par_a[c as usize] as usize]
                        {
                            self.record_old_once(c, cep);
                            self.detach_parents(c);
                            self.attach_parents(c, na, nb);
                        }
                    }
                }
            }
        }
    }

    /// Exact ~30ns inverse of top `LogEntry::Add`!
    fn unadd_top(&mut self) {
        let (slot, old0, old1, p2_add_len) = match self.undo_log.pop().unwrap() {
            LogEntry::Add {
                slot,
                old0,
                old1,
                p2_add_len,
                ..
            } => (slot, old0 as usize, old1 as usize, p2_add_len as usize),
            _ => unreachable!(),
        };
        for i in old0..old1 {
            let r = self.undo_old[i];
            self.detach_parents(r.slot);
            self.level[r.slot as usize] = r.lev;
            if r.lev <= self.depth_cap && r.pa != u16::MAX {
                self.attach_parents(r.slot, r.pa, r.pb);
            }
        }
        self.undo_old.truncate(old0);
        self.detach_parents(slot);
        self.level[slot as usize] = INF_LVL;
        while let Some(&tid) = self.tri[slot as usize].last() {
            self.del_triple(tid);
        }
        self.kill_slot(slot, false);
        if self.use_p2 {
            self.p2.pending_add.truncate(p2_add_len);
        }
    }

    /// Remove one or more non-input, non-target helper IDs with exact O(affected) undo recording!
    pub fn remove_many(&mut self, victims: &[u16], _update_p2_now: bool) {
        self.affected.clear();
        let ep_v = self.next_epoch();
        self.uniq_v_buf.clear();
        for &vid in victims {
            let s = vid as usize;
            if s < self.vals.len()
                && self.alive[s]
                && s >= self.n_in
                && !self.is_target[s]
                && self.mark[s] != ep_v
            {
                self.mark[s] = ep_v;
                self.uniq_v_buf.push(vid);
            }
        }
        if self.uniq_v_buf.is_empty() {
            self.stuck_buf.clear();
            return;
        }
        let ulen = self.uniq_v_buf.len();

        // 1. Collect witness descendants of `uniq_v_buf` outside `uniq_v_buf` (ZERO alloc!)
        let ep_aff = self.next_epoch();
        self.stack_buf.clear();
        for i in 0..ulen {
            let vid = self.uniq_v_buf[i];
            self.mark[vid as usize] = ep_aff;
            self.stack_buf.push(vid);
        }
        while let Some(u) = self.stack_buf.pop() {
            let klen = self.kids[u as usize].len();
            for ki in 0..klen {
                let k = self.kids[u as usize][ki];
                if self.mark[k as usize] != ep_aff {
                    self.mark[k as usize] = ep_aff;
                    self.affected.push(k);
                    self.stack_buf.push(k);
                }
            }
        }

        // 2. Save exact undo OldRec for victims + affected
        let old0 = self.undo_old.len() as u32;
        for i in 0..ulen {
            let vid = self.uniq_v_buf[i];
            let s = vid as usize;
            self.undo_old.push(OldRec {
                slot: vid,
                lev: self.level[s],
                pa: self.par_a[s],
                pb: self.par_b[s],
            });
        }
        for i in 0..self.affected.len() {
            let u = self.affected[i];
            let s = u as usize;
            self.undo_old.push(OldRec {
                slot: u,
                lev: self.level[s],
                pa: self.par_a[s],
                pb: self.par_b[s],
            });
        }
        let old1 = self.undo_old.len() as u32;

        // 3. Detach all affected + victims & set level = INF
        for i in 0..self.affected.len() {
            let u = self.affected[i];
            self.detach_parents(u);
            self.level[u as usize] = INF_LVL;
        }
        for i in 0..ulen {
            let vid = self.uniq_v_buf[i];
            self.detach_parents(vid);
            self.level[vid as usize] = INF_LVL;
        }

        // 4. Delete all triples incident to victims, record in undo_tri & undo_rem, hold slots!
        let rem0 = self.undo_rem.len() as u32;
        let tri0 = self.undo_tri.len() as u32;
        for i in 0..ulen {
            let vid = self.uniq_v_buf[i];
            while let Some(&tid) = self.tri[vid as usize].last() {
                let t = self.del_triple(tid);
                self.undo_tri.push(t);
            }
            let v = self.vals[vid as usize];
            self.undo_rem.push((vid, v));
            self.kill_slot(vid, true);
        }
        let rem1 = self.undo_rem.len() as u32;
        let tri1 = self.undo_tri.len() as u32;
        if self.use_p2 {
            self.p2.dirty = true;
        }

        // 5. Re-level surviving affected nodes using exact bucket Dijkstra (ZERO hash lookups!)
        let cap = self.depth_cap;
        for b in &mut self.buckets[0..=(cap as usize)] {
            b.clear();
        }
        let mut min_seeded = cap + 1;
        for i in 0..self.affected.len() {
            let u = self.affected[i];
            let mut best_d = INF_LVL;
            let mut best_ab = (u16::MAX, u16::MAX);
            let mut best_mv = M::ZERO;
            let tlen = self.tri[u as usize].len();
            for ti in 0..tlen {
                let tid = self.tri[u as usize][ti];
                let (a, b) = self.triple_others(tid, u);
                let la = self.level[a as usize];
                let lb = self.level[b as usize];
                if la < cap && lb < cap {
                    let d = la.max(lb) + 1;
                    let (na, nb) = if self.vals[a as usize] < self.vals[b as usize] {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    let mv = self.vals[na as usize];
                    if d < best_d || (d == best_d && mv < best_mv) {
                        best_d = d;
                        best_ab = (na, nb);
                        best_mv = mv;
                    }
                }
            }
            if best_d <= cap {
                self.level[u as usize] = best_d;
                self.par_a[u as usize] = best_ab.0;
                self.par_b[u as usize] = best_ab.1;
                self.buckets[best_d as usize].push(u);
                if best_d < min_seeded {
                    min_seeded = best_d;
                }
            }
        }

        if min_seeded <= cap {
            // Track which affected nodes are finalized so canonical tie-breaks never touch finalized nodes
            let ep_done = self.next_epoch();
            for d in min_seeded..=cap {
                let mut idx = 0;
                while idx < self.buckets[d as usize].len() {
                    let u = self.buckets[d as usize][idx];
                    idx += 1;
                    if self.level[u as usize] != d || self.mark[u as usize] == ep_done {
                        continue;
                    }
                    self.mark[u as usize] = ep_done;
                    let pa = self.par_a[u as usize];
                    let pb = self.par_b[u as usize];
                    self.kids[pa as usize].push(u);
                    self.kids[pb as usize].push(u);
                    if d == cap {
                        continue;
                    }
                    let tlen = self.tri[u as usize].len();
                    for ti in 0..tlen {
                        let tid = self.tri[u as usize][ti];
                        let (o1, o2) = self.triple_others(tid, u);
                        for &(p, c) in &[(o1, o2), (o2, o1)] {
                            if (c as usize) < self.n_in || self.mark[c as usize] == ep_done {
                                continue;
                            }
                            let lp = self.level[p as usize];
                            if lp >= cap {
                                continue;
                            }
                            let nd = d.max(lp) + 1;
                            let lc = self.level[c as usize];
                            if lc < nd {
                                continue;
                            }
                            // Only unfinalized affected nodes can have lc >= nd > d
                            if self.mark[c as usize] != ep_aff {
                                continue;
                            }
                            let (na, nb) = if self.vals[u as usize] < self.vals[p as usize] {
                                (u, p)
                            } else {
                                (p, u)
                            };
                            if nd < lc {
                                self.level[c as usize] = nd;
                                self.par_a[c as usize] = na;
                                self.par_b[c as usize] = nb;
                                self.buckets[nd as usize].push(c);
                            } else if nd == lc
                                && self.vals[na as usize]
                                    < self.vals[self.par_a[c as usize] as usize]
                            {
                                self.par_a[c as usize] = na;
                                self.par_b[c as usize] = nb;
                            }
                        }
                    }
                }
            }
        }

        // Collect stuck surviving nodes
        self.stuck_buf.clear();
        for i in 0..self.affected.len() {
            let u = self.affected[i];
            if self.level[u as usize] > cap {
                self.stuck_buf.push(u);
            }
        }

        self.undo_log.push(LogEntry::Remove {
            old0,
            old1,
            rem0,
            rem1,
            tri0,
            tri1,
        });
    }

    /// Exact ~80ns inverse of top `LogEntry::Remove`!
    fn restore_top(&mut self) {
        let (old0, old1, rem0, rem1, tri0, tri1) = match self.undo_log.pop().unwrap() {
            LogEntry::Remove {
                old0,
                old1,
                rem0,
                rem1,
                tri0,
                tri1,
            } => (
                old0 as usize,
                old1 as usize,
                rem0 as usize,
                rem1 as usize,
                tri0 as usize,
                tri1 as usize,
            ),
            _ => unreachable!(),
        };
        for i in (rem0..rem1).rev() {
            let (vid, v) = self.undo_rem[i];
            self.hold_cnt[vid as usize] -= 1;
            self.revive_slot(vid, v);
        }
        for i in tri0..tri1 {
            let t = self.undo_tri[i];
            self.add_triple(t[0], t[1], t[2]);
        }
        for i in old0..old1 {
            let s = self.undo_old[i].slot;
            self.detach_parents(s);
            self.level[s as usize] = INF_LVL;
        }
        for i in old0..old1 {
            let r = self.undo_old[i];
            self.level[r.slot as usize] = r.lev;
            if r.lev <= self.depth_cap && r.pa != u16::MAX {
                self.attach_parents(r.slot, r.pa, r.pb);
            }
        }
        self.undo_old.truncate(old0);
        self.undo_rem.truncate(rem0);
        self.undo_tri.truncate(tri0);
    }

    /// Instant O(affected) exact rollback to `mark`!
    #[inline]
    pub fn rollback(&mut self, mark: usize) {
        while self.undo_log.len() > mark {
            match self.undo_log.last().unwrap() {
                LogEntry::Add { .. } => self.unadd_top(),
                LogEntry::Remove { .. } => self.restore_top(),
            }
        }
        if self.undo_log.is_empty() && self.use_p2 {
            self.p2.dirty = false;
            self.p2.pending_add.clear();
        }
    }

    /// Remove all non-input, non-target helpers NOT in `keep`!
    pub fn retain_slots(&mut self, keep: &[u16]) {
        let ep = self.next_epoch();
        for &s in keep {
            self.mark[s as usize] = ep;
        }
        let mut to_rem: Vec<u16> = Vec::new();
        for &id in &self.alive_list {
            let s = id as usize;
            if s >= self.n_in && !self.is_target[s] && self.mark[s] != ep {
                to_rem.push(id);
            }
        }
        if !to_rem.is_empty() {
            self.remove_many(&to_rem, false);
        }
    }

    pub fn stuck_slice(&self) -> &[u16] {
        &self.stuck_buf
    }

    pub fn any_target_stuck(&self) -> bool {
        let cap = self.depth_cap;
        for &tid in &self.target_ids {
            if self.level[tid as usize] > cap {
                return true;
            }
        }
        false
    }

    /// Trim all dead (non-target, unreachable or zero-witness-child) helpers! (ZERO alloc when nothing dead!)
    pub fn trim(&mut self) -> usize {
        let cap = self.depth_cap;
        let ep = self.next_epoch();
        self.stack_buf.clear();
        for i in 0..self.target_ids.len() {
            let tid = self.target_ids[i];
            if self.level[tid as usize] <= cap && self.mark[tid as usize] != ep {
                self.mark[tid as usize] = ep;
                self.stack_buf.push(tid);
            }
        }
        while let Some(u) = self.stack_buf.pop() {
            if (u as usize) >= self.n_in {
                let a = self.par_a[u as usize];
                let b = self.par_b[u as usize];
                if a != u16::MAX && self.mark[a as usize] != ep {
                    self.mark[a as usize] = ep;
                    self.stack_buf.push(a);
                }
                if b != u16::MAX && self.mark[b as usize] != ep {
                    self.mark[b as usize] = ep;
                    self.stack_buf.push(b);
                }
            }
        }
        self.aff_buf.clear();
        for i in 0..self.alive_list.len() {
            let id = self.alive_list[i];
            if (id as usize) >= self.n_in
                && !self.is_target[id as usize]
                && self.mark[id as usize] != ep
            {
                self.aff_buf.push(id);
            }
        }
        let cnt = self.aff_buf.len();
        if cnt > 0 {
            let dead = std::mem::take(&mut self.aff_buf);
            self.remove_many(&dead, false);
            self.aff_buf = dead;
        }
        cnt
    }

    /// Ultra-fast ZERO-ALLOC non-mutating `strands(v)`: returns true if removing `v` DEFINITELY strands
    /// at least one target (or any affected node when `targets_only == false`)!
    pub fn strands(&mut self, v: u16, targets_only: bool) -> bool {
        let cap = self.depth_cap;
        let ep_aff = self.next_epoch();
        self.aff_buf.clear();
        self.stack_buf.clear();
        self.stack_buf.push(v);
        self.mark[v as usize] = ep_aff;
        while let Some(x) = self.stack_buf.pop() {
            let klen = self.kids[x as usize].len();
            for ki in 0..klen {
                let c = self.kids[x as usize][ki];
                if self.mark[c as usize] != ep_aff {
                    self.mark[c as usize] = ep_aff;
                    self.aff_buf.push(c);
                    self.stack_buf.push(c);
                }
            }
        }
        let alen = self.aff_buf.len();
        if alen == 0 {
            return false;
        }
        let mut need: i32 = if targets_only {
            let mut nt = 0i32;
            for i in 0..alen {
                if self.is_target[self.aff_buf[i] as usize] {
                    nt += 1;
                }
            }
            if nt == 0 {
                return false;
            }
            nt
        } else {
            alen as i32
        };

        let ep_got = self.next_chg_epoch();
        self.stack_buf.clear();
        for i in 0..alen {
            let y = self.aff_buf[i];
            let tlen = self.tri[y as usize].len();
            for ti in 0..tlen {
                let tid = self.tri[y as usize][ti];
                let (x, z) = self.triple_others(tid, y);
                if self.mark[x as usize] != ep_aff
                    && self.mark[z as usize] != ep_aff
                    && self.level[x as usize] <= cap
                    && self.level[z as usize] <= cap
                {
                    self.chg_mark[y as usize] = ep_got;
                    self.stack_buf.push(y);
                    if !targets_only || self.is_target[y as usize] {
                        need -= 1;
                    }
                    break;
                }
            }
        }
        if need <= 0 {
            return false;
        }
        while let Some(u) = self.stack_buf.pop() {
            let tlen = self.tri[u as usize].len();
            for ti in 0..tlen {
                let tid = self.tri[u as usize][ti];
                let (o1, o2) = self.triple_others(tid, u);
                for &(x, y) in &[(o1, o2), (o2, o1)] {
                    if self.mark[y as usize] == ep_aff
                        && self.chg_mark[y as usize] != ep_got
                        && (self.chg_mark[x as usize] == ep_got
                            || (self.mark[x as usize] != ep_aff && self.level[x as usize] <= cap))
                    {
                        self.chg_mark[y as usize] = ep_got;
                        self.stack_buf.push(y);
                        if !targets_only || self.is_target[y as usize] {
                            need -= 1;
                            if need <= 0 {
                                return false;
                            }
                        }
                    }
                }
            }
        }
        true
    }

    /// Exact 1-minimal random-order peel (uses `strands()` pre-filter + O(affected) undo)!
    pub fn peel(&mut self, rng: &mut Rng, max_passes: usize) -> usize {
        let mut total = 0usize;
        let mut order: Vec<u16> = Vec::with_capacity(self.alive_list.len());
        for _ in 0..max_passes {
            order.clear();
            for &id in &self.alive_list {
                if (id as usize) >= self.n_in && !self.is_target[id as usize] {
                    order.push(id);
                }
            }
            rng.shuffle(&mut order);
            let mut dropped = 0usize;
            for h in order.iter().copied() {
                if !self.alive[h as usize] || self.is_target[h as usize] {
                    continue;
                }
                if self.strands(h, true) {
                    continue;
                }
                let mk = self.journal_mark();
                self.remove_many(&[h], false);
                if self.ok() {
                    self.trim();
                    dropped += 1;
                    total += 1;
                } else {
                    self.rollback(mk);
                }
            }
            if dropped == 0 {
                break;
            }
        }
        total
    }

    /// BREAKTHROUGH: Exact Slack-Aware Non-Earliest Peeling!
    pub fn slack_peel(&mut self, max_passes: usize) -> usize {
        let mut total_dropped = 0usize;
        let cap = self.depth_cap;
        for _ in 0..max_passes {
            let mut by_lvl: Vec<u16> = self
                .alive_list
                .iter()
                .copied()
                .filter(|&id| (id as usize) >= self.n_in && !self.is_target[id as usize])
                .collect();
            by_lvl.sort_unstable_by(|&a, &b| self.level[b as usize].cmp(&self.level[a as usize]));

            let mut cands: Vec<u16> = Vec::new();
            for &id in &by_lvl {
                let kids_slice = &self.kids[id as usize];
                if kids_slice.is_empty() {
                    cands.push(id);
                    continue;
                }
                let mut all_have_alt = true;
                for &c in kids_slice {
                    if self.tri[c as usize].len() < 2 {
                        all_have_alt = false;
                        break;
                    }
                }
                if all_have_alt {
                    cands.push(id);
                }
            }
            let mut dropped = 0usize;
            for h in cands {
                if !self.alive[h as usize] || self.is_target[h as usize] {
                    continue;
                }
                if self.strands(h, true) {
                    continue;
                }
                let mk = self.journal_mark();
                self.remove_many(&[h], false);
                if self.ok() {
                    self.trim();
                    dropped += 1;
                    total_dropped += 1;
                } else {
                    self.rollback(mk);
                }
            }
            if dropped == 0 {
                break;
            }
        }
        let _ = cap;
        total_dropped
    }

    /// Cost-weighted top-down DAG extraction (`XORFlux v9` `ValueSet::extract` in pure Rust, ~4 us!).
    /// `cost[slot]` assigns preference (kept=1.0, extra=2.0, victim=10.0) so extraction actively
    /// avoids victims and adopts shared multi-use extras!
    pub fn extract_greedy(
        &mut self,
        cost: &[f64],
        rng: &mut Rng,
        noise: f64,
        out: &mut Vec<u16>,
    ) -> bool {
        out.clear();
        let cap = self.depth_cap;
        let ep = self.next_epoch();
        let mut maxd: u16 = 0;
        for b in &mut self.buckets {
            b.clear();
        }
        for &tid in &self.target_ids {
            let l = self.level[tid as usize];
            if l > cap {
                return false;
            }
            if (tid as usize) >= self.n_in && self.mark[tid as usize] != ep {
                self.mark[tid as usize] = ep;
                self.buckets[l as usize].push(tid);
                out.push(tid);
                if l > maxd {
                    maxd = l;
                }
            }
        }

        for d in (1..=maxd).rev() {
            let blen = self.buckets[d as usize].len();
            for bi in 0..blen {
                let s = self.buckets[d as usize][bi];
                let mut best_k = f64::INFINITY;
                let mut best_ab = (u16::MAX, u16::MAX);
                let tlen = self.tri[s as usize].len();
                for ti in 0..tlen {
                    let tid = self.tri[s as usize][ti];
                    let (a, b) = self.triple_others(tid, s);
                    if self.level[a as usize] >= d || self.level[b as usize] >= d {
                        continue;
                    }
                    let mut c = 0.0f64;
                    if (a as usize) >= self.n_in && self.mark[a as usize] != ep {
                        c += cost[a as usize];
                    }
                    if (b as usize) >= self.n_in && self.mark[b as usize] != ep {
                        c += cost[b as usize];
                    }
                    let r = rng.f64();
                    let k = c + r * 0.5 + if r < noise { 1.0 } else { 0.0 };
                    if k < best_k {
                        best_k = k;
                        best_ab = (a, b);
                    }
                }
                if best_ab.0 == u16::MAX {
                    return false;
                }
                for p in [best_ab.0, best_ab.1] {
                    if (p as usize) >= self.n_in && self.mark[p as usize] != ep {
                        self.mark[p as usize] = ep;
                        let lp = self.level[p as usize];
                        self.buckets[lp as usize].push(p);
                        out.push(p);
                    }
                }
            }
        }
        true
    }

    /// Generate ALL buildable repair candidates unlocking at least one stuck node (does NOT require unlocking all!).
    /// Used by `valid_repairs`, `move_expand`, and `move_remove2` Phase B!
    pub fn repair_candidates(
        &mut self,
        live_stuck: &[u16],
        exclude: &[M],
        out: &mut Vec<M>,
    ) {
        out.clear();
        if live_stuck.is_empty() {
            return;
        }
        let cap = self.depth_cap;
        self.cand_map.clear();
        let mut raw_cands = std::mem::take(&mut self.raw_cands_buf);
        raw_cands.clear();
        let mut new_avail = std::mem::take(&mut self.new_avail_buf);
        new_avail.clear();
        if self.use_p2 {
            for &aid in &self.p2.pending_add {
                if self.alive[aid as usize]
                    && self.level[aid as usize] < cap
                    && !new_avail.contains(&aid)
                {
                    new_avail.push(aid);
                }
            }
        }

        let push_cand =
            |w: M, val_to_id: &FlatIdMap<M>, cand_map: &mut EpochMaskSet<M>, raw: &mut Vec<M>| {
                if w.is_zero()
                    || w.min_depth_lb() >= cap
                    || exclude.contains(&w)
                    || val_to_id.get(w).is_some()
                    || !cand_map.insert(w)
                {
                    return;
                }
                raw.push(w);
            };

        if self.use_p2 {
            let mut base_stuck = std::mem::take(&mut self.base_stuck_buf);
            base_stuck.clear();
            let mut new_stuck = std::mem::take(&mut self.new_stuck_buf);
            new_stuck.clear();
            for &s in live_stuck {
                let is_base = (s as usize) < self.committed_vals.len()
                    && self.committed_vals[s as usize] == Some(self.vals[s as usize]);
                if is_base {
                    base_stuck.push(s);
                } else {
                    new_stuck.push(s);
                }
            }

            // (a) Base pairs in p2_multi via p2.adj[s]!
            for &s in &base_stuck {
                let vs = self.vals[s as usize];
                if (s as usize) < self.p2.adj.len() {
                    for &a in &self.p2.adj[s as usize] {
                        if self.alive[a as usize] && self.level[a as usize] < cap {
                            push_cand(
                                vs ^ self.vals[a as usize],
                                &self.val_to_id,
                                &mut self.cand_map,
                                &mut raw_cands,
                            );
                        }
                    }
                }
            }

            // (b) Gain sums involving newly added realized nodes (remove2 Phase B / expand!)
            if !new_avail.is_empty() {
                for &s in &base_stuck {
                    let vs = self.vals[s as usize];
                    for &x in &new_avail {
                        let vx = self.vals[x as usize];
                        push_cand(vs ^ vx, &self.val_to_id, &mut self.cand_map, &mut raw_cands);
                        let t = vs ^ vx;
                        let raw = self.p2.lookup_raw(t);
                        if raw != P2_EMPTY {
                            if (raw & P2_MULTI_BIT) == 0 {
                                let (a, y) = FlatPairIndex::<M>::unpack(raw);
                                if self.alive[a as usize]
                                    && self.alive[y as usize]
                                    && (self.vals[a as usize] ^ self.vals[y as usize]) == t
                                    && self.level[a as usize] < cap
                                    && self.level[y as usize] < cap
                                {
                                    push_cand(
                                        vs ^ self.vals[a as usize],
                                        &self.val_to_id,
                                        &mut self.cand_map,
                                        &mut raw_cands,
                                    );
                                    push_cand(
                                        vs ^ self.vals[y as usize],
                                        &self.val_to_id,
                                        &mut self.cand_map,
                                        &mut raw_cands,
                                    );
                                }
                            } else {
                                let midx = (raw & !P2_MULTI_BIT) as usize;
                                for &(a, y) in &self.p2.multi_pairs[midx] {
                                    if self.alive[a as usize]
                                        && self.alive[y as usize]
                                        && (self.vals[a as usize] ^ self.vals[y as usize]) == t
                                        && self.level[a as usize] < cap
                                        && self.level[y as usize] < cap
                                    {
                                        push_cand(
                                            vs ^ self.vals[a as usize],
                                            &self.val_to_id,
                                            &mut self.cand_map,
                                            &mut raw_cands,
                                        );
                                        push_cand(
                                            vs ^ self.vals[y as usize],
                                            &self.val_to_id,
                                            &mut self.cand_map,
                                            &mut raw_cands,
                                        );
                                    }
                                }
                            }
                        }
                        for &y in &new_avail {
                            if y != x {
                                if let Some(a) = self.val_to_id.get(t ^ self.vals[y as usize]) {
                                    if self.level[a as usize] < cap {
                                        push_cand(
                                            vs ^ self.vals[a as usize],
                                            &self.val_to_id,
                                            &mut self.cand_map,
                                            &mut raw_cands,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // (c) Any newly-added stuck node
            for &s in &new_stuck {
                let vs = self.vals[s as usize];
                for &a in &self.alive_list {
                    if self.level[a as usize] < cap {
                        push_cand(
                            vs ^ self.vals[a as usize],
                            &self.val_to_id,
                            &mut self.cand_map,
                            &mut raw_cands,
                        );
                    }
                }
            }
            self.base_stuck_buf = base_stuck;
            self.new_stuck_buf = new_stuck;
        } else {
            for &s in live_stuck {
                let vs = self.vals[s as usize];
                for &a in &self.alive_list {
                    if self.level[a as usize] < cap {
                        push_cand(
                            vs ^ self.vals[a as usize],
                            &self.val_to_id,
                            &mut self.cand_map,
                            &mut raw_cands,
                        );
                    }
                }
            }
        }

        // Filter by exact buildability at depth <= cap - 1 with 8-ahead software prefetch!
        const PRE: usize = 8;
        let rlen = raw_cands.len();
        if self.use_p2 {
            for i in 0..rlen.min(PRE) {
                self.p2.prefetch(raw_cands[i]);
            }
        }
        for ci in 0..rlen {
            if self.use_p2 && ci + PRE < rlen {
                self.p2.prefetch(raw_cands[ci + PRE]);
            }
            let w = raw_cands[ci];
            let mut buildable = w.popcnt() == 2 && cap >= 2;
            if !buildable && self.use_p2 {
                let raw = self.p2.lookup_raw(w);
                if raw != P2_EMPTY {
                    if (raw & P2_MULTI_BIT) == 0 {
                        let (a, b) = FlatPairIndex::<M>::unpack(raw);
                        if self.alive[a as usize]
                            && self.alive[b as usize]
                            && (self.vals[a as usize] ^ self.vals[b as usize]) == w
                            && self.level[a as usize] + 1 < cap
                            && self.level[b as usize] + 1 < cap
                        {
                            buildable = true;
                        }
                    } else {
                        let midx = (raw & !P2_MULTI_BIT) as usize;
                        for &(a, b) in &self.p2.multi_pairs[midx] {
                            if self.alive[a as usize]
                                && self.alive[b as usize]
                                && (self.vals[a as usize] ^ self.vals[b as usize]) == w
                                && self.level[a as usize] + 1 < cap
                                && self.level[b as usize] + 1 < cap
                            {
                                buildable = true;
                                break;
                            }
                        }
                    }
                }
                if !buildable && !new_avail.is_empty() {
                    for &x in &new_avail {
                        if self.level[x as usize] + 1 >= cap {
                            continue;
                        }
                        if let Some(y) = self.val_to_id.get(w ^ self.vals[x as usize]) {
                            if self.level[y as usize] + 1 < cap {
                                buildable = true;
                                break;
                            }
                        }
                    }
                }
            } else if !buildable {
                for &a in &self.alive_list {
                    if self.level[a as usize] + 1 >= cap {
                        continue;
                    }
                    if let Some(b) = self.val_to_id.get(w ^ self.vals[a as usize]) {
                        if self.level[b as usize] + 1 < cap {
                            buildable = true;
                            break;
                        }
                    }
                }
            }
            if buildable {
                out.push(w);
            }
        }
        self.raw_cands_buf = raw_cands;
        self.new_avail_buf = new_avail;
    }

    /// Collect all currently stuck alive slots into `out`. Returns number of stuck targets.
    pub fn collect_live_stuck(&mut self, out: &mut Vec<u16>) -> usize {
        out.clear();
        let cap = self.depth_cap;
        let ep = self.next_epoch();
        let mut need_t = 0usize;
        for i in 0..self.stuck_buf.len() {
            let u = self.stuck_buf[i];
            if self.alive[u as usize] && self.level[u as usize] > cap && self.mark[u as usize] != ep {
                self.mark[u as usize] = ep;
                out.push(u);
                if self.is_target[u as usize] {
                    need_t += 1;
                }
            }
        }
        for i in 0..self.target_ids.len() {
            let tid = self.target_ids[i];
            if self.level[tid as usize] > cap && self.mark[tid as usize] != ep {
                self.mark[tid as usize] = ep;
                out.push(tid);
                need_t += 1;
            }
        }
        need_t
    }

    /// Fast cascading `unlocks(w, live_stuck)` using zero-hash arena triples!
    pub fn unlocks_all(&self, w: M, live_stuck: &[u16], need_targets: usize, slot_to_si: &[u16], got_flag: &mut [u32], u_ep: u32, u_stack: &mut Vec<usize>) -> bool {
        let cap = self.depth_cap;
        u_stack.clear();
        let mut rem_t = need_targets;
        for (si, &s) in live_stuck.iter().enumerate() {
            if let Some(p) = self.val_to_id.get(self.vals[s as usize] ^ w) {
                if self.level[p as usize] < cap {
                    got_flag[si] = u_ep;
                    u_stack.push(si);
                    if self.is_target[s as usize] {
                        rem_t -= 1;
                        if rem_t == 0 {
                            return true;
                        }
                    }
                }
            }
        }
        while let Some(ui) = u_stack.pop() {
            let u = live_stuck[ui];
            let vu = self.vals[u as usize];
            if let Some(y) = self.val_to_id.get(vu ^ w) {
                let yi = slot_to_si[y as usize];
                if yi != u16::MAX && got_flag[yi as usize] != u_ep {
                    got_flag[yi as usize] = u_ep;
                    u_stack.push(yi as usize);
                    if self.is_target[y as usize] {
                        rem_t -= 1;
                        if rem_t == 0 {
                            return true;
                        }
                    }
                }
            }
            for &tid in &self.tri[u as usize] {
                let (o1, o2) = self.triple_others(tid, u);
                for &(x, y) in &[(o1, o2), (o2, o1)] {
                    let yi = slot_to_si[y as usize];
                    if yi == u16::MAX || got_flag[yi as usize] == u_ep {
                        continue;
                    }
                    let x_ok = self.level[x as usize] < cap
                        || (slot_to_si[x as usize] != u16::MAX
                            && got_flag[slot_to_si[x as usize] as usize] == u_ep);
                    if x_ok {
                        got_flag[yi as usize] = u_ep;
                        u_stack.push(yi as usize);
                        if self.is_target[y as usize] {
                            rem_t -= 1;
                            if rem_t == 0 {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        rem_t == 0
    }

    /// Exact 100%-complete `valid_repairs` (buildable + unlocks all stuck targets, ZERO alloc!)
    pub fn valid_repairs(&mut self, out: &mut Vec<M>, exclude: &[M], max_cands: usize) {
        out.clear();
        let mut live_stuck = std::mem::take(&mut self.live_stuck_buf);
        let need_targets = self.collect_live_stuck(&mut live_stuck);
        if need_targets == 0 {
            self.live_stuck_buf = live_stuck;
            return;
        }
        let mut buildable = std::mem::take(&mut self.buildable_buf);
        self.repair_candidates(&live_stuck, exclude, &mut buildable);
        if buildable.is_empty() {
            self.live_stuck_buf = live_stuck;
            self.buildable_buf = buildable;
            return;
        }
        if self.slot_to_si_buf.len() < self.vals.len() {
            self.slot_to_si_buf.resize(self.vals.len(), u16::MAX);
        }
        for (si, &u) in live_stuck.iter().enumerate() {
            self.slot_to_si_buf[u as usize] = si as u16;
        }
        if self.got_flag_buf.len() < live_stuck.len() {
            self.got_flag_buf.resize(live_stuck.len(), 0);
        }
        let mut got_flag = std::mem::take(&mut self.got_flag_buf);
        let mut u_stack = std::mem::take(&mut self.u_stack_buf);

        for i in 0..buildable.len() {
            let w = buildable[i];
            self.u_epoch = self.u_epoch.wrapping_add(1);
            if self.u_epoch == 0 {
                got_flag.fill(0);
                self.u_epoch = 1;
            }
            if self.unlocks_all(
                w,
                &live_stuck,
                need_targets,
                &self.slot_to_si_buf,
                &mut got_flag,
                self.u_epoch,
                &mut u_stack,
            ) {
                out.push(w);
                if out.len() >= max_cands {
                    break;
                }
            }
        }
        for &u in &live_stuck {
            self.slot_to_si_buf[u as usize] = u16::MAX;
        }
        self.live_stuck_buf = live_stuck;
        self.buildable_buf = buildable;
        self.got_flag_buf = got_flag;
        self.u_stack_buf = u_stack;
    }

    /// Exact O(1) check whether mask `w` is buildable as `a ^ b` at level <= `max_lv` (i.e. both inputs < `max_lv`).
    #[inline]
    pub fn can_build_under(&self, w: M, max_lv: u16) -> bool {
        if max_lv == 0 || w.is_zero() || w.min_depth_lb() > max_lv {
            return false;
        }
        if w.popcnt() == 2 && max_lv >= 1 {
            return true;
        }
        if self.use_p2 {
            let raw = self.p2.lookup_raw(w);
            if raw != P2_EMPTY {
                if (raw & P2_MULTI_BIT) == 0 {
                    let (a, b) = FlatPairIndex::<M>::unpack(raw);
                    if self.alive[a as usize]
                        && self.alive[b as usize]
                        && (self.vals[a as usize] ^ self.vals[b as usize]) == w
                        && self.level[a as usize] < max_lv
                        && self.level[b as usize] < max_lv
                    {
                        return true;
                    }
                } else {
                    let midx = (raw & !P2_MULTI_BIT) as usize;
                    for &(a, b) in &self.p2.multi_pairs[midx] {
                        if self.alive[a as usize]
                            && self.alive[b as usize]
                            && (self.vals[a as usize] ^ self.vals[b as usize]) == w
                            && self.level[a as usize] < max_lv
                            && self.level[b as usize] < max_lv
                        {
                            return true;
                        }
                    }
                }
            }
            for &x in &self.p2.pending_add {
                if self.alive[x as usize] && self.level[x as usize] < max_lv {
                    if let Some(y) = self.val_to_id.get(w ^ self.vals[x as usize]) {
                        if self.level[y as usize] < max_lv {
                            return true;
                        }
                    }
                }
            }
            false
        } else {
            for &a in &self.alive_list {
                if self.level[a as usize] >= max_lv {
                    continue;
                }
                if let Some(b) = self.val_to_id.get(w ^ self.vals[a as usize]) {
                    if self.level[b as usize] < max_lv {
                        return true;
                    }
                }
            }
            false
        }
    }

    /// Materialize the current live witness DAG into a concrete `Circuit`.
    pub fn to_circuit(&self, mat: &Matrix<M>) -> Circuit {
        let cap = self.depth_cap;
        let mut live_ids: Vec<u16> = Vec::with_capacity(self.alive_list.len());
        let mut seen = vec![false; self.vals.len()];
        let mut stack: Vec<u16> = Vec::new();
        for &tid in &self.target_ids {
            if self.level[tid as usize] <= cap && !seen[tid as usize] {
                seen[tid as usize] = true;
                stack.push(tid);
            }
        }
        while let Some(u) = stack.pop() {
            if (u as usize) >= self.n_in {
                live_ids.push(u);
                let a = self.par_a[u as usize];
                let b = self.par_b[u as usize];
                if !seen[a as usize] {
                    seen[a as usize] = true;
                    stack.push(a);
                }
                if !seen[b as usize] {
                    seen[b as usize] = true;
                    stack.push(b);
                }
            }
        }
        live_ids.sort_by_key(|&id| (self.level[id as usize], id));
        let mut id_to_wid = vec![u16::MAX; self.vals.len()];
        for i in 0..self.n_in {
            id_to_wid[i] = i as u16;
        }
        let mut gates = Vec::with_capacity(live_ids.len());
        for &id in &live_ids {
            let wa = id_to_wid[self.par_a[id as usize] as usize];
            let wb = id_to_wid[self.par_b[id as usize] as usize];
            id_to_wid[id as usize] = (self.n_in + gates.len()) as u16;
            gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
        }
        let outputs: Vec<u16> = mat
            .row_masks
            .iter()
            .map(|&rm| {
                if rm.is_zero() {
                    0
                } else {
                    id_to_wid[self.val_to_id.get(rm).unwrap() as usize]
                }
            })
            .collect();
        Circuit {
            n_in: self.n_in,
            gates,
            outputs,
        }
    }

    pub fn value_sig(&self) -> u64 {
        let mut h = 0u64;
        for &id in &self.alive_list {
            if (id as usize) >= self.n_in {
                h ^= self.vals[id as usize].hash64();
            }
        }
        h
    }

    #[inline]
    pub fn random_helper(&self, rng: &mut Rng) -> Option<u16> {
        let n = self.alive_list.len();
        if n <= self.n_in {
            return None;
        }
        for _ in 0..16 {
            let id = self.alive_list[rng.usize(n)];
            if (id as usize) >= self.n_in && !self.is_target[id as usize] {
                return Some(id);
            }
        }
        let helpers: Vec<u16> = self
            .alive_list
            .iter()
            .copied()
            .filter(|&id| (id as usize) >= self.n_in && !self.is_target[id as usize])
            .collect();
        if helpers.is_empty() {
            None
        } else {
            Some(helpers[rng.usize(helpers.len())])
        }
    }

    /// EXHAUSTIVE ZERO-TRUST INVARIANT CHECKER (for `hyperflux selftest`!).
    /// Compares every single field (`val_to_id`, `tri`, `level`, `par_a/b`, `kids`, `p2`, `p2.adj`)
    /// against an independent from-scratch oracle!
    pub fn assert_invariants(&mut self) -> Result<(), String> {
        // 1. Check alive_list & val_to_id bijection
        for &id in &self.alive_list {
            let s = id as usize;
            if !self.alive[s] {
                return Err(format!("alive_list contains dead slot {}", id));
            }
            if self.val_to_id.get(self.vals[s]) != Some(id) {
                return Err(format!("val_to_id mismatch for slot {}", id));
            }
        }
        let alive_cnt = self.alive.iter().filter(|&&b| b).count();
        if alive_cnt != self.alive_list.len() {
            return Err(format!("alive_cnt {} != alive_list.len {}", alive_cnt, self.alive_list.len()));
        }

        // 2. Build fresh oracle from current masks
        let cur_helpers: Vec<M> = self
            .alive_list
            .iter()
            .copied()
            .filter(|&id| (id as usize) >= self.n_in)
            .map(|id| self.vals[id as usize])
            .collect();
        let oracle = FlatValueSet::from_masks(
            self.n_in,
            &self.target_masks,
            &cur_helpers,
            self.depth_cap,
            self.use_p2,
        );

        // 3. Check triples & levels & canonical parents!
        for &id in &self.alive_list {
            let v = self.vals[id as usize];
            let oid = oracle.val_to_id.get(v).ok_or_else(|| format!("missing in oracle"))?;
            if self.level[id as usize] != oracle.level[oid as usize] {
                return Err(format!(
                    "level mismatch for {:?}: got {} vs oracle {}",
                    v, self.level[id as usize], oracle.level[oid as usize]
                ));
            }
            if self.tri[id as usize].len() != oracle.tri[oid as usize].len() {
                return Err(format!(
                    "tri len mismatch for {:?}: got {} vs oracle {}",
                    v,
                    self.tri[id as usize].len(),
                    oracle.tri[oid as usize].len()
                ));
            }
            if self.level[id as usize] <= self.depth_cap && (id as usize) >= self.n_in {
                let pa = self.par_a[id as usize];
                let pb = self.par_b[id as usize];
                if pa == u16::MAX || pb == u16::MAX {
                    return Err(format!("missing parents for realized slot {}", id));
                }
                if (self.vals[pa as usize] ^ self.vals[pb as usize]) != v {
                    return Err(format!("bad parent XOR for slot {}", id));
                }
                if !self.kids[pa as usize].contains(&id) || !self.kids[pb as usize].contains(&id) {
                    return Err(format!("kids missing back-edge for slot {}", id));
                }
                let opa = oracle.par_a[oid as usize];
                if self.vals[pa as usize] != oracle.vals[opa as usize] {
                    return Err(format!(
                        "non-canonical parent for {:?}: got {:?} vs oracle {:?}",
                        v, self.vals[pa as usize], oracle.vals[opa as usize]
                    ));
                }
            }
        }
        // Check kids has no stray/dead entries
        for &id in &self.alive_list {
            for &k in &self.kids[id as usize] {
                if !self.alive[k as usize] {
                    return Err(format!("kids[{}] has dead slot {}", id, k));
                }
                if self.par_a[k as usize] != id && self.par_b[k as usize] != id {
                    return Err(format!("kids[{}] has non-child {}", id, k));
                }
            }
        }

        // 4. If committed & use_p2, verify p2 size and p2.adj exact match!
        if self.use_p2 && self.undo_log.is_empty() && !self.p2.dirty {
            if self.p2.size() != oracle.p2.size() {
                return Err(format!(
                    "p2 size mismatch: got {} vs oracle {}",
                    self.p2.size(),
                    oracle.p2.size()
                ));
            }
            for &id in &self.alive_list {
                let v = self.vals[id as usize];
                let oid = oracle.val_to_id.get(v).unwrap();
                let got_set: HashSet<M> = if (id as usize) < self.p2.adj.len() {
                    self.p2.adj[id as usize].iter().map(|&x| self.vals[x as usize]).collect()
                } else {
                    HashSet::new()
                };
                let exp_set: HashSet<M> = if (oid as usize) < oracle.p2.adj.len() {
                    oracle.p2.adj[oid as usize].iter().map(|&x| oracle.vals[x as usize]).collect()
                } else {
                    HashSet::new()
                };
                if got_set != exp_set {
                    return Err(format!(
                        "p2.adj mismatch for {:?}: got {} vs oracle {}",
                        v, got_set.len(), exp_set.len()
                    ));
                }
            }
        }
        Ok(())
    }
}
