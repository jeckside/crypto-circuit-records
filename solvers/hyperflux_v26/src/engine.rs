use crate::deadline::DeadlineBeam;
use crate::flat_vset::FlatValueSet;
use crate::mask::{Circuit, EpochMaskSet, Mask, Matrix, Rng};
use crate::slice_dual::generate_slice_dual_masks;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Debug)]
pub struct SearchConfig {
    pub depth_cap: u16,
    pub soft_slack: u16,
    pub seconds: f64,
    pub threads: usize,
    pub seed: u64,
    pub enable_remove2: bool,
    pub enable_slack_peel: bool,
    pub enable_lns: bool,
    pub enable_deadline: bool,
    pub enable_slice_dual: bool,
    pub enable_expand: bool,
    pub enable_dual_workers: bool,
    pub dump_elites_dir: Option<String>,
}

#[derive(Default, Debug, Clone)]
pub struct MoveStats {
    pub r1_props: u64,
    pub r1_acc: u64,
    pub r1_wins: u64,
    pub r2_props: u64,
    pub r2_acc: u64,
    pub r2_wins: u64,
    pub exp_props: u64,
    pub exp_acc: u64,
    pub lns_props: u64,
    pub lns_acc: u64,
    pub lns_wins: u64,
    pub sdual_props: u64,
    pub sdual_acc: u64,
    pub sdual_wins: u64,
    pub mcut_props: u64,
    pub mcut_acc: u64,
    pub mcut_wins: u64,
    pub ruin_props: u64,
    pub ruin_acc: u64,
    pub quad_props: u64,
    pub quad_acc: u64,
    pub quad_wins: u64,
    pub piv_props: u64,
    pub piv_acc: u64,
    pub piv_wins: u64,
    pub hoist_props: u64,
    pub hoist_acc: u64,
    pub hoist_wins: u64,
    pub col_props: u64,
    pub col_acc: u64,
    pub col_wins: u64,
    pub pp_props: u64,
    pub pp_acc: u64,
    pub pp_wins: u64,
    pub sub_props: u64,
    pub sub_acc: u64,
    pub sub_wins: u64,
    pub bnb_props: u64,
    pub bnb_acc: u64,
    pub bnb_wins: u64,
    pub lcut_props: u64,
    pub lcut_acc: u64,
    pub lcut_wins: u64,
    pub mb_props: u64,
    pub mb_acc: u64,
    pub mb_wins: u64,
    pub ctx_hits: u64,
    pub slack_drops: u64,
    pub relink_wins: u64,
}

impl MoveStats {
    pub fn total_props(&self) -> u64 {
        self.r1_props
            + self.r2_props
            + self.exp_props
            + self.lns_props
            + self.sdual_props
            + self.mcut_props
            + self.ruin_props
            + self.quad_props
            + self.piv_props
            + self.hoist_props
            + self.col_props
            + self.pp_props
            + self.sub_props
            + self.bnb_props
            + self.lcut_props
            + self.mb_props
    }
    pub fn merge(&mut self, o: &MoveStats) {
        self.r1_props += o.r1_props;
        self.r1_acc += o.r1_acc;
        self.r1_wins += o.r1_wins;
        self.r2_props += o.r2_props;
        self.r2_acc += o.r2_acc;
        self.r2_wins += o.r2_wins;
        self.exp_props += o.exp_props;
        self.exp_acc += o.exp_acc;
        self.lns_props += o.lns_props;
        self.lns_acc += o.lns_acc;
        self.lns_wins += o.lns_wins;
        self.sdual_props += o.sdual_props;
        self.sdual_acc += o.sdual_acc;
        self.sdual_wins += o.sdual_wins;
        self.mcut_props += o.mcut_props;
        self.mcut_acc += o.mcut_acc;
        self.mcut_wins += o.mcut_wins;
        self.ruin_props += o.ruin_props;
        self.ruin_acc += o.ruin_acc;
        self.quad_props += o.quad_props;
        self.quad_acc += o.quad_acc;
        self.quad_wins += o.quad_wins;
        self.piv_props += o.piv_props;
        self.piv_acc += o.piv_acc;
        self.piv_wins += o.piv_wins;
        self.hoist_props += o.hoist_props;
        self.hoist_acc += o.hoist_acc;
        self.hoist_wins += o.hoist_wins;
        self.col_props += o.col_props;
        self.col_acc += o.col_acc;
        self.col_wins += o.col_wins;
        self.pp_props += o.pp_props;
        self.pp_acc += o.pp_acc;
        self.pp_wins += o.pp_wins;
        self.sub_props += o.sub_props;
        self.sub_acc += o.sub_acc;
        self.sub_wins += o.sub_wins;
        self.bnb_props += o.bnb_props;
        self.bnb_acc += o.bnb_acc;
        self.bnb_wins += o.bnb_wins;
        self.lcut_props += o.lcut_props;
        self.lcut_acc += o.lcut_acc;
        self.lcut_wins += o.lcut_wins;
        self.mb_props += o.mb_props;
        self.mb_acc += o.mb_acc;
        self.mb_wins += o.mb_wins;
        self.ctx_hits += o.ctx_hits;
        self.slack_drops += o.slack_drops;
        self.relink_wins += o.relink_wins;
    }
}

/// Bounded ring buffer for LNS mask memory (`pool` unique, `hot` frequency-weighted)
struct MaskRing<M: Mask> {
    items: Vec<M>,
    limit: usize,
    pos: usize,
    unique: bool,
    members: HashSet<M>,
}

impl<M: Mask> MaskRing<M> {
    fn new(limit: usize, unique: bool) -> Self {
        Self {
            items: Vec::with_capacity(limit.min(2048)),
            limit: limit.max(1),
            pos: 0,
            unique,
            members: if unique {
                HashSet::with_capacity(limit.min(2048))
            } else {
                HashSet::new()
            },
        }
    }
    fn add(&mut self, v: M) {
        if v.popcnt() <= 1 {
            return;
        }
        if self.unique && !self.members.insert(v) {
            return;
        }
        if self.items.len() < self.limit {
            self.items.push(v);
            return;
        }
        let old = self.items[self.pos];
        self.items[self.pos] = v;
        self.pos = (self.pos + 1) % self.limit;
        if self.unique {
            self.members.remove(&old);
        }
    }
    #[inline]
    fn draw(&self, rng: &mut Rng) -> Option<M> {
        if self.items.is_empty() {
            None
        } else {
            Some(self.items[rng.usize(self.items.len())])
        }
    }
    fn is_empty(&self) -> bool {
        self.items.is_empty()
    }
}

/// Fast ZERO-ALLOC zero-hash `local_peel` around newly inserted node `nid`!
fn local_peel<M: Mask>(vs: &mut FlatValueSet<M>, nid: u16) {
    let cap = vs.depth_cap;
    let mut to_try = [0u16; 32];
    let mut n_try = 0usize;
    let tlen = vs.tri[nid as usize].len();
    for ti in 0..tlen {
        let tid = vs.tri[nid as usize][ti];
        let (o1, o2) = vs.triple_others(tid, nid);
        for c in [o1, o2] {
            if (c as usize) >= vs.n_in && vs.level[c as usize] <= cap {
                let pa = vs.par_a[c as usize];
                let pb = vs.par_b[c as usize];
                for p in [pa, pb] {
                    if p != nid
                        && p != u16::MAX
                        && (p as usize) >= vs.n_in
                        && !vs.is_target[p as usize]
                        && n_try < 32
                        && !to_try[..n_try].contains(&p)
                    {
                        to_try[n_try] = p;
                        n_try += 1;
                    }
                }
            }
        }
    }
    for i in 0..n_try {
        let h = to_try[i];
        if !vs.alive[h as usize] || vs.is_target[h as usize] {
            continue;
        }
        if vs.strands(h, true) {
            continue;
        }
        let mk = vs.journal_mark();
        vs.remove_many(&[h], false);
        if vs.ok() {
            vs.trim();
        } else {
            vs.rollback(mk);
        }
    }
}

/// Rank candidate repairs by `(popcount, -reuse_in_p2)` in O(|cands|) using 1 single `p2.count_of(w)` probe (900x faster than O(|U|) scan!!)!
fn rank_repairs<M: Mask>(
    vs: &FlatValueSet<M>,
    cands: &mut Vec<M>,
    rng: &mut Rng,
    top_k: usize,
) {
    if cands.len() <= 1 {
        return;
    }
    rng.shuffle(cands);
    if vs.depth_cap >= 12 && vs.use_p2 {
        // g-XOR mode: high-Hamming-weight shared intermediates have high reuse in p2!
        // Prioritize highest p2 reuse (with random tie-break from shuffle above), NOT lowest popcount!
        cands.sort_unstable_by_key(|&w| std::cmp::Reverse(vs.p2.count_of(w)));
        cands.truncate(top_k);
        return;
    }
    if cands.len() <= top_k {
        cands.sort_unstable_by_key(|v| v.popcnt());
        return;
    }
    if cands.len() > 56 {
        cands.select_nth_unstable_by_key(55, |v| v.popcnt());
        cands.truncate(56);
    }
    if vs.use_p2 {
        cands.sort_unstable_by_key(|&w| (w.popcnt(), std::cmp::Reverse(vs.p2.count_of(w))));
        cands.truncate(top_k);
    } else {
        cands.select_nth_unstable_by_key(top_k - 1, |v| v.popcnt());
        cands.truncate(top_k);
    }
}

/// MOVE 1: Ultra-fast `walk.remove1` (O(affected) undo, `dead_mask`, aspiration `tabu`, `local_peel`, `trim`).
fn move_remove1<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    tabu: &EpochMaskSet<M>,
    tabu_active: bool,
    cands_buf: &mut Vec<M>,
    tries: usize,
    top_k: usize,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();

    for _t in 0..tries {
        let mut vid_opt = None;
        for _pick in 0..16 {
            if let Some(cand) = vs.random_helper(rng) {
                if !dead_mask.contains(vs.vals[cand as usize]) {
                    vid_opt = Some(cand);
                    break;
                }
            } else {
                return (false, false);
            }
        }
        let Some(vid) = vid_opt else {
            return (false, false);
        };
        let v_mask = vs.vals[vid as usize];
        stats.r1_props += 1;

        let mk = vs.journal_mark();
        vs.remove_many(&[vid], false);
        if !vs.any_target_stuck() {
            vs.trim();
            if use_slack_peel {
                stats.slack_drops += vs.slack_peel(2) as u64;
            }
            vs.commit_all();
            dead_mask.clear();
            stats.r1_acc += 1;
            stats.r1_wins += 1;
            return (true, true);
        }

        vs.valid_repairs(cands_buf, &[v_mask], 256);
        if cands_buf.is_empty() {
            vs.rollback(mk);
            dead_mask.insert(v_mask);
            continue;
        }

        rank_repairs(vs, cands_buf, rng, top_k);

        let gxor_mode = vs.depth_cap >= 12;
        let mut best_g = usize::MAX;
        let mut best_d = u16::MAX;
        let mut ties = [M::ZERO; 16];
        let mut n_ties = 0usize;
        let n_eval = cands_buf.len().min(top_k).min(16);
        for i in 0..n_eval {
            if (gxor_mode && i >= 1 && best_g < g_before) || (i >= 3 && best_g < g_before) {
                break;
            }
            let w = cands_buf[i];
            let is_tabu = tabu_active && tabu.contains(w);
            let mk2 = vs.journal_mark();
            if let Some(nid) = vs.add(w, false) {
                if vs.ok() {
                    if i < 4 {
                        local_peel(vs, nid);
                    }
                    vs.trim();
                    if vs.val_to_id.get(w).is_some() {
                        let gc = vs.gate_count();
                        let dc = vs.max_target_depth();
                        // Aspiration criterion: forbid tabu masks ONLY on neutral/worse moves!
                        if is_tabu && gc >= g_before {
                            vs.rollback(mk2);
                            continue;
                        }
                        let better = if gxor_mode {
                            gc < best_g
                        } else {
                            gc < best_g || (gc == best_g && dc < best_d)
                        };
                        let tied = if gxor_mode {
                            gc == best_g
                        } else {
                            gc == best_g && dc == best_d
                        };
                        if better {
                            best_g = gc;
                            best_d = dc;
                            ties[0] = w;
                            n_ties = 1;
                        } else if tied && n_ties < 16 {
                            ties[n_ties] = w;
                            n_ties += 1;
                        }
                    }
                }
            }
            vs.rollback(mk2);
        }

        if n_ties == 0 || best_g > g_before {
            vs.rollback(mk);
            if n_ties == 0 {
                dead_mask.insert(v_mask);
            }
            continue;
        }

        let chosen = ties[rng.usize(n_ties)];
        let nid = vs.add(chosen, false).unwrap();
        local_peel(vs, nid);
        vs.trim();
        let mut strict = vs.gate_count() < g_before
            || (vs.gate_count() == g_before && vs.max_target_depth() < d_before);
        if strict && use_slack_peel {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }
        if vs.val_to_id.get(v_mask).is_some() && !strict {
            vs.rollback(mk);
            continue;
        }
        vs.commit_all();
        dead_mask.clear();
        stats.r1_acc += 1;
        if vs.gate_count() < g_before {
            strict = true;
            stats.r1_wins += 1;
        }
        return (true, strict);
    }
    (false, false)
}

/// MOVE 2 (BREAKTHROUGH!): Correlated 2-Victim Removal (`remove2 -> repair1` DIRECT -1 COLLAPSE
/// and `remove2 -> repair2` TRUE 2-HOP PLATEAU JUMP using full `repair_candidates`!).
fn move_remove2<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    cands_buf: &mut Vec<M>,
    allow_2hop: bool,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();

    // Pick low-fanout helper v1 + correlated neighbor v2
    let mut v1_opt = None;
    for _ in 0..8 {
        if let Some(cand) = vs.random_helper(rng) {
            if vs.kids[cand as usize].len() <= 3 {
                v1_opt = Some(cand);
                break;
            }
        }
    }
    let Some(v1) = v1_opt.or_else(|| vs.random_helper(rng)) else {
        return (false, false);
    };

    let mut cands_v2: Vec<u16> = Vec::with_capacity(12);
    let mut push_v2 = |p: u16| {
        if p != u16::MAX
            && p != v1
            && (p as usize) >= vs.n_in
            && !vs.is_target[p as usize]
            && vs.kids[p as usize].len() <= 3
            && !cands_v2.contains(&p)
        {
            cands_v2.push(p);
        }
    };
    let pa1 = vs.par_a[v1 as usize];
    let pb1 = vs.par_b[v1 as usize];
    push_v2(pa1);
    push_v2(pb1);
    // G42 Sibling-Fork upgrade: include siblings sharing a low-fanout parent so both kids of a fo=2 helper can be removed!
    for p in [pa1, pb1] {
        if p != u16::MAX && (p as usize) >= vs.n_in && vs.kids[p as usize].len() <= 3 {
            for &sib in &vs.kids[p as usize] {
                push_v2(sib);
            }
        }
    }
    for &k in &vs.kids[v1 as usize] {
        push_v2(k);
        let ka = vs.par_a[k as usize];
        let kb = vs.par_b[k as usize];
        let cop = if ka == v1 { kb } else { ka };
        push_v2(cop);
    }
    for &tid in &vs.tri[v1 as usize] {
        let (o1, o2) = vs.triple_others(tid, v1);
        push_v2(o1);
        push_v2(o2);
    }
    if cands_v2.is_empty() {
        return (false, false);
    }
    let v2 = cands_v2[rng.usize(cands_v2.len())];
    if v1 == v2 {
        return (false, false);
    }
    stats.r2_props += 1;

    let m1 = vs.vals[v1 as usize];
    let m2 = vs.vals[v2 as usize];
    let mk = vs.journal_mark();
    vs.remove_many(&[v1, v2], false);

    if !vs.any_target_stuck() {
        vs.trim();
        if use_slack_peel {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }
        vs.commit_all();
        dead_mask.clear();
        stats.r2_acc += 1;
        stats.r2_wins += 1;
        return (true, true);
    }

    // PHASE A: Exact 1-value repair -> INSTANT -1 GATE COLLAPSE!!
    vs.valid_repairs(cands_buf, &[m1, m2], 512);
    if !cands_buf.is_empty() {
        rank_repairs(vs, cands_buf, rng, 10);
        let mut best_g = usize::MAX;
        let mut best_w = None;
        for &w in cands_buf.iter().take(10) {
            let mk2 = vs.journal_mark();
            if let Some(nid) = vs.add(w, false) {
                if vs.ok() {
                    local_peel(vs, nid);
                    vs.trim();
                    let gc = vs.gate_count();
                    if gc < best_g {
                        best_g = gc;
                        best_w = Some(w);
                    }
                }
            }
            vs.rollback(mk2);
        }
        if let Some(w) = best_w {
            if best_g <= g_before {
                let nid = vs.add(w, false).unwrap();
                local_peel(vs, nid);
                vs.trim();
                if use_slack_peel {
                    stats.slack_drops += vs.slack_peel(2) as u64;
                }
                vs.commit_all();
                dead_mask.clear();
                stats.r2_acc += 1;
                if vs.gate_count() < g_before {
                    stats.r2_wins += 1;
                    return (true, true);
                }
                return (true, vs.max_target_depth() < d_before);
            }
        }
    }

    // PHASE B: Exact 2-hop repair using FULL `repair_candidates`!
    if allow_2hop && vs.stuck_slice().len() <= 32 {
        let cap = vs.depth_cap;
        let mut live_stuck = Vec::with_capacity(24);
        vs.collect_live_stuck(&mut live_stuck);
        let mut fc: Vec<M> = Vec::with_capacity(64);
        vs.repair_candidates(&live_stuck, &[m1, m2], &mut fc);
        if !fc.is_empty() {
            rng.shuffle(&mut fc);
            let mut scored: Vec<(usize, u32, M)> = Vec::with_capacity(fc.len());
            for &w1 in &fc {
                let mut unl = 0usize;
                for &su in &live_stuck {
                    if let Some(pid) = vs.val_to_id.get(w1 ^ vs.vals[su as usize]) {
                        if vs.level[pid as usize] < cap {
                            unl += 1;
                        }
                    }
                }
                scored.push((unl, w1.popcnt(), w1));
            }
            scored.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

            let mut sec_buf: Vec<M> = Vec::with_capacity(64);
            for &(_, _, w1) in scored.iter().take(6) {
                let mk2 = vs.journal_mark();
                if vs.add(w1, false).is_none() {
                    vs.rollback(mk2);
                    continue;
                }
                if vs.ok() {
                    vs.trim();
                    if vs.gate_count() <= g_before {
                        vs.commit_all();
                        dead_mask.clear();
                        stats.r2_acc += 1;
                        if vs.gate_count() < g_before {
                            stats.r2_wins += 1;
                            return (true, true);
                        }
                        return (true, false);
                    }
                    vs.rollback(mk2);
                    continue;
                }
                vs.valid_repairs(&mut sec_buf, &[m1, m2, w1], 256);
                if !sec_buf.is_empty() {
                    rank_repairs(vs, &mut sec_buf, rng, 6);
                    let mut best_g = usize::MAX;
                    let mut best_w2 = None;
                    for &w2 in sec_buf.iter().take(6) {
                        let mk3 = vs.journal_mark();
                        if let Some(nid2) = vs.add(w2, false) {
                            if vs.ok() {
                                local_peel(vs, nid2);
                                vs.trim();
                                let gc = vs.gate_count();
                                if gc <= g_before && gc < best_g {
                                    best_g = gc;
                                    best_w2 = Some(w2);
                                }
                            }
                        }
                        vs.rollback(mk3);
                    }
                    if let Some(w2) = best_w2 {
                        let nid2 = vs.add(w2, false).unwrap();
                        local_peel(vs, nid2);
                        vs.trim();
                        if vs.gate_count() < g_before && use_slack_peel {
                            stats.slack_drops += vs.slack_peel(2) as u64;
                        }
                        vs.commit_all();
                        dead_mask.clear();
                        stats.r2_acc += 1;
                        if vs.gate_count() < g_before {
                            stats.r2_wins += 1;
                            return (true, true);
                        }
                        return (true, vs.max_target_depth() < d_before);
                    }
                }
                vs.rollback(mk2);
            }
        }
    }

    vs.rollback(mk);
    (false, false)
}

/// MOVE 3: Exact `walk.expand` (remove 1 helper, add 2 values: controlled +1 uphill plateau escape!).
fn move_expand<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    max_gates: usize,
    stats: &mut MoveStats,
) -> bool {
    let g_before = vs.gate_count();
    if g_before >= max_gates {
        return false;
    }
    stats.exp_props += 1;

    // Try up to 4 distinct victims (just like XORFlux v9 walk.expand!)
    let mut best_res: Option<(usize, u16, M, M)> = None;
    let cap = vs.depth_cap;
    let mut live_stuck = Vec::with_capacity(32);
    let mut fc = Vec::with_capacity(64);
    let mut sec_buf = Vec::with_capacity(64);

    for _ in 0..4 {
        let Some(vid) = vs.random_helper(rng) else {
            break;
        };
        let v_mask = vs.vals[vid as usize];
        let mk = vs.journal_mark();
        vs.remove_many(&[vid], false);
        if !vs.any_target_stuck() {
            vs.rollback(mk);
            continue;
        }
        vs.collect_live_stuck(&mut live_stuck);
        vs.repair_candidates(&live_stuck, &[v_mask], &mut fc);
        if fc.is_empty() {
            vs.rollback(mk);
            continue;
        }
        rng.shuffle(&mut fc);
        let mut scored: Vec<(usize, u32, M)> = Vec::with_capacity(fc.len());
        for &w1 in &fc {
            let mut unl = 0usize;
            for &su in &live_stuck {
                if let Some(pid) = vs.val_to_id.get(w1 ^ vs.vals[su as usize]) {
                    if vs.level[pid as usize] < cap {
                        unl += 1;
                    }
                }
            }
            scored.push((unl, w1.popcnt(), w1));
        }
        scored.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

        // Pick top 4 head + 2 random tail
        let mut firsts: Vec<M> = scored.iter().take(4).map(|x| x.2).collect();
        if scored.len() > 4 {
            for _ in 0..2 {
                let idx = 4 + rng.usize(scored.len() - 4);
                let w = scored[idx].2;
                if !firsts.contains(&w) {
                    firsts.push(w);
                }
            }
        }

        for w1 in firsts {
            let mk2 = vs.journal_mark();
            if vs.add(w1, false).is_none() || vs.ok() {
                vs.rollback(mk2);
                continue;
            }
            vs.valid_repairs(&mut sec_buf, &[v_mask, w1], 256);
            if !sec_buf.is_empty() {
                rank_repairs(vs, &mut sec_buf, rng, 6);
                for &w2 in sec_buf.iter().take(6) {
                    let mk3 = vs.journal_mark();
                    if let Some(nid2) = vs.add(w2, false) {
                        if vs.ok() {
                            local_peel(vs, nid2);
                            vs.trim();
                            if vs.val_to_id.get(w1).is_some() && vs.val_to_id.get(w2).is_some() {
                                let gc = vs.gate_count();
                                if gc <= max_gates
                                    && best_res.map_or(true, |(bg, _, _, _)| gc < bg)
                                {
                                    best_res = Some((gc, vid, w1, w2));
                                }
                            }
                        }
                    }
                    vs.rollback(mk3);
                }
            }
            vs.rollback(mk2);
            if best_res.is_some() {
                break;
            }
        }
        vs.rollback(mk);
        if best_res.is_some() {
            break;
        }
    }

    if let Some((_, vid, w1, w2)) = best_res {
        vs.remove_many(&[vid], false);
        vs.add(w1, false);
        if let Some(nid2) = vs.add(w2, false) {
            local_peel(vs, nid2);
            vs.trim();
        }
        vs.commit_all();
        dead_mask.clear();
        stats.exp_acc += 1;
        return true;
    }
    false
}

/// Helper: pick a connected witness cone of `k` helpers (matches `XORFlux v9` `cone_pick`!).
fn cone_pick<M: Mask>(vs: &FlatValueSet<M>, rng: &mut Rng, k: usize, out: &mut Vec<u16>) {
    out.clear();
    let Some(seed) = vs.random_helper(rng) else {
        return;
    };
    out.push(seed);
    let mut cand: Vec<u16> = Vec::with_capacity(16);
    while out.len() < k {
        cand.clear();
        for &u in out.iter() {
            let pa = vs.par_a[u as usize];
            let pb = vs.par_b[u as usize];
            for p in [pa, pb] {
                if p != u16::MAX
                    && (p as usize) >= vs.n_in
                    && !vs.is_target[p as usize]
                    && !out.contains(&p)
                    && !cand.contains(&p)
                {
                    if vs.kids[p as usize].iter().all(|c| out.contains(c)) {
                        cand.push(p);
                    }
                }
            }
            for &c in &vs.kids[u as usize] {
                if !vs.is_target[c as usize] && !out.contains(&c) && !cand.contains(&c) {
                    cand.push(c);
                }
            }
        }
        if cand.is_empty() {
            // Fallback: any parent or triple partner
            for &u in out.iter() {
                let pa = vs.par_a[u as usize];
                let pb = vs.par_b[u as usize];
                for p in [pa, pb] {
                    if p != u16::MAX
                        && (p as usize) >= vs.n_in
                        && !vs.is_target[p as usize]
                        && !out.contains(&p)
                        && !cand.contains(&p)
                    {
                        cand.push(p);
                    }
                }
            }
            if cand.is_empty() {
                break;
            }
        }
        out.push(cand[rng.usize(cand.len())]);
    }
}

/// MOVE 4 (SUPERCHARGED!): Full Cost-Weighted `lns.rebuild` + Middle-Cut Layer Rebalancing +
/// Non-Earliest `DeadlineBeam` + Near-Miss `peel` + `slack_peel`!
fn move_lns_rebuild<M: Mask>(
    vs: &mut FlatValueSet<M>,
    beam: &mut DeadlineBeam,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    pool: &mut MaskRing<M>,
    hot: &mut MaskRing<M>,
    max_gates: usize,
    enable_deadline: bool,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;

    let helpers: Vec<u16> = vs
        .alive_list
        .iter()
        .copied()
        .filter(|&id| (id as usize) >= vs.n_in && !vs.is_target[id as usize])
        .collect();
    if helpers.is_empty() {
        return (false, false);
    }
    stats.lns_props += 1;

    // 1. Destroy operator selection: 35% small, 35% cone, 15% middle_cut, 15% big
    let op_r = rng.f64();
    let mut victims: Vec<u16> = Vec::with_capacity(24);
    let op_kind: u8; // 0=small, 1=cone, 2=middle_cut, 3=big
    let per_victim_inj: usize;

    if op_r < 0.35 {
        op_kind = 0;
        per_victim_inj = 0;
        let k = (1 + rng.usize(3)).min(helpers.len());
        let mut idx = helpers.clone();
        rng.shuffle(&mut idx);
        victims.extend_from_slice(&idx[..k]);
    } else if op_r < 0.70 {
        op_kind = 1;
        per_victim_inj = 3;
        let k = (3 + rng.usize(10)).min(helpers.len());
        cone_pick(vs, rng, k, &mut victims);
    } else if op_r < 0.85 && cap >= 3 {
        // BREAKTHROUGH: Middle-Cut Layer Rebalancing (M = R * L)!
        op_kind = 2;
        per_victim_inj = 3;
        let d_mid = 1 + (rng.usize((cap - 1) as usize) as u16);
        let mut layer_h: Vec<u16> = helpers
            .iter()
            .copied()
            .filter(|&h| vs.level[h as usize] == d_mid)
            .collect();
        if layer_h.is_empty() {
            layer_h = helpers.clone();
        }
        rng.shuffle(&mut layer_h);
        let k = (6 + rng.usize(10)).min(layer_h.len());
        victims.extend_from_slice(&layer_h[..k]);
    } else {
        op_kind = 3;
        per_victim_inj = 2;
        let k = (10 + rng.usize(14)).min(helpers.len());
        let mut idx = helpers.clone();
        rng.shuffle(&mut idx);
        victims.extend_from_slice(&idx[..k]);
    }

    // 2. Build candidate bank (pool/hot draws + kept^kept + common-pivot injection!)
    let mut kept_slots: Vec<u16> = Vec::with_capacity(vs.alive_list.len());
    for &id in &vs.alive_list {
        if !victims.contains(&id) {
            kept_slots.push(id);
        }
    }
    let draws = 20 + rng.usize(24);
    let mut extras: Vec<M> = Vec::with_capacity(draws * 2 + 32);
    let mut seen_e: HashSet<M> = HashSet::with_capacity(draws * 2 + 64);
    let mut push_e = |m: M| {
        if m.popcnt() > 1
            && m.min_depth_lb() < cap
            && vs.val_to_id.get(m).is_none()
            && seen_e.insert(m)
        {
            extras.push(m);
        }
    };

    for _ in 0..draws {
        let src = if !hot.is_empty() && rng.f64() < 0.35 {
            hot.draw(rng)
        } else {
            pool.draw(rng)
        };
        if let Some(m) = src {
            push_e(m);
        }
    }
    let nk = kept_slots.len();
    if nk >= 2 {
        for _ in 0..draws {
            let a = kept_slots[rng.usize(nk)];
            let b = kept_slots[rng.usize(nk)];
            if a != b && vs.level[a as usize] + 1 < cap && vs.level[b as usize] + 1 < cap {
                push_e(vs.vals[a as usize] ^ vs.vals[b as usize]);
            }
        }
    }
    if per_victim_inj > 0 {
        for &vid in &victims {
            let vm = vs.vals[vid as usize];
            for _ in 0..per_victim_inj {
                let r = kept_slots[rng.usize(nk)];
                push_e(vm ^ vs.vals[r as usize]);
            }
            // Input-XOR pivot
            let inp = rng.usize(vs.n_in);
            push_e(vm ^ M::bit(inp));
        }
    }
    if extras.is_empty() {
        return (false, false);
    }

    // 3. Add bank inside journal & set slot preference costs (kept=1, extra=2, victim=10)!
    let mk_outer = vs.journal_mark();
    let mut extra_ids: Vec<u16> = Vec::with_capacity(extras.len());
    for &m in &extras {
        if let Some(id) = vs.add(m, false) {
            if vs.level[id as usize] <= cap {
                extra_ids.push(id);
            }
        }
    }
    if extra_ids.is_empty() {
        vs.rollback(mk_outer);
        return (false, false);
    }

    let nslots = vs.vals.len();
    let mut cost = vec![1.0f64; nslots];
    let mut is_extra = vec![false; nslots];
    for &eid in &extra_ids {
        cost[eid as usize] = 2.0;
        is_extra[eid as usize] = true;
    }
    for &vid in &victims {
        cost[vid as usize] = 10.0;
    }

    // 4. Dual extraction: fast cost-weighted `extract_greedy` + non-earliest `DeadlineBeam`!
    let mut chosen: Vec<u16> = Vec::with_capacity(g_before + 16);
    let mut have = vs.extract_greedy(&cost, rng, 0.25, &mut chosen);

    let run_beam = enable_deadline
        && ((op_kind != 3 && rng.f64() < 0.30)
            || (have && chosen.len() <= g_before + 3 && rng.f64() < 0.55));
    if run_beam {
        let mut d_chosen: Vec<u16> = Vec::with_capacity(g_before + 16);
        let inc_opt = if have { Some(chosen.as_slice()) } else { None };
        if beam.run(vs, &cost, inc_opt, rng, 6, 360, &mut d_chosen) {
            if !have || d_chosen.len() <= chosen.len() {
                chosen = d_chosen;
                have = true;
            }
        }
    }

    if !have {
        vs.rollback(mk_outer);
        return (false, false);
    }

    // Fast check if rebuild re-chose the exact old set!
    let same = chosen.len() == g_before && !chosen.iter().any(|&s| is_extra[s as usize]);
    if same {
        vs.rollback(mk_outer);
        return (false, false);
    }

    // 5. Retain chosen & trim, then peel near-misses!
    vs.retain_slots(&chosen);
    vs.trim();
    let size1 = vs.gate_count();
    if size1 > g_before && size1 <= g_before + 4 {
        vs.peel(rng, 2);
        if use_slack_peel && vs.gate_count() <= g_before + 2 {
            stats.slack_drops += vs.slack_peel(1) as u64;
        }
    }

    let g_after = vs.gate_count();
    let d_after = vs.max_target_depth();
    if vs.ok() && (g_after < g_before || g_after <= max_gates) {
        // Record newly adopted masks in `pool` and `hot`!
        let mut actually_new = false;
        for &m in &extras {
            if vs.val_to_id.get(m).is_some() {
                pool.add(m);
                hot.add(m);
                actually_new = true;
            }
        }
        let strict = g_after < g_before || (g_after == g_before && d_after < d_before);
        if !actually_new && !strict {
            vs.rollback(mk_outer);
            return (false, false);
        }
        if strict && use_slack_peel {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }
        vs.commit_all();
        dead_mask.clear();
        stats.lns_acc += 1;
        if vs.gate_count() < g_before {
            stats.lns_wins += 1;
        }
        return (true, vs.gate_count() < g_before || (vs.gate_count() == g_before && d_after < d_before));
    }

    vs.rollback(mk_outer);
    (false, false)
}

/// MOVE 5 (BREAKTHROUGH G1!): Internal Sub-DAG Slice Dualization -> Bank Extraction!
fn move_slice_dual<M: Mask>(
    vs: &mut FlatValueSet<M>,
    beam: &mut DeadlineBeam,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    pool: &mut MaskRing<M>,
    hot: &mut MaskRing<M>,
    max_gates: usize,
    enable_deadline: bool,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;
    stats.sdual_props += 1;

    let (victims, dual_masks) = generate_slice_dual_masks(vs, rng, 60);
    if dual_masks.is_empty() {
        return (false, false);
    }

    let mk = vs.journal_mark();
    let mut added_ids: Vec<u16> = Vec::with_capacity(dual_masks.len());
    for &m in &dual_masks {
        if let Some(id) = vs.add(m, false) {
            if vs.level[id as usize] <= cap {
                added_ids.push(id);
            }
        }
    }
    if added_ids.is_empty() {
        vs.rollback(mk);
        return (false, false);
    }

    let nslots = vs.vals.len();
    let mut cost = vec![1.0f64; nslots];
    for &eid in &added_ids {
        cost[eid as usize] = 1.5;
    }
    for &vid in &victims {
        if (vid as usize) < nslots {
            cost[vid as usize] = 10.0;
        }
    }

    let mut chosen: Vec<u16> = Vec::with_capacity(g_before + 16);
    let mut have = vs.extract_greedy(&cost, rng, 0.20, &mut chosen);
    if enable_deadline {
        let mut d_chosen: Vec<u16> = Vec::with_capacity(g_before + 16);
        let inc_opt = if have { Some(chosen.as_slice()) } else { None };
        if beam.run(vs, &cost, inc_opt, rng, 6, 420, &mut d_chosen) {
            if !have || d_chosen.len() <= chosen.len() {
                chosen = d_chosen;
                have = true;
            }
        }
    }
    if !have {
        vs.rollback(mk);
        return (false, false);
    }

    vs.retain_slots(&chosen);
    vs.trim();
    if vs.gate_count() > g_before && vs.gate_count() <= g_before + 5 {
        vs.peel(rng, 2);
        if use_slack_peel && vs.gate_count() <= g_before + 2 {
            stats.slack_drops += vs.slack_peel(1) as u64;
        }
    }

    let g_after = vs.gate_count();
    let d_after = vs.max_target_depth();
    if vs.ok() && (g_after < g_before || g_after <= max_gates) {
        let mut adopted = false;
        for &m in &dual_masks {
            if vs.val_to_id.get(m).is_some() {
                pool.add(m);
                hot.add(m);
                adopted = true;
            }
        }
        let strict = g_after < g_before || (g_after == g_before && d_after < d_before);
        if !adopted && !strict {
            vs.rollback(mk);
            return (false, false);
        }
        vs.commit_all();
        dead_mask.clear();
        stats.sdual_acc += 1;
        if g_after < g_before {
            stats.sdual_wins += 1;
        }
        return (true, strict);
    }
    vs.rollback(mk);
    (false, false)
}

/// MOVE 6 (G7-B BREAKTHROUGH!): Middle-Cut Basis Pivot (`M = R * L` layer rebalancing for d=3..12)!
/// Picks a high-fanout hub `v` at `level == cap/2`, pivots `p = v ^ u` against sibling cut wires `u`,
/// generates coupled downstream compensations `{c ^ u | c in kids[v]}`, and extracts via `DeadlineBeam`!
fn move_middle_cut_pivot<M: Mask>(
    vs: &mut FlatValueSet<M>,
    beam: &mut DeadlineBeam,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    pool: &mut MaskRing<M>,
    hot: &mut MaskRing<M>,
    max_gates: usize,
    enable_deadline: bool,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;
    if cap < 3 {
        return (false, false);
    }
    stats.mcut_props += 1;
    let d_cut = (cap / 2).max(1);

    let mut cut_hubs: Vec<u16> = Vec::with_capacity(64);
    let mut cut_sibs: Vec<u16> = Vec::with_capacity(96);
    for &id in &vs.alive_list {
        let lv = vs.level[id as usize];
        if lv <= d_cut {
            cut_sibs.push(id);
            if lv == d_cut && (id as usize) >= vs.n_in && !vs.is_target[id as usize] && vs.kids[id as usize].len() >= 2 {
                cut_hubs.push(id);
            }
        }
    }
    if cut_hubs.is_empty() || cut_sibs.len() < 4 {
        return (false, false);
    }

    // Pick 1..2 cut hubs and generate basis pivots p = v ^ u + coupled children c ^ u!
    let mut victims: Vec<u16> = Vec::with_capacity(8);
    let mut extras: Vec<M> = Vec::with_capacity(48);
    let mut seen: HashSet<M> = HashSet::with_capacity(64);
    let n_hubs = if cut_hubs.len() >= 2 && rng.f64() < 0.45 { 2 } else { 1 };
    for _ in 0..n_hubs {
        let v = cut_hubs[rng.usize(cut_hubs.len())];
        if victims.contains(&v) {
            continue;
        }
        victims.push(v);
        let vm = vs.vals[v as usize];
        // Penalize exclusive parents of v too so L-side can also shrink!
        for p in [vs.par_a[v as usize], vs.par_b[v as usize]] {
            if p != u16::MAX && (p as usize) >= vs.n_in && !vs.is_target[p as usize] && vs.kids[p as usize].len() == 1 {
                victims.push(p);
            }
        }
        for _ in 0..4 {
            let u = cut_sibs[rng.usize(cut_sibs.len())];
            if u == v {
                continue;
            }
            let um = vs.vals[u as usize];
            let piv = vm ^ um;
            if piv.popcnt() > 1 && vs.val_to_id.get(piv).is_none() && seen.insert(piv) {
                extras.push(piv);
            }
            for &c in &vs.kids[v as usize] {
                let comp = vs.vals[c as usize] ^ um;
                if comp.popcnt() > 1 && vs.val_to_id.get(comp).is_none() && seen.insert(comp) {
                    extras.push(comp);
                }
            }
        }
    }
    // Also inject a few hot masks to bridge across the cut!
    for _ in 0..10 {
        if let Some(hm) = hot.draw(rng) {
            if vs.val_to_id.get(hm).is_none() && seen.insert(hm) {
                extras.push(hm);
            }
        }
    }
    if extras.is_empty() {
        return (false, false);
    }

    let mk = vs.journal_mark();
    let mut added: Vec<u16> = Vec::with_capacity(extras.len());
    for &m in &extras {
        if let Some(id) = vs.add(m, false) {
            if vs.level[id as usize] <= cap {
                added.push(id);
            }
        }
    }
    if added.is_empty() {
        vs.rollback(mk);
        return (false, false);
    }

    let nslots = vs.vals.len();
    let mut cost = vec![1.0f64; nslots];
    for &eid in &added {
        cost[eid as usize] = 1.5;
    }
    for &vid in &victims {
        if (vid as usize) < nslots {
            cost[vid as usize] = 10.0;
        }
    }

    let mut chosen: Vec<u16> = Vec::with_capacity(g_before + 16);
    let mut have = vs.extract_greedy(&cost, rng, 0.20, &mut chosen);
    if enable_deadline {
        let mut dc = Vec::with_capacity(g_before + 16);
        let inc = if have { Some(chosen.as_slice()) } else { None };
        if beam.run(vs, &cost, inc, rng, 6, 400, &mut dc) && (!have || dc.len() <= chosen.len()) {
            chosen = dc;
            have = true;
        }
    }
    if !have {
        vs.rollback(mk);
        return (false, false);
    }

    vs.retain_slots(&chosen);
    vs.trim();
    if vs.gate_count() > g_before && vs.gate_count() <= g_before + 4 {
        vs.peel(rng, 2);
        if use_slack_peel && vs.gate_count() <= g_before + 2 {
            stats.slack_drops += vs.slack_peel(1) as u64;
        }
    }

    let g_after = vs.gate_count();
    let d_after = vs.max_target_depth();
    if vs.ok() && (g_after < g_before || g_after <= max_gates) {
        let mut adopted = false;
        for &m in &extras {
            if vs.val_to_id.get(m).is_some() {
                pool.add(m);
                hot.add(m);
                adopted = true;
            }
        }
        let strict = g_after < g_before || (g_after == g_before && d_after < d_before);
        if !adopted && !strict {
            vs.rollback(mk);
            return (false, false);
        }
        vs.commit_all();
        dead_mask.clear();
        stats.mcut_acc += 1;
        if g_after < g_before {
            stats.mcut_wins += 1;
        }
        return (true, strict);
    }
    vs.rollback(mk);
    (false, false)
}

/// MOVE 7 (G7-A BREAKTHROUGH!): Multi-Tier Connected Cone-Ruin Saddle Escape + Tabu Mask Banning!
/// Ruins a connected cone of `k = 4..7` helpers, bans their masks in `tabu`, injects slice-dual +
/// hot + pair-sum replacements, and allows a controlled `+2..+3` gate jump into a disjoint basin!
fn move_tabu_cone_ruin<M: Mask>(
    vs: &mut FlatValueSet<M>,
    beam: &mut DeadlineBeam,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    tabu: &mut EpochMaskSet<M>,
    pool: &mut MaskRing<M>,
    hot: &mut MaskRing<M>,
    max_gates: usize,
    enable_deadline: bool,
    macro_mode: bool,
    stats: &mut MoveStats,
) -> bool {
    let g_before = vs.gate_count();
    let cap = vs.depth_cap;
    stats.ruin_props += 1;

    let k = if macro_mode {
        7 + rng.usize(8) // 7..14 gate macro-cone ruin (breaks 460-gate low-d basins!)
    } else if cap >= 12 {
        5 + rng.usize(7)
    } else {
        4 + rng.usize(4)
    };
    let mut victims: Vec<u16> = Vec::with_capacity(k);
    cone_pick(vs, rng, k, &mut victims);
    if victims.len() < 2 {
        return false;
    }
    let victim_masks: Vec<M> = victims.iter().map(|&v| vs.vals[v as usize]).collect();

    let mut extras: Vec<M> = Vec::with_capacity(96);
    let mut seen: HashSet<M> = HashSet::with_capacity(128);
    // Mix Slice-Dual masks + Hot/Pool masks + Victim-neighbor pair sums!
    let n_sd = if macro_mode { 40 } else { 28 };
    let n_hp = if macro_mode { 36 } else { 24 };
    let (_, sd_masks) = generate_slice_dual_masks(vs, rng, n_sd);
    for m in sd_masks {
        if m.popcnt() > 1 && vs.val_to_id.get(m).is_none() && seen.insert(m) {
            extras.push(m);
        }
    }
    for _ in 0..n_hp {
        let src = if !hot.is_empty() && rng.f64() < 0.55 { hot.draw(rng) } else { pool.draw(rng) };
        if let Some(m) = src {
            if m.popcnt() > 1 && vs.val_to_id.get(m).is_none() && seen.insert(m) {
                extras.push(m);
            }
        }
    }
    let kept: Vec<u16> = vs.alive_list.iter().copied().filter(|id| !victims.contains(id)).collect();
    if kept.len() >= 2 {
        for &vm in &victim_masks {
            for _ in 0..3 {
                let r = kept[rng.usize(kept.len())];
                let m = vm ^ vs.vals[r as usize];
                if m.popcnt() > 1 && vs.val_to_id.get(m).is_none() && seen.insert(m) {
                    extras.push(m);
                }
            }
        }
    }
    if extras.is_empty() {
        return false;
    }

    let mk = vs.journal_mark();
    let mut added: Vec<u16> = Vec::with_capacity(extras.len());
    for &m in &extras {
        if let Some(id) = vs.add(m, false) {
            if vs.level[id as usize] <= cap {
                added.push(id);
            }
        }
    }
    if added.is_empty() {
        vs.rollback(mk);
        return false;
    }

    let nslots = vs.vals.len();
    let mut cost = vec![1.0f64; nslots];
    let extra_pen = if macro_mode { 1.02 } else if cap >= 12 { 1.05 } else { 1.4 };
    for &eid in &added {
        cost[eid as usize] = extra_pen;
    }
    for &vid in &victims {
        if (vid as usize) < nslots {
            cost[vid as usize] = 35.0; // Strongly force replacement of ruined cone!
        }
    }

    let mut chosen: Vec<u16> = Vec::with_capacity(g_before + 16);
    let mut have = vs.extract_greedy(&cost, rng, 0.30, &mut chosen);
    if enable_deadline {
        let mut dc = Vec::with_capacity(g_before + 16);
        let inc = if have { Some(chosen.as_slice()) } else { None };
        if beam.run(vs, &cost, inc, rng, 5, 320, &mut dc) && (!have || dc.len() <= chosen.len()) {
            chosen = dc;
            have = true;
        }
    }
    if !have {
        vs.rollback(mk);
        return false;
    }

    vs.retain_slots(&chosen);
    vs.trim();
    if vs.gate_count() > max_gates && vs.gate_count() <= max_gates + 3 {
        vs.peel(rng, 2);
    }

    let evicted = victim_masks.iter().filter(|&&m| vs.val_to_id.get(m).is_none()).count();
    if vs.ok() && vs.gate_count() <= max_gates && evicted >= 1 {
        tabu.clear();
        for &m in &victim_masks {
            if vs.val_to_id.get(m).is_none() {
                tabu.insert(m);
            }
        }
        for &m in &extras {
            if vs.val_to_id.get(m).is_some() {
                pool.add(m);
                hot.add(m);
            }
        }
        vs.commit_all();
        dead_mask.clear();
        stats.ruin_acc += 1;
        return true;
    }
    vs.rollback(mk);
    false
}

/// MOVE 8 (G12-B BREAKTHROUGH!): Exact 4-Wire & 3-Wire Orthogonal Associativity Basis Rotation
/// (`move_quad_reassociate` — Native Micro-G11 across ALL layers 1..D!).
/// Finds gates `z = (a^b) ^ (c^d)` or `z = (a^b) ^ v` whose orthogonal rotation `(a^c, b^d)` or
/// `(a^d, b^c)` hits an ALREADY-ALIVE wire or high `p2` reuse, executing an instant -1/-2 collapse
/// or structural 2-for-2 orthogonal basis rotation unreachable by single-victim `remove1`!
fn move_quad_reassociate<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    cands_buf: &mut Vec<M>,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;
    let n_alive = vs.alive_list.len();
    if n_alive <= vs.n_in + 4 {
        return (false, false);
    }
    stats.quad_props += 1;

    // Fast zero-journal pre-screen over 8 random live gates z!
    // Candidate tuple: (score, is_4wire, u, v, p_mask, q_mask)
    let mut best_cand: Option<(u32, bool, u16, u16, M, M)> = None;
    for _ in 0..8 {
        let z = vs.alive_list[rng.usize(n_alive)];
        if (z as usize) < vs.n_in {
            continue;
        }
        let u = vs.par_a[z as usize];
        let v = vs.par_b[z as usize];
        if u == u16::MAX || v == u16::MAX {
            continue;
        }
        let u_ok = (u as usize) >= vs.n_in && !vs.is_target[u as usize] && vs.kids[u as usize].len() <= 2;
        let v_ok = (v as usize) >= vs.n_in && !vs.is_target[v as usize] && vs.kids[v as usize].len() <= 2;

        if u_ok && v_ok {
            let a = vs.par_a[u as usize];
            let b = vs.par_b[u as usize];
            let c = vs.par_a[v as usize];
            let d = vs.par_b[v as usize];
            if a == u16::MAX || b == u16::MAX || c == u16::MAX || d == u16::MAX {
                continue;
            }
            if a == c || a == d || b == c || b == d {
                continue;
            }
            let (la, lb, lc, ld) = (
                vs.level[a as usize],
                vs.level[b as usize],
                vs.level[c as usize],
                vs.level[d as usize],
            );
            let (va, vb, vc, vd) = (
                vs.vals[a as usize],
                vs.vals[b as usize],
                vs.vals[c as usize],
                vs.vals[d as usize],
            );
            let rots = [
                (va ^ vc, la.max(lc) + 1, vb ^ vd, lb.max(ld) + 1),
                (va ^ vd, la.max(ld) + 1, vb ^ vc, lb.max(lc) + 1),
            ];
            for (pm, tp, qm, tq) in rots {
                if pm.is_zero() || qm.is_zero() || tp.max(tq) + 1 > cap {
                    continue;
                }
                if pm == vs.vals[u as usize] || pm == vs.vals[v as usize] {
                    continue;
                }
                let mut sc = 0u32;
                if pm.popcnt() <= 1 || vs.val_to_id.get(pm).is_some() {
                    sc += 100;
                }
                if qm.popcnt() <= 1 || vs.val_to_id.get(qm).is_some() {
                    sc += 100;
                }
                if vs.use_p2 {
                    sc += vs.p2.count_of(pm).min(20) + vs.p2.count_of(qm).min(20);
                }
                if best_cand.map_or(true, |bc| sc > bc.0) {
                    best_cand = Some((sc, true, u, v, pm, qm));
                }
            }
        } else if u_ok || v_ok {
            // 3-wire rotation: z = (a ^ b) ^ other
            let (h, other) = if u_ok { (u, v) } else { (v, u) };
            let a = vs.par_a[h as usize];
            let b = vs.par_b[h as usize];
            if a == u16::MAX || b == u16::MAX || a == other || b == other {
                continue;
            }
            let (la, lb, lo) = (vs.level[a as usize], vs.level[b as usize], vs.level[other as usize]);
            let (va, vb, vo) = (vs.vals[a as usize], vs.vals[b as usize], vs.vals[other as usize]);
            let rots = [
                (va ^ vo, la.max(lo) + 1, lb),
                (vb ^ vo, lb.max(lo) + 1, la),
            ];
            for (pm, tp, l_rem) in rots {
                if pm.is_zero() || tp.max(l_rem) + 1 > cap || pm == vs.vals[h as usize] {
                    continue;
                }
                let mut sc = 0u32;
                if pm.popcnt() <= 1 || vs.val_to_id.get(pm).is_some() {
                    sc += 100;
                }
                if vs.use_p2 {
                    sc += vs.p2.count_of(pm).min(20);
                }
                if best_cand.map_or(true, |bc| sc > bc.0) {
                    best_cand = Some((sc, false, h, u16::MAX, pm, M::ZERO));
                }
            }
        }
    }

    let Some((sc, is_4wire, u, v, pm, qm)) = best_cand else {
        return (false, false);
    };
    // Skip zero-signal rotations 75% of the time in ~80ns without touching the journal!
    if sc == 0 && rng.f64() < 0.75 {
        return (false, false);
    }

    let mu = vs.vals[u as usize];
    let mv = if is_4wire { vs.vals[v as usize] } else { M::ZERO };
    let mk = vs.journal_mark();
    if is_4wire {
        vs.remove_many(&[u, v], false);
    } else {
        vs.remove_many(&[u], false);
    }

    if pm.popcnt() > 1 && vs.val_to_id.get(pm).is_none() {
        if let Some(nid) = vs.add(pm, false) {
            local_peel(vs, nid);
        }
    }
    if is_4wire && qm.popcnt() > 1 && vs.val_to_id.get(qm).is_none() {
        if let Some(nid) = vs.add(qm, false) {
            local_peel(vs, nid);
        }
    }

    // If 1 extra repair fixes remaining fanout-2 sibling of u or v, try fast repair!
    if !vs.ok() && vs.stuck_slice().len() <= 10 {
        let excl: [M; 2] = if is_4wire { [mu, mv] } else { [mu, mu] };
        vs.valid_repairs(cands_buf, &excl, 64);
        if !cands_buf.is_empty() {
            rank_repairs(vs, cands_buf, rng, 6);
            let mut best_rw = None;
            let mut best_rg = usize::MAX;
            for &rw in cands_buf.iter().take(6) {
                let mk2 = vs.journal_mark();
                if let Some(nid) = vs.add(rw, false) {
                    if vs.ok() {
                        local_peel(vs, nid);
                        vs.trim();
                        let gc = vs.gate_count();
                        if gc <= g_before && gc < best_rg {
                            best_rg = gc;
                            best_rw = Some(rw);
                        }
                    }
                }
                vs.rollback(mk2);
            }
            if let Some(rw) = best_rw {
                if let Some(nid) = vs.add(rw, false) {
                    local_peel(vs, nid);
                }
            }
        }
    }

    if vs.ok() {
        vs.trim();
        let gc = vs.gate_count();
        let dc = vs.max_target_depth();
        let strict = gc < g_before || (gc == g_before && dc < d_before);
        let changed = vs.val_to_id.get(mu).is_none() || (is_4wire && vs.val_to_id.get(mv).is_none());
        let ok_d = if vs.depth_cap >= 12 { dc <= vs.depth_cap } else { dc <= d_before };
        if gc < g_before || (gc == g_before && ok_d && changed) {
            if strict && use_slack_peel {
                stats.slack_drops += vs.slack_peel(2) as u64;
            }
            vs.commit_all();
            dead_mask.clear();
            stats.quad_acc += 1;
            if vs.gate_count() < g_before {
                stats.quad_wins += 1;
                return (true, true);
            }
            return (true, strict);
        }
    }
    vs.rollback(mk);
    (false, false)
}

/// MOVE 9A (G12-E BREAKTHROUGH!): Zero-Cost O(1) Global Common-Pivot Fusion (`move_pivot_collapse`)!
/// Samples high-multiplicity pair-sum collisions `k = a1^b1 = a2^b2 = a3^b3 = ...` directly from the
/// already-maintained `vs.p2.multi_pairs` arena, injects the highest-fanout golden pivot `k`, and
/// runs aggressive local+slack peeling to collapse 2..4 redundant helpers in one atomic step!
fn move_pivot_collapse<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    hot: &mut MaskRing<M>,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    if !vs.use_p2 {
        return (false, false);
    }
    let mp_len = vs.p2.multi_pairs.len();
    if mp_len == 0 {
        return (false, false);
    }
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;
    stats.piv_props += 1;

    // Sample 18 random collision buckets in ~90ns and pick the highest-reuse live missing pivot k!
    let mut best_k: Option<(usize, M)> = None;
    for _ in 0..18 {
        let vec = &vs.p2.multi_pairs[rng.usize(mp_len)];
        if vec.len() < 2 {
            continue;
        }
        let mut mask = M::ZERO;
        let mut min_lv = u16::MAX;
        let mut live_cnt = 0usize;
        for &(a, b) in vec {
            if !vs.alive[a as usize] || !vs.alive[b as usize] {
                continue;
            }
            let m = vs.vals[a as usize] ^ vs.vals[b as usize];
            if mask.is_zero() {
                mask = m;
            } else if m != mask {
                continue;
            }
            let lv = vs.level[a as usize].max(vs.level[b as usize]) + 1;
            if lv < min_lv {
                min_lv = lv;
            }
            live_cnt += 1;
        }
        if live_cnt >= 2
            && !mask.is_zero()
            && mask.popcnt() > 1
            && min_lv < cap
            && vs.val_to_id.get(mask).is_none()
        {
            if best_k.map_or(true, |(bc, _)| live_cnt > bc) {
                best_k = Some((live_cnt, mask));
            }
        }
    }

    let Some((_, k_mask)) = best_k else {
        return (false, false);
    };

    let mk = vs.journal_mark();
    let Some(nid) = vs.add(k_mask, false) else {
        vs.rollback(mk);
        return (false, false);
    };
    if !vs.ok() {
        vs.rollback(mk);
        return (false, false);
    }
    local_peel(vs, nid);
    local_peel(vs, nid);
    vs.trim();
    if use_slack_peel && vs.gate_count() <= g_before + 1 {
        stats.slack_drops += vs.slack_peel(2) as u64;
    }

    let gc = vs.gate_count();
    let dc = vs.max_target_depth();
    let kept = vs.val_to_id.get(k_mask).is_some();
    let strict = gc < g_before || (gc == g_before && dc < d_before);
    let ok_d = if cap >= 12 { dc <= cap } else { dc <= d_before };
    if vs.ok() && (strict || (gc == g_before && ok_d && kept)) {
        if kept {
            hot.add(k_mask);
        }
        vs.commit_all();
        dead_mask.clear();
        stats.piv_acc += 1;
        if gc < g_before {
            stats.piv_wins += 1;
            return (true, true);
        }
        return (true, strict);
    }
    vs.rollback(mk);
    (false, false)
}

/// Exact O(V) backward required-depth sweep: `d_req[u] = max legal depth for wire u without exceeding cap`.
fn compute_exact_d_req<M: Mask>(vs: &FlatValueSet<M>, out: &mut Vec<u16>) {
    let n = vs.vals.len();
    let cap = vs.depth_cap;
    out.clear();
    out.resize(n, cap);
    let mut ord: Vec<u16> = vs.alive_list.clone();
    ord.sort_unstable_by(|&a, &b| vs.level[b as usize].cmp(&vs.level[a as usize]));
    for &u in &ord {
        let uu = u as usize;
        let mut req = cap;
        for &c in &vs.kids[uu] {
            if vs.alive[c as usize] {
                let rc = out[c as usize].saturating_sub(1);
                if rc < req {
                    req = rc;
                }
            }
        }
        out[uu] = req;
    }
}

/// Exact symmetric difference size between two sorted mask slices (O(|a| + |b|)).
fn sym_diff_sorted<M: Mask>(a: &[M], b: &[M]) -> usize {
    let (mut i, mut j, mut diff) = (0usize, 0usize, 0usize);
    while i < a.len() && j < b.len() {
        if a[i] < b[j] {
            diff += 1;
            i += 1;
        } else if b[j] < a[i] {
            diff += 1;
            j += 1;
        } else {
            i += 1;
            j += 1;
        }
    }
    diff + (a.len() - i) + (b.len() - j)
}

fn sorted_circuit_masks<M: Mask>(mat: &Matrix<M>, c: &Circuit) -> Vec<M> {
    let (vals, _) = c.eval::<M>();
    let mut ms: Vec<M> = vals[mat.cols..].iter().copied().filter(|m| !m.is_zero()).collect();
    ms.sort_unstable();
    ms.dedup();
    ms
}

/// MOVE 9B (G35-v2 — HyperFlux v24!): Exact `d_req`-Filtered Global O(G) Non-Local k-Way Associative Pivot-Hoisting!
fn move_global_hoist<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    hot: &mut MaskRing<M>,
    hoist_buf: &mut Vec<(M, u16, bool)>,
    d_req_buf: &mut Vec<u16>,
    strict_only: bool,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let n_alive = vs.alive_list.len();
    if n_alive <= vs.n_in + 6 {
        return (false, false);
    }
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;
    stats.hoist_props += 1;
    compute_exact_d_req(vs, d_req_buf);

    hoist_buf.clear();
    let n_in = vs.n_in;
    for &z in &vs.alive_list {
        if (z as usize) < n_in {
            continue;
        }
        let rz = d_req_buf[z as usize];
        let u = vs.par_a[z as usize];
        let v = vs.par_b[z as usize];
        if u == u16::MAX || v == u16::MAX {
            continue;
        }
        let u_fo = if (u as usize) >= n_in && !vs.is_target[u as usize] {
            vs.kids[u as usize].len()
        } else {
            99
        };
        let v_fo = if (v as usize) >= n_in && !vs.is_target[v as usize] {
            vs.kids[v as usize].len()
        } else {
            99
        };

        if u_fo <= 2 {
            let a = vs.par_a[u as usize];
            let b = vs.par_b[u as usize];
            if a != u16::MAX && b != u16::MAX && a != v && b != v {
                let (la, lb, lv) = (vs.level[a as usize], vs.level[b as usize], vs.level[v as usize]);
                let (va, vb, vv) = (vs.vals[a as usize], vs.vals[b as usize], vs.vals[v as usize]);
                let mu = vs.vals[u as usize];
                let fo1 = u_fo == 1;
                let p1 = va ^ vv;
                if !p1.is_zero() && p1 != mu && (la.max(lv) + 1).max(lb) + 1 <= rz {
                    hoist_buf.push((p1, u, fo1));
                }
                let p2 = vb ^ vv;
                if !p2.is_zero() && p2 != mu && (lb.max(lv) + 1).max(la) + 1 <= rz {
                    hoist_buf.push((p2, u, fo1));
                }
            }
        }
        if v_fo <= 2 {
            let c = vs.par_a[v as usize];
            let d = vs.par_b[v as usize];
            if c != u16::MAX && d != u16::MAX && c != u && d != u {
                let (lc, ld, lu) = (vs.level[c as usize], vs.level[d as usize], vs.level[u as usize]);
                let (vc, vd, vu) = (vs.vals[c as usize], vs.vals[d as usize], vs.vals[u as usize]);
                let mv = vs.vals[v as usize];
                let fo1 = v_fo == 1;
                let p1 = vc ^ vu;
                if !p1.is_zero() && p1 != mv && (lc.max(lu) + 1).max(ld) + 1 <= rz {
                    hoist_buf.push((p1, v, fo1));
                }
                let p2 = vd ^ vu;
                if !p2.is_zero() && p2 != mv && (ld.max(lu) + 1).max(lc) + 1 <= rz {
                    hoist_buf.push((p2, v, fo1));
                }
            }
        }
        if u_fo == 1 && v_fo == 1 {
            let (a, b) = (vs.par_a[u as usize], vs.par_b[u as usize]);
            let (c, d) = (vs.par_a[v as usize], vs.par_b[v as usize]);
            if a != u16::MAX && b != u16::MAX && c != u16::MAX && d != u16::MAX
                && a != c && a != d && b != c && b != d
            {
                let (la, lb, lc, ld) = (
                    vs.level[a as usize], vs.level[b as usize],
                    vs.level[c as usize], vs.level[d as usize],
                );
                let (va, vb, vc, vd) = (
                    vs.vals[a as usize], vs.vals[b as usize],
                    vs.vals[c as usize], vs.vals[d as usize],
                );
                if (la.max(lc) + 1).max(lb.max(ld) + 1) + 1 <= rz {
                    let ac = va ^ vc;
                    let bd = vb ^ vd;
                    if !ac.is_zero() && ac != vs.vals[u as usize] && ac != vs.vals[v as usize] {
                        hoist_buf.push((ac, u, false));
                    }
                    if !bd.is_zero() && bd != vs.vals[u as usize] && bd != vs.vals[v as usize] {
                        hoist_buf.push((bd, v, false));
                    }
                }
                if (la.max(ld) + 1).max(lb.max(lc) + 1) + 1 <= rz {
                    let ad = va ^ vd;
                    let bc = vb ^ vc;
                    if !ad.is_zero() && ad != vs.vals[u as usize] && ad != vs.vals[v as usize] {
                        hoist_buf.push((ad, u, false));
                    }
                    if !bc.is_zero() && bc != vs.vals[u as usize] && bc != vs.vals[v as usize] {
                        hoist_buf.push((bc, v, false));
                    }
                }
            }
        }
    }

    if hoist_buf.is_empty() {
        return (false, false);
    }
    hoist_buf.sort_unstable();

    // Group by identical pivot mask `pm`, keeping top-6 highest-leverage non-local groups!
    // Entry: `(score, exists, pm, n_helpers, helpers_array)`
    let mut top: Vec<(u32, bool, M, usize, [u16; 10])> = Vec::with_capacity(8);
    let len = hoist_buf.len();
    let mut idx = 0usize;
    while idx < len {
        let pm = hoist_buf[idx].0;
        let mut h_ids = [0u16; 10];
        let mut nh = 0usize;
        let mut fo1_cnt = 0u32;
        let mut fo2_cnt = 0u32;
        let mut j = idx;
        while j < len && hoist_buf[j].0 == pm {
            let uid = hoist_buf[j].1;
            let mut is_fo1 = hoist_buf[j].2;
            // Deduplicate `uid` within same `pm` (keep `fo1 = true` if any entry is `fo1`)
            let mut k = j + 1;
            while k < len && hoist_buf[k].0 == pm && hoist_buf[k].1 == uid {
                is_fo1 |= hoist_buf[k].2;
                k += 1;
            }
            if is_fo1 {
                fo1_cnt += 1;
                if nh < 10 {
                    // Place fo1 helpers at front so they get removed first!
                    h_ids.copy_within(0..nh.min(9), 1);
                    h_ids[0] = uid;
                    nh += 1;
                }
            } else {
                fo2_cnt += 1;
                if nh < 10 {
                    h_ids[nh] = uid;
                    nh += 1;
                }
            }
            j = k;
        }
        idx = j;

        let exists = pm.popcnt() <= 1 || vs.val_to_id.get(pm).is_some();
        let p2_cnt = if !exists && vs.use_p2 {
            vs.p2.count_of(pm).min(24)
        } else {
            0
        };
        let sc: u32 = if exists && fo1_cnt >= 1 {
            10_000 + fo1_cnt * 500 + fo2_cnt * 80
        } else if !exists && fo1_cnt >= 2 {
            5_000 + fo1_cnt * 500 + fo2_cnt * 80 + p2_cnt * 12
        } else if !exists && fo1_cnt == 1 && (fo2_cnt >= 1 || p2_cnt >= 2) {
            1_000 + fo2_cnt * 120 + p2_cnt * 18
        } else if !exists && fo2_cnt >= 2 && p2_cnt >= 1 {
            400 + fo2_cnt * 120 + p2_cnt * 18
        } else {
            0
        };
        if sc == 0 || (strict_only && sc < 5_000) {
            continue;
        }
        // Small random tie-break so repeated calls explore diverse global pivots!
        let sc_j = sc + (rng.usize(31) as u32);
        if top.len() < 6 {
            top.push((sc_j, exists, pm, nh, h_ids));
        } else {
            let mut min_p = 0usize;
            for t in 1..top.len() {
                if top[t].0 < top[min_p].0 {
                    min_p = t;
                }
            }
            if sc_j > top[min_p].0 {
                top[min_p] = (sc_j, exists, pm, nh, h_ids);
            }
        }
    }

    if top.is_empty() {
        return (false, false);
    }
    top.sort_unstable_by(|a, b| b.0.cmp(&a.0));

    let old_sig = vs.value_sig();
    for &(sc_val, exists, pm, nh, h_ids) in top.iter().take(4) {
        let mk = vs.journal_mark();
        let nid = if exists {
            vs.val_to_id.get(pm).unwrap_or(u16::MAX)
        } else {
            match vs.add(pm, false) {
                Some(id) => id,
                None => {
                    vs.rollback(mk);
                    continue;
                }
            }
        };
        if !vs.ok() {
            vs.rollback(mk);
            continue;
        }

        // Greedily kill every compatible fanout-1/2 helper made redundant by `pm`!
        let pa = if nid != u16::MAX { vs.par_a[nid as usize] } else { u16::MAX };
        let pb = if nid != u16::MAX { vs.par_b[nid as usize] } else { u16::MAX };
        for &u in &h_ids[..nh] {
            if !vs.alive[u as usize] || vs.is_target[u as usize] || u == nid || u == pa || u == pb {
                continue;
            }
            let mk_u = vs.journal_mark();
            vs.remove_many(&[u], false);
            if !vs.ok() {
                vs.rollback(mk_u);
            }
        }

        if nid != u16::MAX && vs.alive[nid as usize] {
            local_peel(vs, nid);
        }
        vs.trim();
        if use_slack_peel && vs.gate_count() <= g_before + 1 {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }

        let gc = vs.gate_count();
        let dc = vs.max_target_depth();
        let strict = gc < g_before || (gc == g_before && dc < d_before);
        let ok_d = if cap >= 12 { dc <= cap } else { dc <= d_before };
        let allow_eq = !strict_only && (sc_val >= 5_000 || rng.f64() < 0.25);
        if vs.ok() && (strict || (allow_eq && gc == g_before && ok_d && vs.value_sig() != old_sig)) {
            if !exists && vs.val_to_id.get(pm).is_some() {
                hot.add(pm);
            }
            vs.commit_all();
            dead_mask.clear();
            stats.hoist_acc += 1;
            if gc < g_before {
                stats.hoist_wins += 1;
                return (true, true);
            }
            return (true, strict);
        }
        vs.rollback(mk);
    }
    (false, false)
}

/// MOVE 9C (G43-v2 — HyperFlux v24!): Exact `d_req`-Filtered Global `R(u_1) ∩ ... ∩ R(u_k)`
/// Non-Local FO1 + FO2 + FO3 `k`-for-`1` Collision Engine with `p2`-Cascade Scoring!
fn move_global_fo1_collide<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    hot: &mut MaskRing<M>,
    col_buf: &mut Vec<(M, u16)>,
    d_req_buf: &mut Vec<u16>,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let n_alive = vs.alive_list.len();
    let n_in = vs.n_in;
    if n_alive <= n_in + 6 {
        return (false, false);
    }
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    stats.col_props += 1;
    compute_exact_d_req(vs, d_req_buf);

    col_buf.clear();
    let mut fo1_list: Vec<(u16, u16)> = Vec::with_capacity(128);
    let mut fo2_list: Vec<(u16, u16, u16)> = Vec::with_capacity(96);
    let mut fo3_list: Vec<(u16, u16, u16, u16)> = Vec::with_capacity(64);
    for &u in &vs.alive_list {
        if (u as usize) < n_in || vs.is_target[u as usize] {
            continue;
        }
        let kl = vs.kids[u as usize].len();
        if kl == 1 {
            fo1_list.push((u, vs.kids[u as usize][0]));
        } else if kl == 2 {
            fo2_list.push((u, vs.kids[u as usize][0], vs.kids[u as usize][1]));
        } else if kl == 3 {
            fo3_list.push((u, vs.kids[u as usize][0], vs.kids[u as usize][1], vs.kids[u as usize][2]));
        }
    }
    if fo1_list.len() + fo2_list.len() + fo3_list.len() < 2 {
        return (false, false);
    }

    if fo1_list.len() > 64 {
        rng.shuffle(&mut fo1_list);
        fo1_list.truncate(64);
    }
    if fo2_list.len() > 44 {
        rng.shuffle(&mut fo2_list);
        fo2_list.truncate(44);
    }
    if fo3_list.len() > 28 {
        rng.shuffle(&mut fo3_list);
        fo3_list.truncate(28);
    }

    let mut free_kills: Vec<u16> = Vec::with_capacity(8);
    for &(u, z) in &fo1_list {
        let rz = d_req_buf[z as usize];
        if rz == 0 {
            continue;
        }
        let mz = vs.vals[z as usize];
        let mu = vs.vals[u as usize];
        let mut found_free = false;
        for &a in &vs.alive_list {
            if a == u || a == z || vs.level[a as usize] >= rz {
                continue;
            }
            let p = mz ^ vs.vals[a as usize];
            if p.is_zero() || p == mu || p.min_depth_lb() >= rz {
                continue;
            }
            if let Some(b) = vs.val_to_id.get(p) {
                if !found_free && b != u && b != z && b != a && vs.level[b as usize] < rz {
                    free_kills.push(u);
                    found_free = true;
                }
            } else if vs.can_build_under(p, rz - 1) {
                col_buf.push((p, u));
            }
        }
    }

    // Tier 0: Zero-new-gate exact-slack-legal FO1 kill -> INSTANT -1 collapse!
    for &u in free_kills.iter().take(4) {
        let mk = vs.journal_mark();
        vs.remove_many(&[u], false);
        if vs.ok() {
            vs.trim();
            if use_slack_peel && vs.gate_count() < g_before {
                stats.slack_drops += vs.slack_peel(2) as u64;
            }
            if vs.ok() && vs.gate_count() < g_before {
                vs.commit_all();
                dead_mask.clear();
                stats.col_acc += 1;
                stats.col_wins += 1;
                return (true, true);
            }
        }
        vs.rollback(mk);
    }

    for &(u, z1, z2) in &fo2_list {
        let rz1 = d_req_buf[z1 as usize];
        let rz2 = d_req_buf[z2 as usize];
        let rp = rz1.min(rz2);
        if rp == 0 {
            continue;
        }
        let mz1 = vs.vals[z1 as usize];
        let mz2 = vs.vals[z2 as usize];
        let mu = vs.vals[u as usize];
        for &a in &vs.alive_list {
            if a == u || a == z1 || a == z2 || vs.level[a as usize] >= rz1 {
                continue;
            }
            let p = mz1 ^ vs.vals[a as usize];
            if p.is_zero() || p == mu || p.min_depth_lb() >= rp {
                continue;
            }
            if let Some(b) = vs.val_to_id.get(p ^ mz2) {
                if b != u
                    && b != z1
                    && b != z2
                    && vs.level[b as usize] < rz2
                    && vs.val_to_id.get(p).is_none()
                    && vs.can_build_under(p, rp - 1)
                {
                    col_buf.push((p, u));
                }
            }
        }
    }

    // NEW v24 FO3 scan: `u -> {z1, z2, z3}`!
    for &(u, z1, z2, z3) in &fo3_list {
        let rz1 = d_req_buf[z1 as usize];
        let rz2 = d_req_buf[z2 as usize];
        let rz3 = d_req_buf[z3 as usize];
        let rp = rz1.min(rz2).min(rz3);
        if rp == 0 {
            continue;
        }
        let mz1 = vs.vals[z1 as usize];
        let mz2 = vs.vals[z2 as usize];
        let mz3 = vs.vals[z3 as usize];
        let mu = vs.vals[u as usize];
        for &a in &vs.alive_list {
            if a == u || a == z1 || a == z2 || a == z3 || vs.level[a as usize] >= rz1 {
                continue;
            }
            let p = mz1 ^ vs.vals[a as usize];
            if p.is_zero() || p == mu || p.min_depth_lb() >= rp {
                continue;
            }
            if let Some(b) = vs.val_to_id.get(p ^ mz2) {
                if b != u && b != z1 && b != z2 && b != z3 && vs.level[b as usize] < rz2 {
                    if let Some(c) = vs.val_to_id.get(p ^ mz3) {
                        if c != u
                            && c != z1
                            && c != z2
                            && c != z3
                            && vs.level[c as usize] < rz3
                            && vs.val_to_id.get(p).is_none()
                            && vs.can_build_under(p, rp - 1)
                        {
                            col_buf.push((p, u));
                        }
                    }
                }
            }
        }
    }

    if col_buf.len() < 2 {
        return (false, false);
    }
    col_buf.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    col_buf.dedup();

    let mut hits: Vec<(usize, u64, M, usize, usize)> = Vec::with_capacity(64);
    let mut i = 0;
    while i < col_buf.len() {
        let p = col_buf[i].0;
        let mut j = i + 1;
        while j < col_buf.len() && col_buf[j].0 == p {
            j += 1;
        }
        let k = j - i;
        if k >= 2 {
            let p2_bonus = if vs.use_p2 { vs.p2.count_of(p).min(40) as usize } else { 0 };
            hits.push((k * 100 + p2_bonus, rng.next_u64(), p, i, j));
        }
        i = j;
    }
    if hits.is_empty() {
        return (false, false);
    }
    hits.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    let mut kill: Vec<u16> = Vec::with_capacity(8);
    for &(_, _, p, st, en) in hits.iter().take(10) {
        let mk = vs.journal_mark();
        let Some(nid) = vs.add(p, false) else {
            vs.rollback(mk);
            continue;
        };
        if !vs.ok() {
            vs.rollback(mk);
            continue;
        }
        let pa_n = vs.par_a[nid as usize];
        let pb_n = vs.par_b[nid as usize];
        kill.clear();
        for idx in st..en {
            let h = col_buf[idx].1;
            if vs.alive[h as usize] && h != pa_n && h != pb_n {
                kill.push(h);
            }
        }
        if kill.len() < 2 {
            vs.rollback(mk);
            continue;
        }

        let mk_add = vs.journal_mark();
        vs.remove_many(&kill, false);
        if vs.ok() {
            local_peel(vs, nid);
            vs.trim();
            if use_slack_peel && vs.gate_count() <= g_before {
                stats.slack_drops += vs.slack_peel(2) as u64;
            }
            let gc = vs.gate_count();
            let dc = vs.max_target_depth();
            if vs.ok() && (gc < g_before || (gc == g_before && dc < d_before)) {
                hot.add(p);
                vs.commit_all();
                dead_mask.clear();
                stats.col_acc += 1;
                if gc < g_before {
                    stats.col_wins += 1;
                }
                return (true, true);
            }
        }
        vs.rollback(mk_add);

        if kill.len() >= 3 {
            let mut tried = 0usize;
            'pair_loop: for a_i in 0..kill.len() {
                for b_i in (a_i + 1)..kill.len() {
                    tried += 1;
                    if tried > 6 {
                        break 'pair_loop;
                    }
                    let mk_p = vs.journal_mark();
                    vs.remove_many(&[kill[a_i], kill[b_i]], false);
                    if vs.ok() {
                        local_peel(vs, nid);
                        vs.trim();
                        if use_slack_peel && vs.gate_count() <= g_before {
                            stats.slack_drops += vs.slack_peel(2) as u64;
                        }
                        let gc = vs.gate_count();
                        let dc = vs.max_target_depth();
                        if vs.ok() && (gc < g_before || (gc == g_before && dc < d_before)) {
                            hot.add(p);
                            vs.commit_all();
                            dead_mask.clear();
                            stats.col_acc += 1;
                            if gc < g_before {
                                stats.col_wins += 1;
                            }
                            return (true, true);
                        }
                    }
                    vs.rollback(mk_p);
                }
            }
        }
        vs.rollback(mk);
    }
    (false, false)
}

/// MOVE 9 (G12-A BREAKTHROUGH!): 3-Checkpoint Live Native Primal <-> Dual Tellegen Ping-Pong Shake!
/// Transposes current circuit C -> C^T, runs 3 rapid 150-step dual `remove1 + quad` bursts on C^T
/// (checking primal roundtrip at every checkpoint!), and returns the best depth-feasible primal DAG!
fn move_dual_pingpong_shake<M: Mask>(
    vs: &mut FlatValueSet<M>,
    work_mat: &Matrix<M>,
    dual_mat: &Matrix<M>,
    work_cap: u16,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    if g_before > work_mat.rows.saturating_mul(10).max(200) && work_cap <= 8 {
        return (false, false);
    }
    let d_before = vs.max_target_depth();
    let old_sig = vs.value_sig();
    stats.pp_props += 1;

    let c_cur = vs.to_circuit(work_mat).compact::<M>();
    let c_dual = c_cur.dualize_rectangular().compact::<M>();
    let Ok((_, d_dual)) = c_dual.verify(dual_mat) else {
        return (false, false);
    };
    let dual_cap = (d_dual as u16).max(work_cap);
    let mut vs_d = FlatValueSet::from_circuit(dual_mat, &c_dual, dual_cap, true);
    if !vs_d.ok() {
        return (false, false);
    }
    vs_d.trim();
    vs_d.commit_all();

    let mut d_dead = EpochMaskSet::with_capacity(256);
    let d_tabu = EpochMaskSet::with_capacity(32);
    let mut d_cands = Vec::with_capacity(128);
    let mut d_stats = MoveStats::default();
    let mut best_neutral: Option<FlatValueSet<M>> = None;

    let macro_bounce = work_cap >= 12 && rng.f64() < 0.35;
    let n_chks = if macro_bounce { 4 } else { 3 };
    let steps_per_chk = if macro_bounce { 220 } else { 150 };
    let mut d_hot = MaskRing::new(128, false);
    let d_g_start = vs_d.gate_count();
    if macro_bounce {
        let dg_cap = d_g_start + 1;
        let _ = move_expand(&mut vs_d, rng, &mut d_dead, dg_cap, &mut d_stats);
    }

    for _chk in 0..n_chks {
        let mut accepted_dual = 0usize;
        for step in 0..steps_per_chk {
            let (acc, _) = if step % 28 == 0 && macro_bounce {
                let dcap_cur = vs_d.gate_count();
                move_submatrix_resynth(&mut vs_d, rng, &mut d_dead, &mut d_hot, dcap_cur, false, &mut d_stats)
            } else if step % 18 == 0 && macro_bounce {
                move_pivot_collapse(&mut vs_d, rng, &mut d_dead, &mut d_hot, false, &mut d_stats)
            } else if step % 10 == 0 {
                move_quad_reassociate(&mut vs_d, rng, &mut d_dead, &mut d_cands, false, &mut d_stats)
            } else {
                move_remove1(&mut vs_d, rng, &mut d_dead, &d_tabu, false, &mut d_cands, 1, 6, false, &mut d_stats)
            };
            if acc {
                accepted_dual += 1;
                if vs_d.gate_count() < d_g_start {
                    break;
                }
            }
        }
        if accepted_dual == 0 {
            continue;
        }
        if use_slack_peel {
            vs_d.slack_peel(1);
            vs_d.commit_all();
        }
        let c_dual2 = vs_d.to_circuit(dual_mat).compact::<M>();
        let c_back = c_dual2.dualize_rectangular().compact::<M>();
        let Ok((gb, db)) = c_back.verify(work_mat) else {
            continue;
        };
        if db > work_cap as usize || gb > g_before + 1 {
            continue;
        }
        let mut vs_new = FlatValueSet::from_circuit(work_mat, &c_back, work_cap, true);
        if !vs_new.ok() {
            continue;
        }
        vs_new.trim();
        vs_new.peel(rng, 2);
        if use_slack_peel {
            stats.slack_drops += vs_new.slack_peel(2) as u64;
        }
        vs_new.commit_all();

        let gn = vs_new.gate_count();
        let dn = vs_new.max_target_depth();
        let new_sig = vs_new.value_sig();
        let strict = gn < g_before || (gn == g_before && dn < d_before);
        if strict {
            *vs = vs_new;
            dead_mask.clear();
            stats.pp_acc += 1;
            if gn < g_before {
                stats.pp_wins += 1;
            }
            return (true, true);
        }
        let ok_d = if work_cap >= 12 { dn <= work_cap } else { dn <= d_before };
        if gn == g_before && ok_d && new_sig != old_sig {
            best_neutral = Some(vs_new);
        }
    }

    if let Some(vs_new) = best_neutral {
        *vs = vs_new;
        dead_mask.clear();
        stats.pp_acc += 1;
        return (true, false);
    }
    (false, false)
}

/// MOVE 6 (G57 HyperFlux v25 BREAKTHROUGH!): Consensus-Core Weighted + Cross-Parent Bridge Path Relinking!
pub fn path_relink<M: Mask>(
    mat: &Matrix<M>,
    parents: &[&Circuit],
    depth_cap: u16,
    rng: &mut Rng,
    trials: usize,
) -> Option<Circuit> {
    if parents.len() < 2 {
        return None;
    }
    let mut union: Vec<M> = Vec::with_capacity(parents.len() * 512 + 64);
    let mut freq: HashMap<M, (u8, u8)> = HashMap::with_capacity(parents.len() * 512); // (count, first_parent_idx)
    let mut best_in = usize::MAX;
    let mut uniq_p0: Vec<M> = Vec::new();
    let mut uniq_p1: Vec<M> = Vec::new();
    for (pi, c) in parents.iter().enumerate() {
        if c.gates.len() < best_in {
            best_in = c.gates.len();
        }
        let (vals, _) = c.eval::<M>();
        let mut p_seen: HashSet<M> = HashSet::with_capacity(vals.len());
        for &v in &vals[mat.cols..] {
            if !v.is_zero() && p_seen.insert(v) {
                let e = freq.entry(v).or_insert((0, pi as u8));
                if e.0 == 0 {
                    union.push(v);
                }
                e.0 = e.0.saturating_add(1);
            }
        }
    }
    for (&m, &(cnt, fp)) in &freq {
        if cnt == 1 {
            if fp == 0 {
                uniq_p0.push(m);
            } else if fp == 1 {
                uniq_p1.push(m);
            }
        }
    }
    // Inject up to 64 novel algebraic cross-parent bridge masks `a ^ b` (a in P0\P1, b in P1\P0)!
    let mut bridges: HashSet<M> = HashSet::with_capacity(64);
    if !uniq_p0.is_empty() && !uniq_p1.is_empty() {
        for _ in 0..96 {
            if bridges.len() >= 64 {
                break;
            }
            let a = uniq_p0[rng.usize(uniq_p0.len())];
            let b = uniq_p1[rng.usize(uniq_p1.len())];
            let x = a ^ b;
            if x.popcnt() >= 2 && !freq.contains_key(&x) && bridges.insert(x) {
                union.push(x);
            }
        }
    }

    let mut best_circ: Option<Circuit> = None;
    let mut best_g = best_in;
    let mut best_d = depth_cap;
    let mut beam = DeadlineBeam::new(union.len() + mat.cols + 64);

    for t in 0..trials {
        let mut vs = FlatValueSet::from_masks(mat.cols, &mat.row_masks, &union, depth_cap, false);
        if !vs.ok() {
            continue;
        }
        // Consensus-Core weighting: prefer masks shared by >=2 parents (0.72), sweep geodesic bias between P0 and P1!
        let mut cost = vec![1.0f64; vs.vals.len()];
        let bias_p0 = 0.88 + 0.24 * ((t as f64) / (trials.max(2) as f64));
        let bias_p1 = 2.0 - bias_p0;
        for id in mat.cols..vs.vals.len() {
            let m = vs.vals[id];
            if let Some(&(cnt, fp)) = freq.get(&m) {
                cost[id] = if cnt >= 2 {
                    0.72
                } else if fp == 0 {
                    bias_p0
                } else {
                    bias_p1
                };
            } else {
                cost[id] = 1.06; // novel cross-parent algebraic bridge
            }
        }
        let mut chosen = Vec::with_capacity(best_in + 16);
        if vs.extract_greedy(&cost, rng, 0.28, &mut chosen) {
            if t % 2 == 1 {
                let mut dc = Vec::with_capacity(best_in + 16);
                if beam.run(&vs, &cost, Some(&chosen), rng, 10, 900, &mut dc)
                    && dc.len() <= chosen.len()
                {
                    chosen = dc;
                }
            }
            vs.retain_slots(&chosen);
            vs.trim();
        }
        vs.peel(rng, 2);
        vs.slack_peel(2);
        let gc = vs.gate_count();
        let dc = vs.max_target_depth();
        if vs.ok() && (gc < best_g || (gc == best_g && dc < best_d)) {
            let cand = vs.to_circuit(mat).compact::<M>();
            if let Ok((vg, vd)) = cand.verify(mat) {
                if vd <= depth_cap as usize
                    && (vg < best_g || (vg == best_g && vd < best_d as usize))
                {
                    best_g = vg;
                    best_d = vd as u16;
                    best_circ = Some(cand);
                }
            }
        }
    }
    best_circ
}

/// Ultra-fast arrival-depth-aware local GF(2) cancellation RNBP synthesizer on a tiny `q x p` (`p <= 20, q <= 14`)
/// `u32` sub-matrix `M_win` extracted from a multi-layer topological window inside `FlatValueSet`!
/// Runs in ~15-30 microseconds with ZERO global memory scans, returning new local gate masks `<= max_local_gates`.
/// Return `(new_gate_masks, pairs_u8)` from local arrival-depth-aware RNBP on `q x p` `u32` sub-matrix!
fn local_rnbp_u32_with_pairs(
    p_in: usize,
    d_in: &[u16],
    extra_base: &[(u32, u16)],
    targets: &[u32],
    d_req: &[u16],
    max_local_gates: usize,
    rng: &mut Rng,
    top_k: usize,
) -> Option<(Vec<u32>, Vec<(u8, u8)>)> {
    let q = targets.len();
    let mut base: Vec<u32> = (0..p_in).map(|j| 1u32 << j).collect();
    let mut b_d: Vec<u16> = d_in.to_vec();
    for &(em, ed) in extra_base {
        if em != 0 && !base.contains(&em) && base.len() < 40 {
            base.push(em);
            b_d.push(ed);
        }
    }
    let mut dist: Vec<usize> = targets
        .iter()
        .map(|&t| {
            let w = t.count_ones() as usize;
            if w == 0 { 0 } else { w - 1 }
        })
        .collect();
    let mut used: Vec<Vec<u8>> = vec![Vec::new(); q];
    let mut rem: Vec<u32> = targets.to_vec();
    let mut new_gates: Vec<u32> = Vec::with_capacity(max_local_gates + 2);
    let mut new_pairs: Vec<(u8, u8)> = Vec::with_capacity(max_local_gates + 2);

    // Clear already-unit targets & initialize distances using zero-cost global context wires!
    for i in 0..q {
        if dist[i] == 0 {
            rem[i] = 0;
            continue;
        }
        let ti = targets[i];
        let req_i = d_req[i];
        for idx in p_in..base.len() {
            if b_d[idx] >= req_i {
                continue;
            }
            let x = ti ^ base[idx];
            if let Some(k) = base.iter().enumerate().find(|&(k, &b)| k != idx && b == x && b_d[k] < req_i).map(|(k, _)| k) {
                if 1 < dist[i] {
                    dist[i] = 1;
                    used[i].clear();
                    used[i].push(idx as u8);
                    used[i].push(k as u8);
                    rem[i] = 0;
                    break;
                }
            }
            let dc = x.count_ones() as usize;
            if dc < dist[i] {
                dist[i] = dc;
                used[i].clear();
                used[i].push(idx as u8);
                rem[i] = x;
            }
        }
    }

    let max_d_overall = d_req.iter().copied().max().unwrap_or(1);

    while dist.iter().any(|&d| d > 0) {
        if new_gates.len() >= max_local_gates {
            return None;
        }
        let blen = base.len();

        // 1) Immediate free target solve (`dist[i] == 1`)!
        let mut free_pick: Option<(usize, usize, u32)> = None;
        for i in 0..q {
            if dist[i] == 1 {
                let ti = targets[i];
                let mut best_d = u16::MAX;
                for u in 0..blen {
                    if b_d[u] >= d_req[i] {
                        continue;
                    }
                    let need = ti ^ base[u];
                    for v in (u + 1)..blen {
                        if base[v] == need {
                            let nd = b_d[u].max(b_d[v]) + 1;
                            if nd <= d_req[i] && nd < best_d {
                                best_d = nd;
                                free_pick = Some((u, v, ti));
                            }
                        }
                    }
                }
                if free_pick.is_some() {
                    break;
                }
            }
        }

        let (best_u, best_v, best_s) = if let Some(fp) = free_pick {
            fp
        } else {
            // 2) Full exact cancellation scoring over ALL valid pairs (u, v) in tiny base (`blen <= 36` -> `<= 630` pairs!)
            let mut cands: Vec<(i32, usize, usize, u32)> = Vec::with_capacity(16);
            let mut best_sc = i32::MIN;
            for u in 0..blen {
                if b_d[u] + 1 >= max_d_overall {
                    continue;
                }
                let bu = base[u];
                for v in (u + 1)..blen {
                    let nd = b_d[u].max(b_d[v]) + 1;
                    if nd >= max_d_overall {
                        continue;
                    }
                    let s = bu ^ base[v];
                    if s == 0 || base.contains(&s) {
                        continue;
                    }
                    let mut delta = 0i32;
                    let mut norm_sq = 0i32;
                    for i in 0..q {
                        let di = dist[i];
                        if di == 0 {
                            continue;
                        }
                        // Only count reduction for target `i` if `s` arrives strictly before `d_req[i]`!
                        if nd >= d_req[i] {
                            norm_sq += (di * di) as i32;
                            continue;
                        }
                        let ti = targets[i];
                        let mut ndi = di;
                        if ti == s {
                            ndi = 0;
                        } else {
                            let x = ti ^ s;
                            if di == 2 {
                                if base.iter().enumerate().any(|(k, &b)| b == x && b_d[k] < d_req[i]) {
                                    ndi = 1;
                                }
                            } else {
                                let dr = x.count_ones() as usize;
                                if dr < ndi {
                                    ndi = dr;
                                }
                                let ulen = used[i].len();
                                let da = ulen + ((rem[i] ^ s).count_ones() as usize);
                                if da < ndi {
                                    ndi = da;
                                }
                                for &g in &used[i] {
                                    let drep = ulen + ((rem[i] ^ base[g as usize] ^ s).count_ones() as usize) - 1;
                                    if drep < ndi {
                                        ndi = drep;
                                    }
                                }
                                if ulen >= 2 {
                                    for a in 0..ulen {
                                        let r1 = rem[i] ^ base[used[i][a] as usize] ^ s;
                                        for b in (a + 1)..ulen {
                                            let df = ulen - 1 + ((r1 ^ base[used[i][b] as usize]).count_ones() as usize) - 1;
                                            if df < ndi {
                                                ndi = df;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        if ndi < di {
                            delta += (di - ndi) as i32;
                        }
                        norm_sq += (ndi * ndi) as i32;
                    }
                    if delta <= 0 {
                        continue;
                    }
                    let sc = delta * 100_000 + norm_sq * 10 - (nd as i32) * 200;
                    if sc >= best_sc - 5000 {
                        if sc > best_sc {
                            best_sc = sc;
                        }
                        cands.push((sc, u, v, s));
                    }
                }
            }
            if cands.is_empty() {
                // Depth-safe fallback on highest-dist target
                let ti_idx = (0..q).filter(|&i| dist[i] > 0).max_by_key(|&i| dist[i])?;
                let mut terms: Vec<usize> = used[ti_idx].iter().map(|&g| g as usize).collect();
                let mut x = rem[ti_idx];
                while x != 0 {
                    terms.push(x.trailing_zeros() as usize);
                    x &= x - 1;
                }
                terms.sort_unstable_by_key(|&w| b_d[w]);
                if terms.len() < 2 {
                    return None;
                }
                let (u, v) = (terms[0], terms[1]);
                if b_d[u].max(b_d[v]) + 1 > d_req[ti_idx] {
                    return None;
                }
                (u, v, base[u] ^ base[v])
            } else {
                cands.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                let top_d = cands[0].0 / 100_000;
                let k = cands
                    .len()
                    .min(top_k.max(1))
                    .min(cands.iter().take_while(|c| c.0 / 100_000 >= top_d).count().max(1));
                let pick = cands[rng.usize(k)];
                (pick.1, pick.2, pick.3)
            }
        };

        let nid = base.len() as u8;
        let nd = b_d[best_u].max(b_d[best_v]) + 1;
        base.push(best_s);
        b_d.push(nd);
        new_gates.push(best_s);
        new_pairs.push((best_u as u8, best_v as u8));

        // Update distances & cancellation witnesses!
        for i in 0..q {
            if dist[i] == 0 {
                continue;
            }
            if targets[i] == best_s && nd <= d_req[i] {
                dist[i] = 0;
                used[i].clear();
                used[i].push(nid);
                rem[i] = 0;
                continue;
            }
            if nd >= d_req[i] {
                continue;
            }
            let x = targets[i] ^ best_s;
            if let Some(p) = base.iter().enumerate().find(|&(k, &b)| k < nid as usize && b == x && b_d[k] < d_req[i]).map(|(k, _)| k) {
                if 1 < dist[i] {
                    dist[i] = 1;
                    used[i].clear();
                    used[i].push(nid);
                    used[i].push(p as u8);
                    rem[i] = 0;
                    continue;
                }
            }
            let ulen = used[i].len();
            let mut bd = dist[i];
            let mut mode: (u8, usize, usize, u32) = (0, 0, 0, rem[i]);
            let dr = x.count_ones() as usize;
            if dr < bd {
                bd = dr;
                mode = (1, 0, 0, x);
            }
            let nr_add = rem[i] ^ best_s;
            let da = ulen + (nr_add.count_ones() as usize);
            if da < bd {
                bd = da;
                mode = (2, 0, 0, nr_add);
            }
            for (idx_g, &g) in used[i].iter().enumerate() {
                let nr = rem[i] ^ base[g as usize] ^ best_s;
                let drep = ulen + (nr.count_ones() as usize) - 1;
                if drep < bd {
                    bd = drep;
                    mode = (3, idx_g, 0, nr);
                }
            }
            if ulen >= 2 {
                for a in 0..ulen {
                    let r1 = rem[i] ^ base[used[i][a] as usize] ^ best_s;
                    for b in (a + 1)..ulen {
                        let nr = r1 ^ base[used[i][b] as usize];
                        let df = ulen - 1 + (nr.count_ones() as usize) - 1;
                        if df < bd {
                            bd = df;
                            mode = (4, a, b, nr);
                        }
                    }
                }
            }
            if mode.0 != 0 {
                dist[i] = bd;
                rem[i] = mode.3;
                match mode.0 {
                    1 => { used[i].clear(); used[i].push(nid); }
                    2 => { used[i].push(nid); }
                    3 => { used[i][mode.1] = nid; }
                    4 => { used[i].remove(mode.2); used[i][mode.1] = nid; }
                    _ => {}
                }
            }
        }
    }
    Some((new_gates, new_pairs))
}

fn local_rnbp_u32(
    p_in: usize,
    d_in: &[u16],
    extra_base: &[(u32, u16)],
    targets: &[u32],
    d_req: &[u16],
    max_local_gates: usize,
    rng: &mut Rng,
    top_k: usize,
) -> Option<Vec<u32>> {
    local_rnbp_u32_with_pairs(p_in, d_in, extra_base, targets, d_req, max_local_gates, rng, top_k).map(|x| x.0)
}

/// G22-C: Non-Uniform Arrival/Required-Depth Exact Rectangular Tellegen Local Dualization!
/// Dualizes local `q x p` window `M_win` -> `M_win^T` (`p x q`) with exact isometric depths:
///   d_in_dual[i] = D_max - d_req[i],   d_req_dual[j] = D_max - d_in[j]
/// Runs `local_rnbp_u32_with_pairs` on `M_win^T`, transposes the local DAG back via Tellegen,
/// and self-verifies every exit mask + required depth before returning!
fn local_dual_rnbp_u32(
    p_in: usize,
    d_in: &[u16],
    targets: &[u32],
    d_req: &[u16],
    max_local_gates: usize,
    rng: &mut Rng,
    top_k: usize,
) -> Option<Vec<u32>> {
    let q = targets.len();
    if q < 2 || q > 18 || p_in < 2 || p_in > 20 {
        return None;
    }
    let d_max = d_req.iter().copied().max().unwrap_or(1);
    if d_in.iter().any(|&d| d >= d_max) {
        return None;
    }
    let mut dual_targets: Vec<u32> = Vec::with_capacity(p_in);
    let mut dual_d_req: Vec<u16> = Vec::with_capacity(p_in);
    let mut orig_col: Vec<usize> = Vec::with_capacity(p_in);
    for j in 0..p_in {
        let mut dm = 0u32;
        for i in 0..q {
            if ((targets[i] >> j) & 1) != 0 {
                dm |= 1u32 << i;
            }
        }
        if dm != 0 {
            dual_targets.push(dm);
            dual_d_req.push(d_max - d_in[j]);
            orig_col.push(j);
        }
    }
    let p_used = dual_targets.len();
    if p_used < 2 {
        return None;
    }
    let dual_d_in: Vec<u16> = d_req.iter().map(|&r| d_max - r).collect();
    let max_dual_gates = (max_local_gates + q).saturating_sub(p_used);
    if max_dual_gates == 0 || max_dual_gates > 24 {
        return None;
    }

    let (d_masks, d_pairs) = local_rnbp_u32_with_pairs(
        q,
        &dual_d_in,
        &[],
        &dual_targets,
        &dual_d_req,
        max_dual_gates,
        rng,
        top_k,
    )?;

    // Locate dual output wire IDs in `0..(q + d_masks.len())`
    let g_d = d_masks.len();
    let total_dw = q + g_d;
    let mut d_vals: Vec<u32> = Vec::with_capacity(total_dw);
    for i in 0..q {
        d_vals.push(1u32 << i);
    }
    d_vals.extend_from_slice(&d_masks);

    let mut contrib: Vec<Vec<usize>> = vec![Vec::new(); total_dw];
    for (idx_c, &dt) in dual_targets.iter().enumerate() {
        let j = orig_col[idx_c];
        let mut best_w = None;
        for w in 0..total_dw {
            if d_vals[w] == dt {
                best_w = Some(w);
                break;
            }
        }
        let ow = best_w?;
        contrib[ow].push(j);
    }

    // Reverse Tellegen sweep -> primal `u32` wires with exact arrival depths!
    let mut p_vals: Vec<u32> = (0..p_in).map(|j| 1u32 << j).collect();
    let mut p_deps: Vec<u16> = d_in.to_vec();
    let mut p_new_masks: Vec<u32> = Vec::with_capacity(max_local_gates + 2);

    let fold_list = |list: &[usize],
                     p_vals: &mut Vec<u32>,
                     p_deps: &mut Vec<u16>,
                     p_new_masks: &mut Vec<u32>|
     -> Option<usize> {
        if list.is_empty() {
            return None;
        }
        if list.len() == 1 {
            return Some(list[0]);
        }
        let mut cur: Vec<(u16, usize)> = list.iter().map(|&w| (p_deps[w], w)).collect();
        while cur.len() > 1 {
            cur.sort_unstable_by_key(|x| x.0);
            let (da, wa) = cur.remove(0);
            let (db, wb) = cur.remove(0);
            let nm = p_vals[wa] ^ p_vals[wb];
            let nd = da.max(db) + 1;
            let nw = p_vals.len();
            p_vals.push(nm);
            p_deps.push(nd);
            p_new_masks.push(nm);
            cur.push((nd, nw));
        }
        Some(cur[0].1)
    };

    for gi in (0..g_d).rev() {
        let w = q + gi;
        if contrib[w].is_empty() {
            continue;
        }
        let pw = fold_list(&contrib[w], &mut p_vals, &mut p_deps, &mut p_new_masks)?;
        if p_new_masks.len() > max_local_gates {
            return None;
        }
        let (a, b) = d_pairs[gi];
        contrib[a as usize].push(pw);
        contrib[b as usize].push(pw);
    }

    for i in 0..q {
        let pw = fold_list(&contrib[i], &mut p_vals, &mut p_deps, &mut p_new_masks)?;
        if p_vals[pw] != targets[i] || p_deps[pw] > d_req[i] {
            return None;
        }
    }
    if p_new_masks.len() > max_local_gates {
        return None;
    }
    Some(p_new_masks)
}

/// G22-B: Exact Canonical Helper-Pivot Local Window Branch-and-Bound (`4..7`-gate sub-DAGs)!
/// Finds ANY strictly smaller (`<= K - 1` gates) exact sub-DAG respecting exact arrival & required
/// depths in ~15..150 microseconds, OR a novel exact `K`-gate algebraic rotation when `avoid_masks` is non-empty!
fn local_exact_bnb_u32(
    p_in: usize,
    d_in: &[u16],
    extra_base: &[(u32, u16)],
    targets: &[u32],
    d_req: &[u16],
    budget: usize,
    avoid_masks: &[u32],
    rng: &mut Rng,
    max_nodes: usize,
) -> Option<Vec<u32>> {
    if budget == 0 || budget > 6 || p_in > 18 || targets.is_empty() {
        return None;
    }
    let mut base: Vec<u32> = (0..p_in).map(|j| 1u32 << j).collect();
    let mut b_d: Vec<u16> = d_in.to_vec();
    for &(em, ed) in extra_base {
        if em != 0 && !base.contains(&em) && base.len() < 32 {
            base.push(em);
            b_d.push(ed);
        }
    }

    // Deduplicate targets keeping tightest required depth; filter already-in-basis
    let mut rem: Vec<(u32, u16)> = Vec::with_capacity(targets.len());
    for (&t, &rt) in targets.iter().zip(d_req.iter()) {
        if let Some(pos) = base.iter().position(|&b| b == t) {
            if b_d[pos] <= rt {
                continue;
            }
            return None;
        }
        if let Some(e) = rem.iter_mut().find(|x| x.0 == t) {
            if rt < e.1 {
                e.1 = rt;
            }
        } else {
            rem.push((t, rt));
        }
    }
    if rem.is_empty() || rem.len() > budget {
        return None;
    }

    let mut chosen: Vec<u32> = Vec::with_capacity(budget);
    let mut nodes_left = max_nodes;

    fn is_novel_ok(chosen: &[u32], avoid: &[u32]) -> bool {
        avoid.is_empty() || chosen.iter().any(|m| !avoid.contains(m))
    }

    fn min_step1_depth(base: &[u32], b_d: &[u16], t: u32, max_d: u16) -> Option<u16> {
        let n = base.len();
        let mut best = u16::MAX;
        for i in 0..n {
            let di = b_d[i];
            if di >= max_d {
                continue;
            }
            let need = t ^ base[i];
            for j in (i + 1)..n {
                if base[j] == need {
                    let nd = di.max(b_d[j]) + 1;
                    if nd <= max_d && nd < best {
                        best = nd;
                    }
                }
            }
        }
        if best <= max_d { Some(best) } else { None }
    }

    fn dfs(
        base: &mut Vec<u32>,
        b_d: &mut Vec<u16>,
        rem: &mut Vec<(u32, u16)>,
        left: usize,
        chosen: &mut Vec<u32>,
        avoid: &[u32],
        rng: &mut Rng,
        nodes_left: &mut usize,
    ) -> bool {
        if rem.is_empty() {
            return is_novel_ok(chosen, avoid);
        }
        if rem.len() > left || *nodes_left == 0 {
            return false;
        }
        *nodes_left -= 1;

        let n = base.len();

        // EXACT BASE CASE: left == 1 (rem.len() == 1)
        if left == 1 {
            let (t, rt) = rem[0];
            if min_step1_depth(base, b_d, t, rt).is_some() {
                chosen.push(t);
                if is_novel_ok(chosen, avoid) {
                    return true;
                }
                chosen.pop();
            }
            return false;
        }

        // EXACT BASE CASE: left == 2
        if left == 2 {
            if rem.len() == 2 {
                let (t1, r1) = rem[0];
                let (t2, r2) = rem[1];
                let d1 = min_step1_depth(base, b_d, t1, r1);
                let d2 = min_step1_depth(base, b_d, t2, r2);
                if d1.is_some() && d2.is_some() {
                    chosen.push(t1);
                    chosen.push(t2);
                    if is_novel_ok(chosen, avoid) {
                        return true;
                    }
                    chosen.truncate(chosen.len() - 2);
                }
                let diff = t1 ^ t2;
                if let Some(pos) = base.iter().position(|&b| b == diff) {
                    let dk = b_d[pos];
                    if let Some(v1) = d1 {
                        if v1.max(dk) + 1 <= r2 {
                            chosen.push(t1);
                            chosen.push(t2);
                            if is_novel_ok(chosen, avoid) {
                                return true;
                            }
                            chosen.truncate(chosen.len() - 2);
                        }
                    }
                    if let Some(v2) = d2 {
                        if v2.max(dk) + 1 <= r1 {
                            chosen.push(t2);
                            chosen.push(t1);
                            if is_novel_ok(chosen, avoid) {
                                return true;
                            }
                            chosen.truncate(chosen.len() - 2);
                        }
                    }
                }
                return false;
            } else {
                // rem.len() == 1, left == 2: check 1-step first, then 2-step g + base[k] == t
                let (t, rt) = rem[0];
                if min_step1_depth(base, b_d, t, rt).is_some() {
                    chosen.push(t);
                    if is_novel_ok(chosen, avoid) {
                        return true;
                    }
                    chosen.pop();
                }
                if rt < 2 {
                    return false;
                }
                for k in 0..n {
                    if b_d[k] >= rt {
                        continue;
                    }
                    let need = t ^ base[k];
                    if need == 0 || base.contains(&need) {
                        continue;
                    }
                    if min_step1_depth(base, b_d, need, rt - 1).is_some() {
                        chosen.push(need);
                        chosen.push(t);
                        if is_novel_ok(chosen, avoid) {
                            return true;
                        }
                        chosen.truncate(chosen.len() - 2);
                    }
                }
                return false;
            }
        }

        // GENERAL CASE: left >= 3
        let h = left - rem.len();
        let mut free_t: Vec<(usize, u32, u16, u16)> = Vec::with_capacity(rem.len());
        for (idx, &(t, rt)) in rem.iter().enumerate() {
            if let Some(md) = min_step1_depth(base, b_d, t, rt) {
                free_t.push((idx, t, rt, md));
            }
        }

        // Case h == 0: ALL remaining gates MUST be targets!
        if h == 0 {
            if free_t.is_empty() {
                return false;
            }
            if !avoid.is_empty() && free_t.len() > 1 {
                let s = rng.usize(free_t.len());
                free_t.swap(0, s);
            } else {
                free_t.sort_unstable_by_key(|x| (x.2, x.3));
            }
            for (idx, t, _rt, md) in free_t {
                let saved = rem.remove(idx);
                base.push(t);
                b_d.push(md);
                chosen.push(t);
                if dfs(base, b_d, rem, left - 1, chosen, avoid, rng, nodes_left) {
                    return true;
                }
                chosen.pop();
                b_d.pop();
                base.pop();
                rem.insert(idx, saved);
                if *nodes_left == 0 {
                    return false;
                }
            }
            return false;
        }

        // Try 1-step targets first (preserving helper count h)
        if !free_t.is_empty() {
            if !avoid.is_empty() && free_t.len() > 1 {
                let s = rng.usize(free_t.len());
                free_t.swap(0, s);
            } else {
                free_t.sort_unstable_by_key(|x| (x.2, x.3));
            }
            let max_ft = if h == 1 { 3 } else { 2 };
            for (idx, t, _rt, md) in free_t.into_iter().take(max_ft) {
                let saved = rem.remove(idx);
                base.push(t);
                b_d.push(md);
                chosen.push(t);
                if dfs(base, b_d, rem, left - 1, chosen, avoid, rng, nodes_left) {
                    return true;
                }
                chosen.pop();
                b_d.pop();
                base.pop();
                rem.insert(idx, saved);
                if *nodes_left == 0 {
                    return false;
                }
            }
        }

        // Branch on helper gate `g` (h >= 1 -> h - 1)!
        if h == 1 {
            // EXACT CANONICAL HELPER-PIVOT THEOREM:
            // Unique remaining helper `g` MUST satisfy `g = t ^ base[k]` for at least one remaining target `t`!
            let mut pivots: Vec<(u32, u16, u8)> = Vec::with_capacity(32);
            for &(t, rt) in rem.iter() {
                if rt < 2 {
                    continue;
                }
                for k in 0..n {
                    if b_d[k] >= rt {
                        continue;
                    }
                    let g = t ^ base[k];
                    if g == 0 || base.contains(&g) || rem.iter().any(|x| x.0 == g) {
                        continue;
                    }
                    if let Some(pos) = pivots.iter().position(|x| x.0 == g) {
                        pivots[pos].2 = pivots[pos].2.saturating_add(1);
                    } else if let Some(dg) = min_step1_depth(base, b_d, g, rt - 1) {
                        pivots.push((g, dg, 1));
                    }
                }
            }
            if !avoid.is_empty() && pivots.len() > 1 {
                pivots.sort_unstable_by_key(|x| (std::cmp::Reverse(x.2), avoid.contains(&x.0), x.1));
            } else {
                pivots.sort_unstable_by_key(|x| (std::cmp::Reverse(x.2), x.1));
            }
            for (g, dg, _hits) in pivots.into_iter().take(16) {
                base.push(g);
                b_d.push(dg);
                chosen.push(g);
                if dfs(base, b_d, rem, left - 1, chosen, avoid, rng, nodes_left) {
                    return true;
                }
                chosen.pop();
                b_d.pop();
                base.pop();
                if *nodes_left == 0 {
                    return false;
                }
            }
            return false;
        }

        // Case h >= 2: score 1-step pairs `g = base[i] ^ base[j]` by exact pivot hits + popcount reduction!
        let max_rt = rem.iter().map(|x| x.1).max().unwrap_or(1);
        if max_rt < 2 {
            return false;
        }
        let mut cands: Vec<(i32, u32, u16)> = Vec::with_capacity(32);
        for i in 0..n {
            if b_d[i] + 1 >= max_rt {
                continue;
            }
            for j in (i + 1)..n {
                let dg = b_d[i].max(b_d[j]) + 1;
                if dg >= max_rt {
                    continue;
                }
                let g = base[i] ^ base[j];
                if g == 0 || base.contains(&g) || rem.iter().any(|x| x.0 == g) {
                    continue;
                }
                if cands.iter().any(|x| x.1 == g) {
                    continue;
                }
                let mut sc = 0i32;
                for &(t, rt) in rem.iter() {
                    if dg >= rt {
                        continue;
                    }
                    let x = t ^ g;
                    if base.contains(&x) {
                        sc += 16;
                    } else if x.count_ones() < t.count_ones() {
                        sc += 4 * (t.count_ones() - x.count_ones()) as i32;
                    }
                }
                if sc > 0 {
                    if !avoid.is_empty() && !avoid.contains(&g) {
                        sc += 2;
                    }
                    cands.push((sc, g, dg));
                }
            }
        }
        cands.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.2.cmp(&b.2)));
        for &(_, g, dg) in cands.iter().take(8) {
            base.push(g);
            b_d.push(dg);
            chosen.push(g);
            if dfs(base, b_d, rem, left - 1, chosen, avoid, rng, nodes_left) {
                return true;
            }
            chosen.pop();
            b_d.pop();
            base.pop();
            if *nodes_left == 0 {
                return false;
            }
        }
        false
    }

    if dfs(
        &mut base,
        &mut b_d,
        &mut rem,
        budget,
        &mut chosen,
        avoid_masks,
        rng,
        &mut nodes_left,
    ) {
        Some(chosen)
    } else {
        None
    }
}

/// Exact longest path (in gates) from node `u` to any target node, memoized over `vs.kids`!
fn compute_tail_dist<M: Mask>(vs: &FlatValueSet<M>, u: u16, memo: &mut [i16]) -> u16 {
    let m = memo[u as usize];
    if m >= 0 {
        return m as u16;
    }
    let mut best = 0u16;
    for &c in &vs.kids[u as usize] {
        if vs.alive[c as usize] {
            let td = compute_tail_dist(vs, c, memo) + 1;
            if td > best {
                best = td;
            }
        }
    }
    memo[u as usize] = best as i16;
    best
}

/// MOVE 10 (G16-A BREAKTHROUGH!): Native Pure-Rust Multi-Layer Sub-DAG Transfer-Matrix Resynthesis!
/// Extracts a connected multi-layer topological window W of K in [6, 15] live gates, computes its exact
/// local GF(2) transfer matrix M_win (V = M_win * U) in u32 registers, resynthesizes M_win via
/// arrival-depth-aware full-cancellation `local_rnbp_u32`, and splices the algebraic replacement back
/// into `FlatValueSet` transactionally! Breaks 1-opt, 2-opt, AND quad-opt plateaus across 2..5 layers!
fn move_submatrix_resynth<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    hot: &mut MaskRing<M>,
    max_gates: usize,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let cap = vs.depth_cap;
    let Some(seed) = vs.random_helper(rng) else {
        return (false, false);
    };
    stats.sub_props += 1;

    // 1. Grow a connected topological window `win` of K in [4..14] live gates (compact 4..7 uses Exact BnB; 8..14 uses Primal+Dual RNBP!)
    let target_k = if rng.f64() < 0.45 {
        4 + rng.usize(4)
    } else {
        7 + rng.usize(8)
    };
    let mut win: Vec<u16> = Vec::with_capacity(target_k + 4);
    win.push(seed);
    let mut frontier: Vec<u16> = Vec::with_capacity(32);

    while win.len() < target_k {
        frontier.clear();
        for &u in &win {
            let pa = vs.par_a[u as usize];
            let pb = vs.par_b[u as usize];
            for p in [pa, pb] {
                if p != u16::MAX && (p as usize) >= vs.n_in && vs.alive[p as usize] && !win.contains(&p) && !frontier.contains(&p) {
                    frontier.push(p);
                }
            }
            for &c in &vs.kids[u as usize] {
                if vs.alive[c as usize] && !win.contains(&c) && !frontier.contains(&c) {
                    frontier.push(c);
                }
            }
        }
        if frontier.is_empty() {
            break;
        }
        // Prefer nodes that share >= 2 connections with `win` (keeps window inputs `|U|` small & dense!)
        let mut best_pick = frontier[rng.usize(frontier.len())];
        let mut best_deg = 0usize;
        for &f in frontier.iter().take(12) {
            let mut deg = 0usize;
            if win.contains(&vs.par_a[f as usize]) { deg += 1; }
            if win.contains(&vs.par_b[f as usize]) { deg += 1; }
            for &c in &vs.kids[f as usize] {
                if win.contains(&c) { deg += 1; }
            }
            if deg > best_deg {
                best_deg = deg;
                best_pick = f;
            }
        }
        win.push(best_pick);
    }
    if win.len() < 4 {
        return (false, false);
    }

    // Sort `win` strictly by level so local simulation is guaranteed acyclic!
    win.sort_unstable_by_key(|&id| (vs.level[id as usize], id));

    // 2. Collect exact window inputs `in_slots` (outside `win` feeding `win`) & exit gates `exits` (in `win` feeding outside or target)!
    let mut in_slots: Vec<u16> = Vec::with_capacity(20);
    for &w in &win {
        let pa = vs.par_a[w as usize];
        let pb = vs.par_b[w as usize];
        for p in [pa, pb] {
            if p == u16::MAX {
                return (false, false);
            }
            if !win.contains(&p) && !in_slots.contains(&p) {
                in_slots.push(p);
                if in_slots.len() > 20 {
                    return (false, false);
                }
            }
        }
    }
    if in_slots.len() < 3 {
        return (false, false);
    }

    // Check convexity: no node in `in_slots` may be a descendant of any node in `win` (check via level bound: if max(in_level) >= max(win_level), simple quick reject if cycle risk!)
    let mut exits: Vec<u16> = Vec::with_capacity(14);
    for &w in &win {
        let is_exit = vs.is_target[w as usize] || vs.kids[w as usize].iter().any(|c| vs.alive[*c as usize] && !win.contains(c));
        if is_exit {
            exits.push(w);
            if exits.len() > 14 {
                return (false, false);
            }
        }
    }
    if exits.len() < 2 {
        return (false, false);
    }

    // Compute local u32 masks over `in_slots` in topological order!
    let p_in = in_slots.len();
    let mut loc_mask: Vec<(u16, u32)> = Vec::with_capacity(p_in + win.len());
    for (j, &u) in in_slots.iter().enumerate() {
        loc_mask.push((u, 1u32 << j));
    }
    let find_loc = |id: u16, lm: &[(u16, u32)]| -> Option<u32> {
        lm.iter().find(|&&(k, _)| k == id).map(|&(_, v)| v)
    };
    for &w in &win {
        let Some(ma) = find_loc(vs.par_a[w as usize], &loc_mask) else {
            return (false, false);
        };
        let Some(mb) = find_loc(vs.par_b[w as usize], &loc_mask) else {
            return (false, false);
        };
        loc_mask.push((w, ma ^ mb));
    }

    // G29-A: Exact closed descendant cone of `win` -> strict convexity guard + FREE global context wires!
    let mut in_desc = vec![false; vs.vals.len()];
    let mut dstack: Vec<u16> = win.clone();
    for &w in &win {
        in_desc[w as usize] = true;
    }
    while let Some(u) = dstack.pop() {
        for &c in &vs.kids[u as usize] {
            if vs.alive[c as usize] && !in_desc[c as usize] {
                in_desc[c as usize] = true;
                dstack.push(c);
            }
        }
    }

    // G22-A: Compute EXACT slack-aware required depth `d_req[v] = cap - max_outside_tail(v)`!
    let mut tail_memo = vec![-1i16; vs.vals.len()];
    let d_in: Vec<u16> = in_slots.iter().map(|&u| vs.level[u as usize]).collect();
    let mut targets: Vec<u32> = Vec::with_capacity(exits.len());
    let mut d_req: Vec<u16> = Vec::with_capacity(exits.len());
    for &v in &exits {
        let Some(mv) = find_loc(v, &loc_mask) else {
            return (false, false);
        };
        if mv == 0 || mv.count_ones() <= 1 {
            return (false, false);
        }
        targets.push(mv);
        let mut max_tail = 0u16;
        for &c in &vs.kids[v as usize] {
            if vs.alive[c as usize] && !win.contains(&c) {
                let td = compute_tail_dist(vs, c, &mut tail_memo) + 1;
                if td > max_tail {
                    max_tail = td;
                }
            }
        }
        let req = cap.saturating_sub(max_tail).max(vs.level[v as usize]);
        d_req.push(req);
    }

    // G29-B: O(1) Global-Context Free-Wire Discovery inside span(in_slots) \ (win U desc(win))!
    // Any live gate elsewhere in the DAG equal to U[i]^U[j], E[k]^U[j], E[a]^E[b], or 1-hop chain
    // enters the local BnB/RNBP basis at ZERO gate cost with its exact global depth!
    let max_d_req = d_req.iter().copied().max().unwrap_or(1);
    let mut extra_base: Vec<(u32, u16)> = Vec::with_capacity(12);
    let mut extra_gm: Vec<(M, u32)> = Vec::with_capacity(12);
    let u_vals: Vec<M> = in_slots.iter().map(|&u| vs.vals[u as usize]).collect();
    let e_vals: Vec<M> = exits.iter().map(|&v| vs.vals[v as usize]).collect();
    {
        let mut try_free = |gm: M, lm: u32| {
            if extra_base.len() >= 12 || lm == 0 || lm.count_ones() <= 1 || targets.contains(&lm) {
                return;
            }
            if let Some(gid) = vs.val_to_id.get(gm) {
                let gu = gid as usize;
                if !in_desc[gu] && vs.level[gu] < max_d_req && !extra_base.iter().any(|x| x.0 == lm) {
                    extra_base.push((lm, vs.level[gu]));
                    extra_gm.push((gm, lm));
                }
            }
        };
        for i in 0..p_in {
            for j in (i + 1)..p_in {
                let x2 = u_vals[i] ^ u_vals[j];
                let m2 = (1u32 << i) | (1u32 << j);
                try_free(x2, m2);
                if p_in <= 11 {
                    for k in (j + 1)..p_in {
                        try_free(x2 ^ u_vals[k], m2 | (1u32 << k));
                    }
                }
            }
        }
        for k in 0..exits.len() {
            for j in 0..p_in {
                try_free(e_vals[k] ^ u_vals[j], targets[k] ^ (1u32 << j));
            }
        }
        for a in 0..exits.len() {
            for b in (a + 1)..exits.len() {
                try_free(e_vals[a] ^ e_vals[b], targets[a] ^ targets[b]);
            }
        }
    }
    let n_seed_free = extra_gm.len().min(4);
    for fi in 0..n_seed_free {
        let (fgm, flm) = extra_gm[fi];
        for j in 0..p_in {
            if extra_base.len() >= 12 {
                break;
            }
            let lm = flm ^ (1u32 << j);
            if lm == 0 || lm.count_ones() <= 1 || targets.contains(&lm) {
                continue;
            }
            if let Some(gid) = vs.val_to_id.get(fgm ^ u_vals[j]) {
                let gu = gid as usize;
                if !in_desc[gu] && vs.level[gu] < max_d_req && !extra_base.iter().any(|x| x.0 == lm) {
                    extra_base.push((lm, vs.level[gu]));
                }
            }
        }
    }
    if !extra_base.is_empty() {
        stats.ctx_hits += 1;
    }

    // 3. G22-B + G29 Global-Context Exact Branch-and-Bound (K in [4..7]) + Primal & Dual RNBP!
    let k_win = win.len();
    let mut best_local: Option<Vec<u32>> = None;
    let mut used_bnb = false;

    if k_win <= 7 && p_in <= 16 && targets.len() <= 7 {
        stats.bnb_props += 1;
        // Phase 0 (G29): If free global context wires exist, try strict `-2` collapse first!
        if !extra_base.is_empty() && k_win >= targets.len() + 2 {
            if let Some(sol2) = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win - 2, &[], rng, 120) {
                best_local = Some(sol2);
                used_bnb = true;
            }
        }
        // Phase 1: EXACT search for STRICT `-1` collapse (`budget = k_win - 1`)!
        if best_local.is_none() {
            if let Some(exact_sol) = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win - 1, &[], rng, 350) {
                best_local = Some(exact_sol);
                used_bnb = true;
            } else if k_win <= 6 && rng.f64() < 0.30 {
                // Phase 2: Novel exact `K`-gate algebraic basis rotation!
                let orig_masks: Vec<u32> = win
                    .iter()
                    .filter_map(|&w| find_loc(w, &loc_mask))
                    .collect();
                if let Some(rot_sol) = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win, &orig_masks, rng, 160) {
                    best_local = Some(rot_sol);
                    used_bnb = true;
                }
            }
        }
    }

    if best_local.is_none() {
        for trial in 0..2 {
            let tk = if trial == 0 { 1 } else { 3 };
            let lim = best_local.as_ref().map_or(k_win, |b| b.len());
            if let Some(ng) = local_rnbp_u32(p_in, &d_in, &extra_base, &targets, &d_req, lim, rng, tk) {
                if best_local.as_ref().map_or(true, |b| ng.len() < b.len()) {
                    best_local = Some(ng);
                }
            }
        }
        // G22-C: Non-uniform arrival/required-depth Tellegen Dual local RNBP!
        let lim_d = best_local.as_ref().map_or(k_win, |b| b.len());
        if let Some(dg) = local_dual_rnbp_u32(p_in, &d_in, &targets, &d_req, lim_d, rng, 2) {
            if best_local.as_ref().map_or(true, |b| dg.len() < b.len()) {
                best_local = Some(dg);
            }
        }
    }
    let Some(new_loc_gates) = best_local else {
        return (false, false);
    };

    // Convert local u32 masks -> concrete global `M` masks!
    let mut new_global_masks: Vec<M> = Vec::with_capacity(new_loc_gates.len());
    let mut has_novel = false;
    for &lm in &new_loc_gates {
        let mut gm = M::ZERO;
        let mut x = lm;
        while x != 0 {
            let j = x.trailing_zeros() as usize;
            gm ^= vs.vals[in_slots[j] as usize];
            x &= x - 1;
        }
        if !gm.is_zero() && gm.popcnt() > 1 {
            if vs.val_to_id.get(gm).is_none() {
                has_novel = true;
            }
            new_global_masks.push(gm);
        }
    }
    if new_loc_gates.len() >= k_win && !has_novel {
        return (false, false);
    }

    // 4. Transactional splice: remove non-target internal helpers of `win`, add `new_global_masks`, trim & peel!
    let removable: Vec<u16> = win
        .iter()
        .copied()
        .filter(|&w| !vs.is_target[w as usize] && !exits.contains(&w))
        .collect();
    if removable.is_empty() {
        return (false, false);
    }
    let old_sig = vs.value_sig();
    let mk = vs.journal_mark();
    vs.remove_many(&removable, false);
    for &gm in &new_global_masks {
        let _ = vs.add(gm, false);
    }
    if vs.ok() {
        vs.trim();
        if use_slack_peel && vs.gate_count() <= max_gates + 1 {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }
        let gc = vs.gate_count();
        let dc = vs.max_target_depth();
        let strict = gc < g_before || (gc == g_before && dc < d_before);
        let ok_d = if cap >= 12 { dc <= cap } else { dc <= d_before };
        if vs.ok() && (strict || (gc <= max_gates && ok_d && vs.value_sig() != old_sig)) {
            for &gm in &new_global_masks {
                if vs.val_to_id.get(gm).is_some() {
                    hot.add(gm);
                }
            }
            vs.commit_all();
            dead_mask.clear();
            stats.sub_acc += 1;
            if used_bnb {
                stats.bnb_acc += 1;
            }
            if gc < g_before {
                stats.sub_wins += 1;
                if used_bnb {
                    stats.bnb_wins += 1;
                }
                return (true, true);
            }
            return (true, strict);
        }
    }
    vs.rollback(mk);
    (false, false)
}

/// MOVE 10B (G49 BREAKTHROUGH — HyperFlux v24!): Layer-Aligned Middle-Cut `M = R * L` Resynthesis!
/// For circuits of depth `cap` (especially `d = 4..8`), selects a middle cut layer `L_cut in [2..cap-1]`,
/// clusters `k in [5..8]` correlated gates at layers `[L_cut-1, L_cut]` maximizing shared parents
/// (`|in_slots| <= 16`), computes exact arrival depths `d_in` & O(V) exact required depths `d_req`,
/// gathers zero-cost global context wires in `span(in_slots)`, and runs Exact Local BnB (480 nodes)
/// + Primal/Dual RNBP to rebalance the exact middle cut!
fn move_layer_cut_resynth<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    hot: &mut MaskRing<M>,
    d_req_buf: &mut Vec<u16>,
    max_gates: usize,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let cap = vs.depth_cap;
    if cap < 3 {
        return (false, false);
    }
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();
    let max_cut = cap.min(9);
    let target_lvl = if max_cut <= 2 {
        2u16
    } else {
        2 + (rng.usize((max_cut - 1) as usize) as u16)
    };
    let mut layer_nodes: Vec<u16> = Vec::with_capacity(64);
    for &u in &vs.alive_list {
        if (u as usize) >= vs.n_in && vs.level[u as usize] == target_lvl {
            layer_nodes.push(u);
        }
    }
    if layer_nodes.len() < 3 {
        return (false, false);
    }
    stats.lcut_props += 1;

    let seed = layer_nodes[rng.usize(layer_nodes.len())];
    let target_k = 5 + rng.usize(5); // 5..9 gates in v25!
    let mut win: Vec<u16> = Vec::with_capacity(target_k + 2);
    win.push(seed);

    let mut cur_parents: Vec<u16> = Vec::with_capacity(20);
    for p in [vs.par_a[seed as usize], vs.par_b[seed as usize]] {
        if p != u16::MAX && !cur_parents.contains(&p) {
            cur_parents.push(p);
        }
    }

    // Greedily add correlated gates at `[target_lvl - 1, target_lvl]` maximizing shared parents!
    let mut cands: Vec<u16> = Vec::with_capacity(96);
    for &u in &vs.alive_list {
        if (u as usize) >= vs.n_in
            && u != seed
            && (vs.level[u as usize] == target_lvl || vs.level[u as usize] + 1 == target_lvl)
        {
            cands.push(u);
        }
    }
    rng.shuffle(&mut cands);
    let lo_lvl = target_lvl.saturating_sub(1);

    while win.len() < target_k {
        let mut best_u = u16::MAX;
        let mut best_score = -1i32;
        for &u in cands.iter().take(48) {
            if win.contains(&u) {
                continue;
            }
            let pa = vs.par_a[u as usize];
            let pb = vs.par_b[u as usize];
            if pa == u16::MAX || pb == u16::MAX {
                continue;
            }
            let mut sc = 0i32;
            if win.contains(&pa) || cur_parents.contains(&pa) { sc += 4; }
            if win.contains(&pb) || cur_parents.contains(&pb) { sc += 4; }
            for &c in &vs.kids[u as usize] {
                if win.contains(&c) { sc += 5; }
            }
            if vs.level[u as usize] == target_lvl { sc += 1; }
            if sc > best_score {
                best_score = sc;
                best_u = u;
            }
        }
        if best_u == u16::MAX || best_score <= 0 {
            break;
        }
        win.push(best_u);
        for p in [vs.par_a[best_u as usize], vs.par_b[best_u as usize]] {
            if p != u16::MAX && vs.level[p as usize] <= lo_lvl && !cur_parents.contains(&p) {
                cur_parents.push(p);
            }
        }
    }
    if win.len() < 4 {
        return (false, false);
    }
    win.sort_unstable_by_key(|&id| (vs.level[id as usize], id));

    let mut in_slots: Vec<u16> = Vec::with_capacity(18);
    for &w in &win {
        for p in [vs.par_a[w as usize], vs.par_b[w as usize]] {
            if p == u16::MAX {
                return (false, false);
            }
            if !win.contains(&p) && !in_slots.contains(&p) {
                in_slots.push(p);
                if in_slots.len() > 16 {
                    return (false, false);
                }
            }
        }
    }
    if in_slots.len() < 3 {
        return (false, false);
    }

    let mut exits: Vec<u16> = Vec::with_capacity(10);
    for &w in &win {
        let is_exit = vs.is_target[w as usize]
            || vs.kids[w as usize].iter().any(|c| vs.alive[*c as usize] && !win.contains(c));
        if is_exit {
            exits.push(w);
            if exits.len() > 8 {
                return (false, false);
            }
        }
    }
    if exits.len() < 2 {
        return (false, false);
    }

    let p_in = in_slots.len();
    let mut loc_mask: Vec<(u16, u32)> = Vec::with_capacity(p_in + win.len());
    for (j, &u) in in_slots.iter().enumerate() {
        loc_mask.push((u, 1u32 << j));
    }
    let find_loc = |id: u16, lm: &[(u16, u32)]| -> Option<u32> {
        lm.iter().find(|&&(k, _)| k == id).map(|&(_, v)| v)
    };
    for &w in &win {
        let Some(ma) = find_loc(vs.par_a[w as usize], &loc_mask) else { return (false, false); };
        let Some(mb) = find_loc(vs.par_b[w as usize], &loc_mask) else { return (false, false); };
        loc_mask.push((w, ma ^ mb));
    }

    // Closed descendant cone of `win` for cycle safety + free context wires
    let mut in_desc = vec![false; vs.vals.len()];
    let mut dstack = win.clone();
    for &w in &win {
        in_desc[w as usize] = true;
    }
    while let Some(u) = dstack.pop() {
        for &c in &vs.kids[u as usize] {
            if vs.alive[c as usize] && !in_desc[c as usize] {
                in_desc[c as usize] = true;
                dstack.push(c);
            }
        }
    }
    // Convexity check: no in_slot may lie inside desc(win)
    if in_slots.iter().any(|&u| in_desc[u as usize]) {
        return (false, false);
    }

    compute_exact_d_req(vs, d_req_buf);
    let d_in: Vec<u16> = in_slots.iter().map(|&u| vs.level[u as usize]).collect();
    let mut targets: Vec<u32> = Vec::with_capacity(exits.len());
    let mut d_req: Vec<u16> = Vec::with_capacity(exits.len());
    for &v in &exits {
        let Some(mv) = find_loc(v, &loc_mask) else { return (false, false); };
        if mv == 0 || mv.count_ones() <= 1 {
            return (false, false);
        }
        targets.push(mv);
        d_req.push(d_req_buf[v as usize].max(vs.level[v as usize]));
    }

    // Zero-cost global context wires in `span(in_slots)`
    let max_d_req = d_req.iter().copied().max().unwrap_or(1);
    let mut extra_base: Vec<(u32, u16)> = Vec::with_capacity(14);
    let u_vals: Vec<M> = in_slots.iter().map(|&u| vs.vals[u as usize]).collect();
    let e_vals: Vec<M> = exits.iter().map(|&v| vs.vals[v as usize]).collect();
    {
        let mut try_free = |gm: M, lm: u32| {
            if extra_base.len() >= 14 || lm == 0 || lm.count_ones() <= 1 || targets.contains(&lm) {
                return;
            }
            if let Some(gid) = vs.val_to_id.get(gm) {
                let gu = gid as usize;
                if !in_desc[gu] && vs.level[gu] < max_d_req && !extra_base.iter().any(|x| x.0 == lm) {
                    extra_base.push((lm, vs.level[gu]));
                }
            }
        };
        for i in 0..p_in {
            for j in (i + 1)..p_in {
                let x2 = u_vals[i] ^ u_vals[j];
                let m2 = (1u32 << i) | (1u32 << j);
                try_free(x2, m2);
                if p_in <= 11 {
                    for k in (j + 1)..p_in {
                        try_free(x2 ^ u_vals[k], m2 | (1u32 << k));
                    }
                }
            }
        }
        for k in 0..exits.len() {
            for j in 0..p_in {
                try_free(e_vals[k] ^ u_vals[j], targets[k] ^ (1u32 << j));
            }
        }
        for a in 0..exits.len() {
            for b in (a + 1)..exits.len() {
                try_free(e_vals[a] ^ e_vals[b], targets[a] ^ targets[b]);
            }
        }
    }
    if !extra_base.is_empty() {
        stats.ctx_hits += 1;
    }

    let k_win = win.len();
    let mut best_local: Option<Vec<u32>> = None;
    if k_win <= 10 && targets.len() <= 7 {
        stats.bnb_props += 1;
        if !extra_base.is_empty() && k_win >= targets.len() + 2 {
            best_local = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win - 2, &[], rng, 250);
        }
        if best_local.is_none() {
            best_local = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win - 1, &[], rng, 1200);
        }
    }
    if best_local.is_none() {
        for tk in [1usize, 3usize] {
            let lim = best_local.as_ref().map_or(k_win, |b| b.len());
            if let Some(ng) = local_rnbp_u32(p_in, &d_in, &extra_base, &targets, &d_req, lim, rng, tk) {
                if best_local.as_ref().map_or(true, |b| ng.len() < b.len()) {
                    best_local = Some(ng);
                }
            }
        }
        let lim_d = best_local.as_ref().map_or(k_win, |b| b.len());
        if let Some(dg) = local_dual_rnbp_u32(p_in, &d_in, &targets, &d_req, lim_d, rng, 2) {
            if best_local.as_ref().map_or(true, |b| dg.len() < b.len()) {
                best_local = Some(dg);
            }
        }
    }
    let Some(new_loc_gates) = best_local else {
        return (false, false);
    };

    let mut new_global_masks: Vec<M> = Vec::with_capacity(new_loc_gates.len());
    let mut has_novel = false;
    for &lm in &new_loc_gates {
        let mut gm = M::ZERO;
        let mut x = lm;
        while x != 0 {
            let j = x.trailing_zeros() as usize;
            gm ^= vs.vals[in_slots[j] as usize];
            x &= x - 1;
        }
        if !gm.is_zero() && gm.popcnt() > 1 {
            if vs.val_to_id.get(gm).is_none() {
                has_novel = true;
            }
            new_global_masks.push(gm);
        }
    }
    if new_loc_gates.len() >= k_win && !has_novel {
        return (false, false);
    }

    let removable: Vec<u16> = win
        .iter()
        .copied()
        .filter(|&w| !vs.is_target[w as usize] && !exits.contains(&w))
        .collect();
    if removable.is_empty() {
        return (false, false);
    }
    let old_sig = vs.value_sig();
    let mk = vs.journal_mark();
    vs.remove_many(&removable, false);
    for &gm in &new_global_masks {
        let _ = vs.add(gm, false);
    }
    if vs.ok() {
        vs.trim();
        if use_slack_peel && vs.gate_count() <= max_gates + 1 {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }
        let gc = vs.gate_count();
        let dc = vs.max_target_depth();
        let strict = gc < g_before || (gc == g_before && dc < d_before);
        let ok_d = if cap >= 12 { dc <= cap } else { dc <= d_before };
        if vs.ok() && (strict || (gc <= max_gates && ok_d && vs.value_sig() != old_sig)) {
            for &gm in &new_global_masks {
                if vs.val_to_id.get(gm).is_some() {
                    hot.add(gm);
                }
            }
            vs.commit_all();
            dead_mask.clear();
            stats.lcut_acc += 1;
            if gc < g_before {
                stats.lcut_wins += 1;
                return (true, true);
            }
            return (true, strict);
        }
    }
    vs.rollback(mk);
    (false, false)
}

/// G63-A BREAKTHROUGH (`HyperFlux v26`): 3-Layer Mid-Layer Bottleneck Sandwich Resynthesis (`M = R * L`)!
fn move_midlayer_bottleneck_swap<M: Mask>(
    vs: &mut FlatValueSet<M>,
    rng: &mut Rng,
    dead_mask: &mut EpochMaskSet<M>,
    hot: &mut MaskRing<M>,
    d_req_buf: &mut Vec<u16>,
    max_gates: usize,
    use_slack_peel: bool,
    stats: &mut MoveStats,
) -> (bool, bool) {
    let cap = vs.depth_cap;
    if cap < 3 {
        return (false, false);
    }
    let g_before = vs.gate_count();
    let d_before = vs.max_target_depth();

    let mut mids: Vec<u16> = Vec::with_capacity(64);
    for &u in &vs.alive_list {
        let uu = u as usize;
        if uu < vs.n_in || vs.is_target[uu] {
            continue;
        }
        let lv = vs.level[uu];
        if lv >= 1 && lv < cap {
            let n_kids = vs.kids[uu].iter().filter(|&&c| vs.alive[c as usize]).count();
            if (1..=4).contains(&n_kids) {
                mids.push(u);
            }
        }
    }
    if mids.is_empty() {
        return (false, false);
    }
    stats.mb_props += 1;

    let seed = mids[rng.usize(mids.len())];
    let mut win: Vec<u16> = Vec::with_capacity(14);
    win.push(seed);
    for &c in &vs.kids[seed as usize] {
        if vs.alive[c as usize] && !win.contains(&c) {
            win.push(c);
        }
    }
    let mut mates: Vec<u16> = Vec::with_capacity(32);
    for &w in &win {
        for p in [vs.par_a[w as usize], vs.par_b[w as usize]] {
            if p != u16::MAX && (p as usize) >= vs.n_in && !vs.is_target[p as usize] && !win.contains(&p) && !mates.contains(&p) {
                let nk = vs.kids[p as usize].iter().filter(|&&c| vs.alive[c as usize] && !win.contains(&c)).count();
                if nk <= 2 {
                    mates.push(p);
                }
            }
        }
    }
    if !mates.is_empty() {
        rng.shuffle(&mut mates);
        for &m in mates.iter().take(2) {
            if win.len() >= 10 { break; }
            let extra_kids: Vec<u16> = vs.kids[m as usize].iter().copied().filter(|&c| vs.alive[c as usize] && !win.contains(&c)).collect();
            if win.len() + 1 + extra_kids.len() <= 11 {
                win.push(m);
                for ek in extra_kids { win.push(ek); }
            }
        }
    }
    if win.len() < 4 || win.len() > 11 {
        return (false, false);
    }
    win.sort_unstable_by_key(|&id| (vs.level[id as usize], id));

    let mut in_slots: Vec<u16> = Vec::with_capacity(18);
    for &w in &win {
        for p in [vs.par_a[w as usize], vs.par_b[w as usize]] {
            if p == u16::MAX { return (false, false); }
            if !win.contains(&p) && !in_slots.contains(&p) {
                in_slots.push(p);
                if in_slots.len() > 16 { return (false, false); }
            }
        }
    }
    if in_slots.len() < 3 { return (false, false); }

    let mut exits: Vec<u16> = Vec::with_capacity(9);
    for &w in &win {
        let is_exit = vs.is_target[w as usize]
            || vs.kids[w as usize].iter().any(|c| vs.alive[*c as usize] && !win.contains(c));
        if is_exit {
            exits.push(w);
            if exits.len() > 7 { return (false, false); }
        }
    }
    if exits.len() < 2 || exits.len() >= win.len() { return (false, false); }

    let p_in = in_slots.len();
    let mut loc_mask: Vec<(u16, u32)> = Vec::with_capacity(p_in + win.len());
    for (j, &u) in in_slots.iter().enumerate() { loc_mask.push((u, 1u32 << j)); }
    let find_loc = |id: u16, lm: &[(u16, u32)]| -> Option<u32> {
        lm.iter().find(|&&(k, _)| k == id).map(|&(_, v)| v)
    };
    for &w in &win {
        let Some(ma) = find_loc(vs.par_a[w as usize], &loc_mask) else { return (false, false); };
        let Some(mb) = find_loc(vs.par_b[w as usize], &loc_mask) else { return (false, false); };
        loc_mask.push((w, ma ^ mb));
    }

    let mut in_desc = vec![false; vs.vals.len()];
    let mut dstack = win.clone();
    for &w in &win { in_desc[w as usize] = true; }
    while let Some(u) = dstack.pop() {
        for &c in &vs.kids[u as usize] {
            if vs.alive[c as usize] && !in_desc[c as usize] {
                in_desc[c as usize] = true;
                dstack.push(c);
            }
        }
    }
    if in_slots.iter().any(|&u| in_desc[u as usize]) { return (false, false); }

    compute_exact_d_req(vs, d_req_buf);
    let d_in: Vec<u16> = in_slots.iter().map(|&u| vs.level[u as usize]).collect();
    let mut targets: Vec<u32> = Vec::with_capacity(exits.len());
    let mut d_req: Vec<u16> = Vec::with_capacity(exits.len());
    for &v in &exits {
        let Some(mv) = find_loc(v, &loc_mask) else { return (false, false); };
        if mv == 0 || mv.count_ones() <= 1 { return (false, false); }
        targets.push(mv);
        d_req.push(d_req_buf[v as usize].max(vs.level[v as usize]));
    }

    let max_d_req = d_req.iter().copied().max().unwrap_or(1);
    let mut extra_base: Vec<(u32, u16)> = Vec::with_capacity(18);
    let u_vals: Vec<M> = in_slots.iter().map(|&u| vs.vals[u as usize]).collect();
    let e_vals: Vec<M> = exits.iter().map(|&v| vs.vals[v as usize]).collect();
    {
        let mut try_free = |gm: M, lm: u32| {
            if extra_base.len() >= 18 || lm == 0 || lm.count_ones() <= 1 || targets.contains(&lm) { return; }
            if let Some(gid) = vs.val_to_id.get(gm) {
                let gu = gid as usize;
                if !in_desc[gu] && vs.level[gu] < max_d_req && !extra_base.iter().any(|x| x.0 == lm) {
                    extra_base.push((lm, vs.level[gu]));
                }
            }
        };
        for i in 0..p_in {
            for j in (i + 1)..p_in {
                let x2 = u_vals[i] ^ u_vals[j];
                let m2 = (1u32 << i) | (1u32 << j);
                try_free(x2, m2);
                if p_in <= 11 {
                    for k in (j + 1)..p_in {
                        try_free(x2 ^ u_vals[k], m2 | (1u32 << k));
                    }
                }
            }
        }
        for k in 0..exits.len() {
            for j in 0..p_in {
                try_free(e_vals[k] ^ u_vals[j], targets[k] ^ (1u32 << j));
            }
        }
        for a in 0..exits.len() {
            for b in (a + 1)..exits.len() {
                try_free(e_vals[a] ^ e_vals[b], targets[a] ^ targets[b]);
            }
        }
    }

    let k_win = win.len();
    let mut best_local: Option<Vec<u32>> = None;
    if k_win <= 10 && targets.len() <= 7 {
        stats.bnb_props += 1;
        if k_win >= targets.len() + 2 {
            best_local = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win - 2, &[], rng, 280);
        }
        if best_local.is_none() {
            best_local = local_exact_bnb_u32(p_in, &d_in, &extra_base, &targets, &d_req, k_win - 1, &[], rng, 1400);
        }
    }
    if best_local.is_none() {
        for tk in [1usize, 3usize] {
            let lim = best_local.as_ref().map_or(k_win, |b| b.len());
            if let Some(ng) = local_rnbp_u32(p_in, &d_in, &extra_base, &targets, &d_req, lim, rng, tk) {
                if best_local.as_ref().map_or(true, |b| ng.len() < b.len()) {
                    best_local = Some(ng);
                }
            }
        }
        let lim_d = best_local.as_ref().map_or(k_win, |b| b.len());
        if let Some(dg) = local_dual_rnbp_u32(p_in, &d_in, &targets, &d_req, lim_d, rng, 2) {
            if best_local.as_ref().map_or(true, |b| dg.len() < b.len()) {
                best_local = Some(dg);
            }
        }
    }
    let Some(new_loc_gates) = best_local else { return (false, false); };

    let mut new_global_masks: Vec<M> = Vec::with_capacity(new_loc_gates.len());
    let mut has_novel = false;
    for &lm in &new_loc_gates {
        let mut gm = M::ZERO;
        let mut x = lm;
        while x != 0 {
            let j = x.trailing_zeros() as usize;
            gm ^= vs.vals[in_slots[j] as usize];
            x &= x - 1;
        }
        if !gm.is_zero() && gm.popcnt() > 1 {
            if vs.val_to_id.get(gm).is_none() { has_novel = true; }
            new_global_masks.push(gm);
        }
    }
    if new_loc_gates.len() >= k_win && !has_novel { return (false, false); }

    let removable: Vec<u16> = win
        .iter()
        .copied()
        .filter(|&w| !vs.is_target[w as usize] && !exits.contains(&w))
        .collect();
    if removable.is_empty() { return (false, false); }

    let old_sig = vs.value_sig();
    let mk = vs.journal_mark();
    vs.remove_many(&removable, false);
    for &gm in &new_global_masks { let _ = vs.add(gm, false); }
    if vs.ok() {
        vs.trim();
        if use_slack_peel && vs.gate_count() <= max_gates + 1 {
            stats.slack_drops += vs.slack_peel(2) as u64;
        }
        let gc = vs.gate_count();
        let dc = vs.max_target_depth();
        let strict = gc < g_before || (gc == g_before && dc < d_before);
        let ok_d = if cap >= 12 { dc <= cap } else { dc <= d_before };
        if vs.ok() && (strict || (gc <= max_gates && ok_d && vs.value_sig() != old_sig)) {
            for &gm in &new_global_masks {
                if vs.val_to_id.get(gm).is_some() { hot.add(gm); }
            }
            vs.commit_all();
            dead_mask.clear();
            stats.mb_acc += 1;
            if gc < g_before {
                stats.mb_wins += 1;
                return (true, true);
            }
            return (true, strict);
        }
    }
    vs.rollback(mk);
    (false, false)
}

/// EXHAUSTIVE ZERO-TRUST SELFTEST for HyperFlux v24 kernel & moves!
pub fn run_selftest<M: Mask>(mat: &Matrix<M>, seed: &Circuit, cap: u16, steps: usize) {
    let mut vs = FlatValueSet::from_circuit(mat, seed, cap, true);
    assert!(vs.ok(), "Initial seed not ok at cap={}", cap);
    vs.trim();
    vs.commit_all();
    vs.assert_invariants().expect("Initial invariants failed");

    let mut rng = Rng::new(123456789);
    let mut dead_mask = EpochMaskSet::with_capacity(512);
    let mut tabu = EpochMaskSet::with_capacity(128);
    let mut cands_buf = Vec::new();
    let mut hoist_buf: Vec<(M, u16, bool)> = Vec::with_capacity(512);
    let mut col_buf: Vec<(M, u16)> = Vec::with_capacity(2048);
    let mut d_req_buf: Vec<u16> = Vec::with_capacity(512);
    let mut pool = MaskRing::new(1024, true);
    let mut hot = MaskRing::new(256, false);
    for &id in &vs.alive_list {
        if (id as usize) >= mat.cols {
            pool.add(vs.vals[id as usize]);
        }
    }
    let mut beam = DeadlineBeam::new(vs.vals.len() + 256);
    let mut stats = MoveStats::default();

    let mat_t = if mat.rows <= M::MAX_BITS {
        Some(mat.transpose())
    } else {
        None
    };

    for step in 1..=steps {
        let cur_g = vs.gate_count();
        let u = rng.f64();
        if u < 0.30 {
            move_remove1(&mut vs, &mut rng, &mut dead_mask, &tabu, true, &mut cands_buf, 3, 12, true, &mut stats);
        } else if u < 0.41 {
            move_quad_reassociate(&mut vs, &mut rng, &mut dead_mask, &mut cands_buf, true, &mut stats);
        } else if u < 0.48 {
            move_pivot_collapse(&mut vs, &mut rng, &mut dead_mask, &mut hot, true, &mut stats);
        } else if u < 0.54 {
            move_global_hoist(&mut vs, &mut rng, &mut dead_mask, &mut hot, &mut hoist_buf, &mut d_req_buf, false, true, &mut stats);
        } else if u < 0.60 {
            move_global_fo1_collide(&mut vs, &mut rng, &mut dead_mask, &mut hot, &mut col_buf, &mut d_req_buf, true, &mut stats);
        } else if u < 0.66 {
            move_remove2(&mut vs, &mut rng, &mut dead_mask, &mut cands_buf, true, true, &mut stats);
        } else if u < 0.73 {
            move_lns_rebuild(
                &mut vs,
                &mut beam,
                &mut rng,
                &mut dead_mask,
                &mut pool,
                &mut hot,
                cur_g,
                true,
                true,
                &mut stats,
            );
        } else if u < 0.78 {
            move_middle_cut_pivot(&mut vs, &mut beam, &mut rng, &mut dead_mask, &mut pool, &mut hot, cur_g, true, true, &mut stats);
        } else if u < 0.84 {
            move_submatrix_resynth(&mut vs, &mut rng, &mut dead_mask, &mut hot, cur_g, true, &mut stats);
        } else if u < 0.90 {
            move_layer_cut_resynth(&mut vs, &mut rng, &mut dead_mask, &mut hot, &mut d_req_buf, cur_g, true, &mut stats);
        } else if u < 0.93 {
            move_tabu_cone_ruin(&mut vs, &mut beam, &mut rng, &mut dead_mask, &mut tabu, &mut pool, &mut hot, cur_g + 2, true, false, &mut stats);
        } else if u < 0.95 {
            move_expand(&mut vs, &mut rng, &mut dead_mask, cur_g + 1, &mut stats);
        } else if u < 0.98 {
            move_slice_dual(&mut vs, &mut beam, &mut rng, &mut dead_mask, &mut pool, &mut hot, cur_g, true, true, &mut stats);
        } else if let Some(ref mt) = mat_t {
            move_dual_pingpong_shake(&mut vs, mat, mt, cap, &mut rng, &mut dead_mask, true, &mut stats);
        }

        if step % 15 == 0 || step == steps {
            vs.assert_invariants()
                .unwrap_or_else(|e| panic!("Invariant failed at step {}: {}", step, e));
            let c = vs.to_circuit(mat).compact::<M>();
            let (vg, vd) = c.verify(mat).expect("Circuit verify failed during selftest");
            assert!(vd <= cap as usize, "Depth cap violated: {} > {}", vd, cap);
            assert!(vg <= vs.gate_count(), "Compact gate count > live");
        }
        // Also test brute-force valid_repairs exactness every 50 steps!
        if step % 50 == 0 {
            if let Some(vid) = vs.random_helper(&mut rng) {
                let vm = vs.vals[vid as usize];
                let mk = vs.journal_mark();
                vs.remove_many(&[vid], false);
                if vs.any_target_stuck() {
                    let mut fast_r = Vec::new();
                    vs.valid_repairs(&mut fast_r, &[vm], 4096);
                    let mut slow_vs = vs.clone();
                    slow_vs.use_p2 = false;
                    let mut slow_r = Vec::new();
                    slow_vs.valid_repairs(&mut slow_r, &[vm], 4096);
                    let fs: HashSet<M> = fast_r.into_iter().collect();
                    let ss: HashSet<M> = slow_r.into_iter().collect();
                    assert_eq!(
                        fs, ss,
                        "valid_repairs p2 vs brute mismatch at step {}: fast={} slow={}",
                        step,
                        fs.len(),
                        ss.len()
                    );
                }
                vs.rollback(mk);
                vs.assert_invariants()
                    .unwrap_or_else(|e| panic!("Post-rollback invariant failed at step {}: {}", step, e));
            }
        }
    }
    println!(
        "SELFTEST PASS ({} steps): final={}@{} | r1={}/{}/{} quad={}/{}/{} piv={}/{}/{} hoist={}/{}/{} col={}/{}/{} sub={}/{}/{} r2={}/{}/{} lns={}/{}/{} sdual={}/{}/{} mcut={}/{}/{} pp={}/{}/{} ruin={}/{} exp={}/{} slack={}",
        steps,
        vs.gate_count(),
        vs.max_target_depth(),
        stats.r1_props, stats.r1_acc, stats.r1_wins,
        stats.quad_props, stats.quad_acc, stats.quad_wins,
        stats.piv_props, stats.piv_acc, stats.piv_wins,
        stats.hoist_props, stats.hoist_acc, stats.hoist_wins,
        stats.col_props, stats.col_acc, stats.col_wins,
        stats.sub_props, stats.sub_acc, stats.sub_wins,
        stats.r2_props, stats.r2_acc, stats.r2_wins,
        stats.lns_props, stats.lns_acc, stats.lns_wins,
        stats.sdual_props, stats.sdual_acc, stats.sdual_wins,
        stats.mcut_props, stats.mcut_acc, stats.mcut_wins,
        stats.pp_props, stats.pp_acc, stats.pp_wins,
        stats.ruin_props, stats.ruin_acc,
        stats.exp_props, stats.exp_acc, stats.slack_drops
    );
}

struct SharedState<M: Mask> {
    best_by_depth: BTreeMap<usize, Circuit>,
    best_at_cap: Option<(usize, usize, Circuit)>,
    elites: Vec<(u64, usize, usize, Circuit, Vec<M>)>,
    seen_sigs: HashSet<u64>,
}

impl<M: Mask> SharedState<M> {
    fn insert_diverse_elite(&mut self, mat: &Matrix<M>, sig: u64, vg: usize, vd: usize, c: Circuit) {
        if !self.seen_sigs.insert(sig) {
            return;
        }
        let ms = sorted_circuit_masks(mat, &c);
        self.elites.push((sig, vg, vd, c, ms));
        if self.elites.len() > 64 {
            // Preserve top-16 by (g, d) + 48 maximally diverse elites!
            self.elites.sort_by_key(|x| (x.1, x.2));
            let mut keep: Vec<(u64, usize, usize, Circuit, Vec<M>)> = Vec::with_capacity(48);
            for item in self.elites.drain(..16) {
                keep.push(item);
            }
            let rest: Vec<_> = self.elites.drain(..).collect();
            // Score remaining by minimum distance to kept elites (greedy farthest-point diversity!)
            let mut used = vec![false; rest.len()];
            while keep.len() < 48 {
                let mut best_idx = None;
                let mut best_sc = 0usize;
                for (i, cand) in rest.iter().enumerate() {
                    if used[i] { continue; }
                    let mut min_d = usize::MAX;
                    for k in keep.iter().take(24) {
                        let d = sym_diff_sorted(&cand.4, &k.4);
                        if d < min_d { min_d = d; }
                    }
                    let sc = min_d.saturating_mul(4).saturating_sub(cand.1.saturating_sub(keep[0].1) * 3);
                    if best_idx.is_none() || sc > best_sc {
                        best_sc = sc;
                        best_idx = Some(i);
                    }
                }
                if let Some(bi) = best_idx {
                    used[bi] = true;
                    keep.push(rest[bi].clone());
                } else {
                    break;
                }
            }
            self.elites = keep;
        }
    }
}

pub fn run_parallel_hyperflux<M: Mask>(
    mat: Arc<Matrix<M>>,
    seeds: Vec<Circuit>,
    out_path: &Path,
    cfg: SearchConfig,
) -> (Circuit, MoveStats) {
    let t0 = Instant::now();
    let real_cap = cfg.depth_cap;
    let search_cap = real_cap + cfg.soft_slack;

    // Enable Tellegen dualization for ANY square OR rectangular matrix whose rows fit in Mask!
    let mat_t = if mat.rows <= M::MAX_BITS {
        Some(Arc::new(mat.transpose()))
    } else {
        None
    };

    let shared = Arc::new(Mutex::new(SharedState::<M> {
        best_by_depth: BTreeMap::new(),
        best_at_cap: None,
        elites: Vec::new(),
        seen_sigs: HashSet::new(),
    }));

    // Register initial seeds + immediate slack_peel
    {
        let mut st = shared.lock().unwrap();
        for sc in &seeds {
            let c = sc.compact::<M>();
            if let Ok((g, d)) = c.verify(&mat) {
                let mut vs = FlatValueSet::from_circuit(&mat, &c, d as u16, false);
                let dropped = if cfg.enable_slack_peel { vs.slack_peel(3) } else { 0 };
                let c_clean = if dropped > 0 && vs.ok() {
                    let cc = vs.to_circuit(&mat).compact::<M>();
                    if let Ok((g2, d2)) = cc.verify(&mat) {
                        println!(
                            "[INIT SLACK-PEEL] {}@{} -> {}@{} (-{} gates instantly!!)",
                            g, d, g2, d2, g - g2
                        );
                        cc
                    } else {
                        c
                    }
                } else {
                    c
                };
                let (gc, dc) = c_clean.verify(&mat).unwrap();
                let sig = FlatValueSet::from_circuit(&mat, &c_clean, dc as u16, false).value_sig();
                st.insert_diverse_elite(&mat, sig, gc, dc, c_clean.clone());
                let entry = st.best_by_depth.entry(dc).or_insert_with(|| c_clean.clone());
                if gc < entry.gates.len() {
                    *entry = c_clean.clone();
                }
                if dc <= real_cap as usize {
                    let better = match &st.best_at_cap {
                        None => true,
                        Some((bg, bd, _)) => (gc, dc) < (*bg, *bd),
                    };
                    if better {
                        st.best_at_cap = Some((gc, dc, c_clean));
                    }
                }
            }
        }
    }

    let stop = Arc::new(AtomicBool::new(false));
    let total_props_atomic = Arc::new(AtomicU64::new(0));
    let global_stats = Arc::new(Mutex::new(MoveStats::default()));
    let deadline = t0 + Duration::from_secs_f64(cfg.seconds);

    let mut handles = Vec::new();
    for tid in 0..cfg.threads {
        let mat_c = Arc::clone(&mat);
        let mat_tc = mat_t.clone();
        let shared_c = Arc::clone(&shared);
        let stop_c = Arc::clone(&stop);
        let props_c = Arc::clone(&total_props_atomic);
        let stats_c = Arc::clone(&global_stats);
        let cfg_c = cfg.clone();
        let out_p = out_path.to_path_buf();

        handles.push(thread::spawn(move || {
            let mut rng =
                Rng::new(cfg_c.seed ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            let mut is_dual = cfg_c.enable_dual_workers
                && mat_tc.is_some()
                && cfg_c.threads >= 2
                && ((cfg_c.threads <= 4 && tid == cfg_c.threads - 1)
                    || (cfg_c.threads > 4 && tid % 4 == 3));
            let mut work_mat: &Matrix<M> = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };
            let mut other_mat: Option<&Matrix<M>> = if is_dual { Some(&mat_c) } else { mat_tc.as_deref() };
            // Specialized 4-Role Parallel Tempering + Macro-Basin Jumper (G57 HyperFlux v25!):
            //   0 = Greedy / FO1-FO3 Collide / Layer-Cut Sniper
            //   1 = Tabu Saddle / Middle-Cut Explorer
            //   2 = Macro-Basin Low-Depth Cone-Ruin Jumper (k=7..14, saddle=4..9 even at d=4..7!)
            //   3 = Online Full-State M <-> M^T Dual Island Flipper & Consensus Relink Hopper
            let role: usize = if cfg_c.threads == 1 {
                99
            } else if is_dual {
                3
            } else {
                tid % 3
            };

            let pick_start = |rng: &mut Rng, dual_now: bool| -> Circuit {
                let st = shared_c.lock().unwrap();
                let mut pool: Vec<&Circuit> = st
                    .elites
                    .iter()
                    .filter(|x| x.2 <= search_cap as usize)
                    .map(|x| &x.3)
                    .collect();
                if pool.is_empty() {
                    pool = st.elites.iter().map(|x| &x.3).collect();
                }
                let base = if !pool.is_empty() {
                    pool[rng.usize(pool.len())].clone()
                } else {
                    st.best_at_cap.as_ref().unwrap().2.clone()
                };
                if dual_now {
                    base.dualize_rectangular().compact::<M>()
                } else {
                    base
                }
            };

            let mut cur_circ = pick_start(&mut rng, is_dual);
            let mut work_cap = if is_dual {
                let d0 = cur_circ.verify(work_mat).map(|x| x.1 as u16).unwrap_or(search_cap);
                d0.max(search_cap)
            } else {
                search_cap
            };
            let mut vs = FlatValueSet::from_circuit(work_mat, &cur_circ, work_cap, true);
            if !vs.ok() {
                let d0 = cur_circ
                    .verify(work_mat)
                    .map(|x| x.1 as u16)
                    .unwrap_or(work_cap);
                work_cap = d0.max(work_cap);
                vs = FlatValueSet::from_circuit(work_mat, &cur_circ, work_cap, true);
            }
            vs.trim();
            vs.peel(&mut rng, 4);
            if cfg_c.enable_slack_peel {
                vs.slack_peel(2);
            }
            vs.commit_all();

            let mut pool = MaskRing::new(2048, true);
            let mut hot = MaskRing::new(512, false);
            {
                let cur_vals: Vec<M> = vs
                    .alive_list
                    .iter()
                    .copied()
                    .filter(|&id| (id as usize) >= work_mat.cols)
                    .map(|id| vs.vals[id as usize])
                    .collect();
                for &v in &cur_vals {
                    pool.add(v);
                }
                if cur_vals.len() >= 2 {
                    for _ in 0..400 {
                        let a = cur_vals[rng.usize(cur_vals.len())];
                        let b = cur_vals[rng.usize(cur_vals.len())];
                        pool.add(a ^ b);
                    }
                }
            }

            let mut chain_best_g = vs.gate_count();
            let mut chain_best_d = vs.max_target_depth();
            let mut chain_best_masks: Vec<M> = vs
                .alive_list
                .iter()
                .copied()
                .filter(|&id| (id as usize) >= work_mat.cols)
                .map(|id| vs.vals[id as usize])
                .collect();
            let mut dead_mask: EpochMaskSet<M> = EpochMaskSet::with_capacity(512);
            let mut tabu: EpochMaskSet<M> = EpochMaskSet::with_capacity(128);
            let mut tabu_ttl: u64 = 0;
            let mut cands_buf: Vec<M> = Vec::with_capacity(128);
            let mut hoist_buf: Vec<(M, u16, bool)> = Vec::with_capacity(512);
            let mut col_buf: Vec<(M, u16)> = Vec::with_capacity(2048);
            let mut d_req_buf: Vec<u16> = Vec::with_capacity(512);
            let mut beam = DeadlineBeam::new(vs.vals.len() + 256);
            let mut lstats = MoveStats::default();
            let mut stall_iters: u64 = 0;
            let mut above_best_iters: u64 = 0;
            let mut above_best_limit: u64 = 1200;
            let mut since_expand: u64 = 0;
            let mut iters: u64 = 0;

            while !stop_c.load(Ordering::Relaxed) {
                if (iters & 255) == 0 && Instant::now() >= deadline {
                    break;
                }
                iters += 1;
                stall_iters += 1;
                since_expand += 1;
                if tabu_ttl > 0 {
                    tabu_ttl -= 1;
                    if tabu_ttl == 0 {
                        tabu.clear();
                    }
                }

                let cur_g_pre = vs.gate_count();
                if cur_g_pre > chain_best_g {
                    above_best_iters += 1;
                    if above_best_iters >= above_best_limit {
                        above_best_iters = 0;
                        tabu.clear();
                        tabu_ttl = 0;
                        vs = FlatValueSet::from_masks(
                            work_mat.cols,
                            &work_mat.row_masks,
                            &chain_best_masks,
                            work_cap,
                            true,
                        );
                        vs.trim();
                        vs.commit_all();
                        dead_mask.clear();
                        continue;
                    }
                } else {
                    above_best_iters = 0;
                }

                // Helper-scaled 3-Phase Adaptive Move Scheduler + Parallel Tempering Roles (G12 HyperFlux v15!):
                // Steep descent (< t_plateau): pure fast v12+quad schedule!
                // Mature plateau / deep stall (>= t_plateau): Quad-Reassociate + Tabu Cone-Ruin + Middle-Cut +
                // Slice-Dual Saddle + Live Native Primal<->Dual Ping-Pong Shake!
                let n_h = cur_g_pre.saturating_sub(work_mat.rows).max(40) as u64;
                let t_plateau = match role {
                    0 => (n_h * 16).clamp(1_200, 7_500),
                    1 => (n_h * 8).clamp(700, 4_000),
                    _ => (n_h * 12).clamp(1_000, 6_000),
                };
                let t_deep = match role {
                    0 => (n_h * 70).clamp(6_000, 32_000),
                    1 => (n_h * 30).clamp(2_500, 16_000),
                    _ => (n_h * 45).clamp(3_500, 22_000),
                };

                let tabu_on = tabu_ttl > 0;
                let u = rng.f64();
                let (_accepted, strict) = if stall_iters < t_plateau {
                    if u < 0.984 {
                        move_remove1(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &tabu,
                            tabu_on,
                            &mut cands_buf,
                            1,
                            6,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < 0.989 {
                        move_quad_reassociate(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut cands_buf,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < 0.9917 {
                        move_pivot_collapse(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < 0.9920 {
                        move_global_hoist(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            &mut hoist_buf,
                            &mut d_req_buf,
                            true,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if cfg_c.enable_remove2 && u < 0.995 {
                        move_remove2(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut cands_buf,
                            false,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if cfg_c.enable_lns && u < 0.9985 {
                        let use_dl = cfg_c.enable_deadline && rng.f64() < 0.25;
                        move_lns_rebuild(
                            &mut vs,
                            &mut beam,
                            &mut rng,
                            &mut dead_mask,
                            &mut pool,
                            &mut hot,
                            cur_g_pre,
                            use_dl,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if cfg_c.enable_slice_dual {
                        move_slice_dual(
                            &mut vs,
                            &mut beam,
                            &mut rng,
                            &mut dead_mask,
                            &mut pool,
                            &mut hot,
                            cur_g_pre,
                            cfg_c.enable_deadline,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else {
                        move_remove1(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &tabu,
                            tabu_on,
                            &mut cands_buf,
                            1,
                            6,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    }
                } else {
                    let deep = stall_iters >= t_deep;
                    let allow_uphill = role != 0;
                    let is_gxor = work_cap >= 9;
                    let p_r1 = if deep {
                        if is_gxor { 0.956 } else { 0.958 }
                    } else {
                        0.976
                    };
                    let p_quad = p_r1 + if deep { 0.008 } else { 0.007 };
                    let p_piv = p_quad + if deep { 0.0045 } else { 0.0035 };
                    let p_hoist = p_piv + if deep { 0.0022 } else { 0.0014 };
                    let p_col = p_hoist + if deep { 0.0012 } else { 0.0005 };
                    let p_lcut = p_col + if deep { if is_gxor { 0.0018 } else { 0.0032 } } else { if is_gxor { 0.0004 } else { 0.0008 } };
                    let p_mb = p_lcut + if deep { if is_gxor { 0.0020 } else { 0.0038 } } else { if is_gxor { 0.0004 } else { 0.0010 } };
                    let p_sub = p_mb + if deep { if is_gxor { 0.0055 } else { 0.0032 } } else { 0.0005 };
                    let p_r2 = p_sub + if deep { 0.004 } else { 0.003 };
                    let p_lns = p_r2 + if deep { 0.0045 } else { 0.0030 };
                    let p_mcut = p_lns + if deep { 0.0020 } else { 0.0012 };
                    let p_sd = p_mcut + if deep { 0.0018 } else { 0.0010 };
                    let p_pp = p_sd + if role == 2 { 0.0007 } else { 0.0004 };
                    let exp_cooldown = match role {
                        1 => if deep { (n_h * 3).clamp(220, 1_000) } else { (n_h * 10).clamp(600, 2_000) },
                        _ => if deep { (n_h * 5).clamp(300, 1_400) } else { (n_h * 15).clamp(900, 3_000) },
                    };

                    if u < p_r1 {
                        move_remove1(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &tabu,
                            tabu_on,
                            &mut cands_buf,
                            1,
                            8,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_quad {
                        move_quad_reassociate(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut cands_buf,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_piv {
                        move_pivot_collapse(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_hoist {
                        move_global_hoist(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            &mut hoist_buf,
                            &mut d_req_buf,
                            false,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_col {
                        move_global_fo1_collide(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            &mut col_buf,
                            &mut d_req_buf,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_lcut {
                        move_layer_cut_resynth(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            &mut d_req_buf,
                            cur_g_pre,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_mb {
                        move_midlayer_bottleneck_swap(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            &mut d_req_buf,
                            cur_g_pre,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if u < p_sub {
                        move_submatrix_resynth(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut hot,
                            cur_g_pre,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if cfg_c.enable_remove2 && u < p_r2 {
                        move_remove2(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &mut cands_buf,
                            true,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if cfg_c.enable_lns && u < p_lns {
                        let lns_cap = if allow_uphill && deep && cur_g_pre == chain_best_g && since_expand >= exp_cooldown {
                            chain_best_g + 1
                        } else {
                            cur_g_pre
                        };
                        let res = move_lns_rebuild(
                            &mut vs,
                            &mut beam,
                            &mut rng,
                            &mut dead_mask,
                            &mut pool,
                            &mut hot,
                            lns_cap,
                            cfg_c.enable_deadline,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        );
                        if vs.gate_count() > chain_best_g {
                            since_expand = 0;
                            above_best_limit = (n_h * if role == 1 { 6 } else { 4 }).clamp(900, 4_500);
                        }
                        res
                    } else if u < p_mcut {
                        let mcap = if allow_uphill && deep && cur_g_pre == chain_best_g && since_expand >= exp_cooldown {
                            chain_best_g + 1
                        } else {
                            cur_g_pre
                        };
                        let res = move_middle_cut_pivot(
                            &mut vs,
                            &mut beam,
                            &mut rng,
                            &mut dead_mask,
                            &mut pool,
                            &mut hot,
                            mcap,
                            cfg_c.enable_deadline,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        );
                        if vs.gate_count() > chain_best_g {
                            since_expand = 0;
                            above_best_limit = (n_h * if role == 1 { 6 } else { 4 }).clamp(900, 4_500);
                        }
                        res
                    } else if cfg_c.enable_slice_dual && u < p_sd {
                        let sd_cap = if allow_uphill && deep && cur_g_pre == chain_best_g && since_expand >= exp_cooldown {
                            chain_best_g + 1
                        } else {
                            cur_g_pre
                        };
                        let res = move_slice_dual(
                            &mut vs,
                            &mut beam,
                            &mut rng,
                            &mut dead_mask,
                            &mut pool,
                            &mut hot,
                            sd_cap,
                            cfg_c.enable_deadline,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        );
                        if vs.gate_count() > chain_best_g {
                            since_expand = 0;
                            above_best_limit = (n_h * if role == 1 { 6 } else { 4 }).clamp(900, 4_500);
                        }
                        res
                    } else if deep && other_mat.is_some() && cur_g_pre <= chain_best_g && u < p_pp {
                        move_dual_pingpong_shake(
                            &mut vs,
                            work_mat,
                            other_mat.unwrap(),
                            work_cap,
                            &mut rng,
                            &mut dead_mask,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    } else if allow_uphill
                        && cfg_c.enable_expand
                        && cur_g_pre == chain_best_g
                        && since_expand >= exp_cooldown
                    {
                        since_expand = 0;
                        if deep && rng.f64() < if role == 1 || role == 2 { 0.78 } else { 0.58 } {
                            let is_macro = role == 2;
                            let saddle = if is_macro {
                                4 + rng.usize(6) // 4..9 gate macro-saddle even at d=4..7!
                            } else if work_cap >= 12 && role == 1 {
                                5 + rng.usize(5)
                            } else if work_cap >= 12 || role == 1 {
                                3
                            } else {
                                2
                            };
                            let ok_r = move_tabu_cone_ruin(
                                &mut vs,
                                &mut beam,
                                &mut rng,
                                &mut dead_mask,
                                &mut tabu,
                                &mut pool,
                                &mut hot,
                                chain_best_g + saddle,
                                cfg_c.enable_deadline,
                                is_macro,
                                &mut lstats,
                            );
                            if ok_r {
                                tabu_ttl = if is_macro || (work_cap >= 12 && role == 1) {
                                    (n_h * 9).clamp(3_000, 6_500)
                                } else {
                                    (n_h * 5).clamp(1_200, 3_500)
                                };
                                above_best_limit = if is_macro || (work_cap >= 12 && role == 1) {
                                    (n_h * 20).clamp(5_000, 15_000)
                                } else {
                                    (n_h * if role == 1 { 8 } else { 6 }).clamp(1_400, 6_000)
                                };
                            }
                            (ok_r, false)
                        } else {
                            let ok_e = move_expand(
                                &mut vs,
                                &mut rng,
                                &mut dead_mask,
                                chain_best_g + 1,
                                &mut lstats,
                            );
                            if ok_e {
                                above_best_limit = (n_h * 4).clamp(900, 2_800);
                            }
                            (ok_e, false)
                        }
                    } else {
                        move_remove1(
                            &mut vs,
                            &mut rng,
                            &mut dead_mask,
                            &tabu,
                            tabu_on,
                            &mut cands_buf,
                            1,
                            12,
                            cfg_c.enable_slack_peel,
                            &mut lstats,
                        )
                    }
                };

                // G7-C: Periodic Slack Peel + Cooperative Inter-Worker SharedHotPool Cross-Pollination!
                if iters % 16384 == 0 {
                    if cfg_c.enable_slack_peel {
                        let sd = vs.slack_peel(2);
                        if sd > 0 {
                            vs.commit_all();
                            dead_mask.clear();
                            lstats.slack_drops += sd as u64;
                        }
                    }
                    if !is_dual {
                        let donor_opt = {
                            let st = shared_c.lock().unwrap();
                            if st.elites.len() >= 2 {
                                Some(st.elites[rng.usize(st.elites.len())].3.clone())
                            } else {
                                None
                            }
                        };
                        if let Some(dc) = donor_opt {
                            let (dvals, _) = dc.eval::<M>();
                            let n_d = dvals.len().saturating_sub(work_mat.cols);
                            if n_d > 0 {
                                for _ in 0..32 {
                                    let m = dvals[work_mat.cols + rng.usize(n_d)];
                                    if m.popcnt() > 1 && vs.val_to_id.get(m).is_none() {
                                        hot.add(m);
                                    }
                                }
                            }
                        }
                    }
                }

                let cur_g = vs.gate_count();
                let cur_d = vs.max_target_depth();

                if strict || cur_g < chain_best_g || (cur_g == chain_best_g && cur_d < chain_best_d)
                {
                    if cur_g < chain_best_g || (cur_g == chain_best_g && cur_d < chain_best_d) {
                        chain_best_g = cur_g;
                        chain_best_d = cur_d;
                        chain_best_masks = vs
                            .alive_list
                            .iter()
                            .copied()
                            .filter(|&id| (id as usize) >= work_mat.cols)
                            .map(|id| vs.vals[id as usize])
                            .collect();
                        stall_iters = 0;

                        let raw_c = vs.to_circuit(work_mat).compact::<M>();
                        let primal_c = if is_dual {
                            raw_c.dualize_rectangular().compact::<M>()
                        } else {
                            raw_c
                        };

                        if let Ok((vg, vd)) = primal_c.verify(&mat_c) {
                            let sig = FlatValueSet::from_circuit(&mat_c, &primal_c, vd as u16, false)
                                .value_sig();
                            let mut st = shared_c.lock().unwrap();
                            st.insert_diverse_elite(&mat_c, sig, vg, vd, primal_c.clone());
                            let is_new_d = match st.best_by_depth.get(&vd) {
                                None => true,
                                Some(old) => vg < old.gates.len(),
                            };
                            if is_new_d {
                                st.best_by_depth.insert(vd, primal_c.clone());
                            }
                            if vd <= real_cap as usize {
                                let is_best = match &st.best_at_cap {
                                    None => true,
                                    Some((bg, bd, _)) => (vg, vd) < (*bg, *bd),
                                };
                                if is_best {
                                    let elapsed = t0.elapsed().as_secs_f64();
                                    println!(
                                        "[HYPERFLUX t={:6.2}s w={:02} dual={}] NEW BEST {}@{} (r1w={} r2w={} lnsw={} sdw={} slk={})",
                                        elapsed,
                                        tid,
                                        is_dual,
                                        vg,
                                        vd,
                                        lstats.r1_wins,
                                        lstats.r2_wins,
                                        lstats.lns_wins,
                                        lstats.sdual_wins,
                                        lstats.slack_drops
                                    );
                                    st.best_at_cap = Some((vg, vd, primal_c.clone()));
                                    let _ = primal_c.save_slp(
                                        &out_p,
                                        &format!("HyperFlux v5 {}@{} t={:.2}s", vg, vd, elapsed),
                                    );
                                }
                            }
                        }
                    }
                }

                // Periodic Path Relinking + Adopt-Best / Restart on Stall (faster 65k cycle in v13!)
                if stall_iters >= 65_000 {
                    stall_iters = 0;
                    // Also record current plateau circuit as a distinct elite for Path Relinking!
                    if cur_g <= chain_best_g + 1 && vs.ok() {
                        let raw_c = vs.to_circuit(work_mat).compact::<M>();
                        let pc = if is_dual {
                            raw_c.dualize_rectangular().compact::<M>()
                        } else {
                            raw_c
                        };
                        if let Ok((vg, vd)) = pc.verify(&mat_c) {
                            let sig =
                                FlatValueSet::from_circuit(&mat_c, &pc, vd as u16, false).value_sig();
                            let mut st = shared_c.lock().unwrap();
                            st.insert_diverse_elite(&mat_c, sig, vg, vd, pc);
                        }
                    }

                    // G49 v24: Max-Symmetric-Difference Cross-Island Path Relinking!
                    let relink_parents = {
                        let st = shared_c.lock().unwrap();
                        let elig: Vec<usize> = (0..st.elites.len())
                            .filter(|&i| st.elites[i].2 <= real_cap as usize)
                            .collect();
                        if elig.len() >= 2 {
                            let min_g = elig.iter().map(|&i| st.elites[i].1).min().unwrap_or(0);
                            let top_cands: Vec<usize> = elig.iter().copied().filter(|&i| st.elites[i].1 <= min_g + 1).collect();
                            let p1 = if !top_cands.is_empty() {
                                top_cands[rng.usize(top_cands.len())]
                            } else {
                                elig[rng.usize(elig.len())]
                            };
                            // Choose p2 maximizing symmetric difference `sym_diff_sorted` from p1 within min_g+3!
                            let mut p2 = elig[0];
                            let mut best_d2 = 0usize;
                            for &idx in &elig {
                                if idx == p1 || st.elites[idx].1 > min_g + 3 { continue; }
                                let d = sym_diff_sorted(&st.elites[p1].4, &st.elites[idx].4) + rng.usize(5);
                                if d > best_d2 || p2 == p1 {
                                    best_d2 = d;
                                    p2 = idx;
                                }
                            }
                            let mut chosen = vec![st.elites[p1].3.clone(), st.elites[p2].3.clone()];
                            if elig.len() >= 3 && rng.f64() < 0.55 {
                                let mut p3 = None;
                                let mut best_d3 = 0usize;
                                for &idx in &elig {
                                    if idx == p1 || idx == p2 || st.elites[idx].1 > min_g + 3 { continue; }
                                    let d = sym_diff_sorted(&st.elites[p1].4, &st.elites[idx].4)
                                        .min(sym_diff_sorted(&st.elites[p2].4, &st.elites[idx].4))
                                        + rng.usize(5);
                                    if d > best_d3 {
                                        best_d3 = d;
                                        p3 = Some(idx);
                                    }
                                }
                                if let Some(i3) = p3 {
                                    chosen.push(st.elites[i3].3.clone());
                                }
                            }
                            Some(chosen)
                        } else {
                            None
                        }
                    };
                    if let Some(ps) = relink_parents {
                        let refs: Vec<&Circuit> = ps.iter().collect();
                        if let Some(hyb) = path_relink(&mat_c, &refs, real_cap, &mut rng, 6) {
                            if let Ok((vg, vd)) = hyb.verify(&mat_c) {
                                let sig = FlatValueSet::from_circuit(&mat_c, &hyb, vd as u16, false).value_sig();
                                let mut st = shared_c.lock().unwrap();
                                st.insert_diverse_elite(&mat_c, sig, vg, vd, hyb.clone());
                                let is_best = match &st.best_at_cap {
                                    None => true,
                                    Some((bg, bd, _)) => (vg, vd) < (*bg, *bd),
                                };
                                if is_best {
                                    lstats.relink_wins += 1;
                                    let elapsed = t0.elapsed().as_secs_f64();
                                    println!(
                                        "[HYPERFLUX-v24-RELINK({}p) t={:6.2}s w={:02}] NEW BEST {}@{}!!",
                                        refs.len(), elapsed, tid, vg, vd
                                    );
                                    st.best_at_cap = Some((vg, vd, hyb.clone()));
                                    let _ = hyb.save_slp(
                                        &out_p,
                                        &format!("HyperFlux v24 Relink {}@{}", vg, vd),
                                    );
                                }
                            }
                        }
                    }

                    // G49 v24: Online Full-State `M <-> M^T` Island Flip for role-2 hoppers on stall!
                    if cfg_c.enable_dual_workers && mat_tc.is_some() && (role == 2 || role == 3) && rng.f64() < 0.45 {
                        is_dual = !is_dual;
                        work_mat = if is_dual { mat_tc.as_ref().unwrap() } else { &mat_c };
                        other_mat = if is_dual { Some(&mat_c) } else { mat_tc.as_deref() };
                    }

                    // Pull best or distinct elite
                    if rng.f64() < 0.72 || is_dual {
                        cur_circ = pick_start(&mut rng, is_dual);
                        let d0 = cur_circ.verify(work_mat).map(|x| x.1 as u16).unwrap_or(work_cap);
                        let cap_use = if is_dual { d0.max(search_cap) } else { search_cap };
                        work_cap = cap_use;
                        vs = FlatValueSet::from_circuit(work_mat, &cur_circ, work_cap, true);
                    } else {
                        vs = FlatValueSet::from_masks(
                            work_mat.cols,
                            &work_mat.row_masks,
                            &chain_best_masks,
                            work_cap,
                            true,
                        );
                    }
                    if vs.ok() {
                        vs.trim();
                        vs.commit_all();
                        chain_best_g = vs.gate_count();
                        chain_best_d = vs.max_target_depth();
                        chain_best_masks = vs
                            .alive_list
                            .iter()
                            .copied()
                            .filter(|&id| (id as usize) >= work_mat.cols)
                            .map(|id| vs.vals[id as usize])
                            .collect();
                        dead_mask.clear();
                    }
                }
            }

            props_c.fetch_add(lstats.total_props(), Ordering::Relaxed);
            stats_c.lock().unwrap().merge(&lstats);
        }));
    }

    for h in handles {
        h.join().unwrap();
    }

    let elapsed = t0.elapsed().as_secs_f64().max(1e-6);
    let final_stats = global_stats.lock().unwrap().clone();
    let total_p = final_stats.total_props();
    let per_core = (total_p as f64) / (elapsed * (cfg.threads as f64));
    println!(
        "[HYPERFLUX v26 DONE] elapsed={:.2}s threads={} total_props={} ({:.1} props/s/core) | r1={}/{}/{} quad={}/{}/{} piv={}/{}/{} hoist={}/{}/{} col={}/{}/{} lcut={}/{}/{} mb={}/{}/{} sub={}/{}/{} bnb={}/{}/{} ctx={} r2={}/{}/{} lns={}/{}/{} sdual={}/{}/{} mcut={}/{}/{} pp={}/{}/{} ruin={}/{} exp={}/{} slack={} relink_w={}",
        elapsed,
        cfg.threads,
        total_p,
        per_core,
        final_stats.r1_props, final_stats.r1_acc, final_stats.r1_wins,
        final_stats.quad_props, final_stats.quad_acc, final_stats.quad_wins,
        final_stats.piv_props, final_stats.piv_acc, final_stats.piv_wins,
        final_stats.hoist_props, final_stats.hoist_acc, final_stats.hoist_wins,
        final_stats.col_props, final_stats.col_acc, final_stats.col_wins,
        final_stats.lcut_props, final_stats.lcut_acc, final_stats.lcut_wins,
        final_stats.mb_props, final_stats.mb_acc, final_stats.mb_wins,
        final_stats.sub_props, final_stats.sub_acc, final_stats.sub_wins,
        final_stats.bnb_props, final_stats.bnb_acc, final_stats.bnb_wins,
        final_stats.ctx_hits,
        final_stats.r2_props, final_stats.r2_acc, final_stats.r2_wins,
        final_stats.lns_props, final_stats.lns_acc, final_stats.lns_wins,
        final_stats.sdual_props, final_stats.sdual_acc, final_stats.sdual_wins,
        final_stats.mcut_props, final_stats.mcut_acc, final_stats.mcut_wins,
        final_stats.pp_props, final_stats.pp_acc, final_stats.pp_wins,
        final_stats.ruin_props, final_stats.ruin_acc,
        final_stats.exp_props, final_stats.exp_acc,
        final_stats.slack_drops,
        final_stats.relink_wins
    );

    let st = shared.lock().unwrap();
    if let Some(ref ddir) = cfg.dump_elites_dir {
        let dp = Path::new(ddir);
        let _ = std::fs::create_dir_all(dp);
        let mut sorted_e = st.elites.clone();
        sorted_e.sort_by_key(|x| (x.1, x.2));
        for (idx, (_, g, d, c, _)) in sorted_e.iter().take(16).enumerate() {
            let fp = dp.join(format!("elite_{:02}_xor{}_d{}.slp", idx, g, d));
            let _ = c.save_slp(&fp, &format!("HyperFlux v24 elite {}@{}", g, d));
        }
    }

    let winner = st
        .best_at_cap
        .as_ref()
        .map(|x| x.2.clone())
        .unwrap_or_else(|| seeds[0].clone());
    (winner, final_stats)
}
