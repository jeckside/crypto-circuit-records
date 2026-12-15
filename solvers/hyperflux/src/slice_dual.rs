use crate::flat_vset::FlatValueSet;
use crate::mask::{Circuit, Mask, Matrix, Rng};
use std::collections::{HashMap, HashSet};

/// Internal sub-DAG slice dualization operator:
/// Internal Sub-DAG Slice Dualization!
///
/// Given a live ValueSet `vs`, selects an internal depth window `[d_lo .. d_hi]` (or random connected
/// sub-DAG of <= 64 feeder wires and <= 64 exit wires), extracts the exact rectangular sub-circuit `S`,
/// applies exact Rectangular Tellegen Transposition (`S^T`), performs ultra-fast dual-space walk
/// (`remove1` + `peel` in `S^T`), transposes back (`(S^T)'^T`), and maps EVERY newly discovered
/// intermediate wire back to a valid full-circuit mask `M`!
///
/// Those dual-origin masks are mathematically unreachable by single-step primal walks because
/// Tellegen transposition swaps fanout cones with linear combinations!
pub fn generate_slice_dual_masks<M: Mask>(
    vs: &FlatValueSet<M>,
    rng: &mut Rng,
    dual_steps: usize,
) -> (Vec<u16>, Vec<M>) {
    let cap = vs.depth_cap;
    if cap < 3 {
        return (Vec::new(), Vec::new());
    }

    // Pick a connected sub-DAG seed inside the live witness DAG (size 12..40 internal gates)
    // with <= 64 distinct feeder wires and <= 64 distinct exit wires!
    let mut all_live: Vec<u16> = Vec::with_capacity(vs.alive_list.len());
    for &id in &vs.alive_list {
        if (id as usize) >= vs.n_in && vs.level[id as usize] <= cap {
            all_live.push(id);
        }
    }
    if all_live.len() < 12 {
        return (Vec::new(), Vec::new());
    }

    // Choose a random depth window or random connected cluster of 14..38 gates
    let target_sz = 14 + rng.usize(25);
    let seed = all_live[rng.usize(all_live.len())];
    let mut sub_set: HashSet<u16> = HashSet::with_capacity(target_sz * 2);
    let mut sub_vec: Vec<u16> = Vec::with_capacity(target_sz);
    sub_set.insert(seed);
    sub_vec.push(seed);

    let mut head = 0usize;
    while sub_vec.len() < target_sz && head < sub_vec.len() {
        let u = sub_vec[head];
        head += 1;
        let mut nbs: Vec<u16> = Vec::with_capacity(8);
        let pa = vs.par_a[u as usize];
        let pb = vs.par_b[u as usize];
        if pa != u16::MAX && (pa as usize) >= vs.n_in {
            nbs.push(pa);
        }
        if pb != u16::MAX && (pb as usize) >= vs.n_in {
            nbs.push(pb);
        }
        for &k in &vs.kids[u as usize] {
            if vs.level[k as usize] <= cap {
                nbs.push(k);
            }
        }
        rng.shuffle(&mut nbs);
        for nb in nbs {
            if sub_set.insert(nb) {
                sub_vec.push(nb);
                if sub_vec.len() >= target_sz {
                    break;
                }
            }
        }
    }

    if sub_vec.len() < 8 {
        return (Vec::new(), Vec::new());
    }
    // Sort slice gates topologically by (level, slot)
    sub_vec.sort_by_key(|&u| (vs.level[u as usize], u));

    // Identify feeder wires (inputs to the slice = parents outside sub_set)
    // and exit wires (outputs of the slice = nodes in sub_set that are targets OR have a kid outside sub_set)
    let mut feeders: Vec<u16> = Vec::new();
    let mut feeder_idx: HashMap<u16, u16> = HashMap::new();
    let mut exits: Vec<u16> = Vec::new();

    for &u in &sub_vec {
        let pa = vs.par_a[u as usize];
        let pb = vs.par_b[u as usize];
        for p in [pa, pb] {
            if !sub_set.contains(&p) && !feeder_idx.contains_key(&p) {
                let idx = feeders.len() as u16;
                feeder_idx.insert(p, idx);
                feeders.push(p);
            }
        }
        let is_exit = vs.is_target[u as usize]
            || vs.kids[u as usize].iter().any(|k| !sub_set.contains(k));
        if is_exit {
            exits.push(u);
        }
    }

    // Must fit in u64 mask for both primal slice (<=64 feeders) and dual slice (<=64 exits)!
    if feeders.is_empty() || exits.is_empty() || feeders.len() > 64 || exits.len() > 64 {
        return (Vec::new(), Vec::new());
    }

    // Build concrete sub-circuit `sub_c` over `n_in = feeders.len()`
    let n_f = feeders.len();
    let mut slot_to_wid: HashMap<u16, u16> = HashMap::with_capacity(n_f + sub_vec.len());
    for (i, &f) in feeders.iter().enumerate() {
        slot_to_wid.insert(f, i as u16);
    }
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(sub_vec.len());
    for &u in &sub_vec {
        let wa = slot_to_wid[&vs.par_a[u as usize]];
        let wb = slot_to_wid[&vs.par_b[u as usize]];
        let wid = (n_f + gates.len()) as u16;
        gates.push(if wa < wb { (wa, wb) } else { (wb, wa) });
        slot_to_wid.insert(u, wid);
    }
    let outputs: Vec<u16> = exits.iter().map(|e| slot_to_wid[e]).collect();
    let sub_c = Circuit {
        n_in: n_f,
        gates,
        outputs,
    };

    // Exact Rectangular Tellegen Transposition S -> S^T!
    let dual_c = sub_c.dualize_rectangular().compact::<u64>();
    let (d_vals, d_deps) = dual_c.eval::<u64>();
    let dual_rows: Vec<u64> = dual_c.outputs.iter().map(|&o| d_vals[o as usize]).collect();
    let dual_cap = dual_c
        .outputs
        .iter()
        .map(|&o| d_deps[o as usize])
        .max()
        .unwrap_or(1)
        .max(1);
    let dual_mat = Matrix::<u64> {
        rows: dual_rows.len(),
        cols: dual_c.n_in,
        row_masks: dual_rows,
    };
    if dual_c.verify(&dual_mat).is_err() {
        return (Vec::new(), Vec::new());
    }

    // Walk inside the DUAL of the slice for `dual_steps` fast remove1/peel steps!
    let mut dvs = FlatValueSet::<u64>::from_circuit(&dual_mat, &dual_c, dual_cap, false);
    if !dvs.ok() {
        return (Vec::new(), Vec::new());
    }
    dvs.trim();
    dvs.peel(rng, 2);
    dvs.commit_all();

    let mut cands_buf: Vec<u64> = Vec::with_capacity(32);
    for _ in 0..dual_steps {
        let Some(vid) = dvs.random_helper(rng) else {
            break;
        };
        let vm = dvs.vals[vid as usize];
        let g0 = dvs.gate_count();
        let mk = dvs.journal_mark();
        dvs.remove_many(&[vid], false);
        if !dvs.any_target_stuck() {
            dvs.trim();
            dvs.commit_all();
            continue;
        }
        dvs.valid_repairs(&mut cands_buf, &[vm], 64);
        if cands_buf.is_empty() {
            dvs.rollback(mk);
            continue;
        }
        rng.shuffle(&mut cands_buf);
        let mut best_g = usize::MAX;
        let mut best_w = None;
        for &w in cands_buf.iter().take(6) {
            let mk2 = dvs.journal_mark();
            if dvs.add(w, false).is_some() && dvs.ok() {
                dvs.trim();
                let gc = dvs.gate_count();
                if gc <= g0 && gc < best_g {
                    best_g = gc;
                    best_w = Some(w);
                }
            }
            dvs.rollback(mk2);
        }
        if let Some(w) = best_w {
            dvs.add(w, false);
            dvs.trim();
            dvs.commit_all();
        } else {
            dvs.rollback(mk);
        }
    }
    dvs.peel(rng, 1);
    dvs.commit_all();

    // Transpose the evolved dual slice BACK to primal slice `(S^T)'^T`!
    if !dvs.ok() {
        return (Vec::new(), Vec::new());
    }
    let dual_evolved = dvs.to_circuit(&dual_mat).compact::<u64>();
    let primal_new = dual_evolved.dualize_rectangular().compact::<u64>();
    let (p_vals, _) = primal_new.eval::<u64>();

    // Translate every new intermediate wire mask in `primal_new` (bits over `feeders`)
    // back into full-circuit mask `M`!
    let feeder_masks: Vec<M> = feeders.iter().map(|&f| vs.vals[f as usize]).collect();
    let mut new_masks: Vec<M> = Vec::with_capacity(primal_new.gates.len());
    for &lm in &p_vals[n_f..] {
        let mut fm = M::ZERO;
        let mut tmp = lm;
        while tmp != 0 {
            let b = tmp.trailing_zeros() as usize;
            tmp &= tmp - 1;
            if b < feeder_masks.len() {
                fm ^= feeder_masks[b];
            }
        }
        if !fm.is_zero()
            && fm.min_depth_lb() < cap
            && vs.val_to_id.get(fm).is_none()
            && !new_masks.contains(&fm)
        {
            new_masks.push(fm);
        }
    }

    // Victims are the non-target internal slice helpers (so LNS/extract actively prefers the dual-origin wires!)
    let victims: Vec<u16> = sub_vec
        .into_iter()
        .filter(|&u| !vs.is_target[u as usize])
        .collect();
    (victims, new_masks)
}
