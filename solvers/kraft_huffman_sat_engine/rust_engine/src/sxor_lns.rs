use crate::bits::{BitVec, Rng};
use crate::circuit::SxorCircuit;
use crate::matrix::Matrix;
use crate::sxor_construct::{depth_oriented_cnot_construct, xzlbz_reduce_to_perm, SxorObjective};
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Exact CNOT commutation predicate:
/// CNOT(t1, c1) and CNOT(t2, c2) commute iff t1 != c2 AND t2 != c1.
#[inline(always)]
pub fn cnots_commute(g1: (u8, u8), g2: (u8, u8)) -> bool {
    g1.0 != g2.1 && g2.0 != g1.1
}

/// Exact CNOT peephole optimizer:
/// 1) Cancels identical commutable CNOT pairs (2 -> 0)
/// 2) Applies exact triangle reduction (3 -> 2):
///    CNOT(b, a) CNOT(c, b) CNOT(b, a) == CNOT(c, b) CNOT(c, a)  (and reverse!)
pub fn cnot_peephole(cnots: &[(u8, u8)]) -> Vec<(u8, u8)> {
    let mut seq = cnots.to_vec();
    loop {
        let mut changed = false;
        let len = seq.len();

        // Pass 1: 2 -> 0 commutable cancellation
        'outer: for i in 0..len {
            let gi = seq[i];
            for j in (i + 1)..len {
                if seq[j] == gi {
                    // Exact match found with nothing blocking between i and j!
                    seq.remove(j);
                    seq.remove(i);
                    changed = true;
                    break 'outer;
                }
                if !cnots_commute(gi, seq[j]) {
                    break;
                }
            }
        }
        if changed {
            continue;
        }

        // Pass 2: 3 -> 2 triangle reduction (commuting g_i right to meet g_j, g_k)
        // Pattern: (t1, c1), (t2, c2), (t1, c1) where c2 == t1 and t2 != c1:
        // Applying (t1, c1) -> (t2, t1) -> (t1, c1) leaves x[t1] unchanged and x[t2] ^= x[t1] ^ x[c1]!
        // Which equals (t2, t1), (t2, c1) (ONLY 2 CNOTs instead of 3!)
        // Dual pattern: (t1, c1), (t2, c2), (t1, c1) where t2 == c1 and c2 != t1:
        // Applying (t1, c1) -> (c1, c2) -> (t1, c1) leaves x[c1] ^= x[c2] and x[t1] ^= x[c2]!
        // Which equals (t1, c2), (c1, c2) (ONLY 2 CNOTs instead of 3!)
        let len = seq.len();
        'tri: for i in 0..len {
            let g1 = seq[i];
            // Move g1 forward past commuting gates until it hits a non-commuting gate g2 at pos j
            let mut j = i + 1;
            while j < len && cnots_commute(g1, seq[j]) {
                j += 1;
            }
            if j >= len {
                continue;
            }
            let g2 = seq[j];
            if g2 == g1 {
                continue;
            }
            // Look after j for another copy of g1 that commutes with everything in (j+1..k)
            for k in (j + 1)..len {
                if seq[k] == g1 {
                    // Check triangle identities on (g1, g2, g1)!
                    if g2.1 == g1.0 && g2.0 != g1.1 {
                        // (t1, c1), (t2, t1), (t1, c1) -> (t2, t1), (t2, c1)
                        seq.remove(k);
                        seq[j] = g2;
                        seq.insert(j + 1, (g2.0, g1.1));
                        seq.remove(i);
                        changed = true;
                        break 'tri;
                    } else if g2.0 == g1.1 && g2.1 != g1.0 {
                        // (t1, c1), (c1, c2), (t1, c1) -> (t1, c2), (c1, c2)
                        seq.remove(k);
                        seq[j] = (g1.0, g2.1);
                        seq.insert(j + 1, g2);
                        seq.remove(i);
                        changed = true;
                        break 'tri;
                    }
                    break;
                }
                if !cnots_commute(g1, seq[k]) {
                    break;
                }
            }
        }
        if !changed {
            break;
        }
    }
    seq
}

/// Push gates earlier via exact commutation to greedily reduce quantum CNOT-depth (0 gate overhead!)
pub fn cnot_depth_compact(cnots: &[(u8, u8)], n_wires: usize) -> Vec<(u8, u8)> {
    // Topological list-scheduling: build DAG of non-commuting CNOT dependencies,
    // schedule earliest available layer maximizing parallel disjoint pairs!
    let k = cnots.len();
    if k <= 1 {
        return cnots.to_vec();
    }
    let mut preds: Vec<Vec<usize>> = vec![Vec::new(); k];
    let mut succs: Vec<Vec<usize>> = vec![Vec::new(); k];
    let mut indeg = vec![0usize; k];

    for i in 0..k {
        for j in (i + 1)..k {
            if !cnots_commute(cnots[i], cnots[j]) {
                succs[i].push(j);
                preds[j].push(i);
                indeg[j] += 1;
            }
        }
    }
    // Compute critical-path height from each node to sink
    let mut height = vec![1usize; k];
    for i in (0..k).rev() {
        let mut h = 1;
        for &j in &succs[i] {
            h = h.max(1 + height[j]);
        }
        height[i] = h;
    }

    let mut ready: Vec<usize> = (0..k).filter(|&i| indeg[i] == 0).collect();
    let mut out = Vec::with_capacity(k);
    let mut placed = vec![false; k];

    while out.len() < k {
        // Sort ready gates by descending critical-path height
        ready.sort_unstable_by(|&a, &b| height[b].cmp(&height[a]));
        let mut busy = vec![false; n_wires];
        let mut next_ready = Vec::new();
        let mut chosen_this_layer = Vec::new();

        for &idx in &ready {
            let (t, c) = (cnots[idx].0 as usize, cnots[idx].1 as usize);
            if !busy[t] && !busy[c] {
                busy[t] = true;
                busy[c] = true;
                chosen_this_layer.push(idx);
            } else {
                next_ready.push(idx);
            }
        }
        if chosen_this_layer.is_empty() {
            // Shouldn't happen since ready is non-empty, fallback take first
            let idx = next_ready.remove(0);
            chosen_this_layer.push(idx);
        }
        for idx in chosen_this_layer {
            placed[idx] = true;
            out.push(cnots[idx]);
            for &nx in &succs[idx] {
                indeg[nx] -= 1;
                if indeg[nx] == 0 && !placed[nx] {
                    next_ready.push(nx);
                }
            }
        }
        ready = next_ready;
    }
    out
}

/// Exact Bidirectional MITM / BFS for tiny CNOT submatrices (r <= 10 for k<=4, r <= 8 for k<=5)
/// Very fast exact resynthesis for small windows (w = 5..8 -> <= 5 gates)!
fn exact_small_cnot_resynth(w_mat: &Matrix, max_k: usize) -> Option<Vec<(u8, u8)>> {
    let r = w_mat.rows;
    if r > 10 || max_k > 5 || (max_k == 5 && r > 8) {
        return None;
    }
    // Encode r x r matrix as Vec<u16> (each row is u16 bitmask)
    let id: Vec<u16> = (0..r).map(|i| 1u16 << i).collect();
    let goal: Vec<u16> = (0..r).map(|i| w_mat.data[i].0 as u16).collect();
    if id == goal {
        return Some(Vec::new());
    }
    if max_k == 0 {
        return None;
    }

    let fwd_d = (max_k / 2).min(2);
    let bwd_d = max_k - fwd_d;

    // Forward BFS up to depth fwd_d from I (cap at 50,000 states for speed)
    let mut fwd_map: HashMap<Vec<u16>, Vec<(u8, u8)>> = HashMap::new();
    fwd_map.insert(id.clone(), Vec::new());
    let mut frontier: Vec<(Vec<u16>, Vec<(u8, u8)>)> = vec![(id, Vec::new())];

    for _ in 0..fwd_d {
        let mut next_f = Vec::new();
        for (st, path) in frontier {
            for t in 0..r {
                for c in 0..r {
                    if t == c {
                        continue;
                    }
                    let mut nst = st.clone();
                    nst[t] ^= nst[c];
                    if nst == goal {
                        let mut p = path.clone();
                        p.push((t as u8, c as u8));
                        return Some(p);
                    }
                    if fwd_map.len() < 50_000 && !fwd_map.contains_key(&nst) {
                        let mut p = path.clone();
                        p.push((t as u8, c as u8));
                        fwd_map.insert(nst.clone(), p.clone());
                        next_f.push((nst, p));
                    }
                }
            }
        }
        frontier = next_f;
    }

    // Backward BFS from `goal` up to depth bwd_d (undoing CNOTs from the end: row[t] ^= row[c])
    let mut bwd_visited: HashMap<Vec<u16>, ()> = HashMap::new();
    bwd_visited.insert(goal.clone(), ());
    let mut bfront: Vec<(Vec<u16>, Vec<(u8, u8)>)> = vec![(goal, Vec::new())];

    for step_b in 0..bwd_d {
        let mut next_b = Vec::new();
        for (st, bpath) in bfront {
            for t in 0..r {
                for c in 0..r {
                    if t == c {
                        continue;
                    }
                    let mut nst = st.clone();
                    nst[t] ^= nst[c];
                    if let Some(fpath) = fwd_map.get(&nst) {
                        let mut full = fpath.clone();
                        full.push((t as u8, c as u8));
                        for &g in bpath.iter().rev() {
                            full.push(g);
                        }
                        return Some(full);
                    }
                    if step_b + 1 < bwd_d && bwd_visited.len() < 60_000 && !bwd_visited.contains_key(&nst) {
                        bwd_visited.insert(nst.clone(), ());
                        let mut p = bpath.clone();
                        p.push((t as u8, c as u8));
                        next_b.push((nst, p));
                    }
                }
            }
        }
        bfront = next_b;
    }
    None
}

/// Randomly swaps adjacent commuting CNOT pairs to diversify window boundaries (0 semantic change!).
fn random_commute_perturb(cnots: &mut [(u8, u8)], passes: usize, rng: &mut Rng) {
    let len = cnots.len();
    if len < 2 {
        return;
    }
    for _ in 0..passes {
        for i in 0..(len - 1) {
            if cnots_commute(cnots[i], cnots[i + 1]) && rng.usize_range(2) == 0 {
                cnots.swap(i, i + 1);
            }
        }
    }
}

/// Returns indices of gates lying on the longest quantum CNOT-depth critical path(s).
fn critical_qdepth_gates(cnots: &[(u8, u8)], n_wires: usize) -> Vec<usize> {
    let k = cnots.len();
    if k == 0 {
        return Vec::new();
    }
    let mut wire_d = vec![0usize; n_wires];
    let mut g_d = vec![0usize; k];
    let mut max_d = 0usize;
    for (i, &(t, c)) in cnots.iter().enumerate() {
        let d = 1 + wire_d[t as usize].max(wire_d[c as usize]);
        wire_d[t as usize] = d;
        wire_d[c as usize] = d;
        g_d[i] = d;
        if d > max_d {
            max_d = d;
        }
    }
    let mut wire_rem = vec![0usize; n_wires];
    let mut crit = Vec::new();
    for i in (0..k).rev() {
        let (t, c) = (cnots[i].0 as usize, cnots[i].1 as usize);
        let rem = 1 + wire_rem[t].max(wire_rem[c]);
        wire_rem[t] = rem;
        wire_rem[c] = rem;
        if g_d[i] + rem - 1 == max_d {
            crit.push(i);
        }
    }
    crit
}

/// Pulls gates touching a subset of qubits together via exact commutation clustering,
/// then extracts a contiguous window [a..b] of length w, projects to its active r x r submatrix W,
/// and re-synthesizes W in <= w (or < w) CNOTs!
fn sxor_window_lns_once(
    circ: &SxorCircuit,
    target: &Matrix,
    allow_perm: bool,
    obj: SxorObjective,
    min_w: usize,
    max_w: usize,
    allow_plateau: bool,
    rng: &mut Rng,
) -> Option<SxorCircuit> {
    let n = circ.n_wires;
    let mut seq = circ.cnots.clone();
    let len = seq.len();
    if len <= 4 {
        return None;
    }

    // Optional commutation clustering around a pivot gate (critical-path biased for MinQdepth)!
    let w = (min_w + rng.usize_range(max_w.saturating_sub(min_w) + 1)).min(len);
    let mut a = if obj == SxorObjective::MinQdepth && rng.usize_range(10) < 7 {
        let crit = critical_qdepth_gates(&seq, n);
        if !crit.is_empty() {
            let piv = crit[rng.usize_range(crit.len())];
            piv.saturating_sub(w / 2).min(len - w)
        } else {
            rng.usize_range(len - w + 1)
        }
    } else {
        rng.usize_range(len - w + 1)
    };
    let mut b = (a + w).min(len);

    // With 65% chance, BIDIRECTIONALLY bubble non-active commuting gates both LEFT and RIGHT
    // out of an expanded span [a..b_span] to pack min_w..max_w gates onto only 6..12 active qubits!
    if rng.usize_range(3) != 0 && len > w + 2 {
        let mut active = vec![false; n];
        let mut active_cnt = 0usize;
        let max_q = (6 + rng.usize_range(7)).min(n);
        let span_end = (a + (w * 3) / 2).min(len);
        for idx in a..span_end {
            let (t, c) = (seq[idx].0 as usize, seq[idx].1 as usize);
            if !active[t] && active_cnt < max_q {
                active[t] = true;
                active_cnt += 1;
            }
            if !active[c] && active_cnt < max_q {
                active[c] = true;
                active_cnt += 1;
            }
        }
        // Pass 1: bubble non-active gates LEFT out of [a..span_end]
        let mut left_end = a;
        for idx in a..span_end {
            let (t, c) = (seq[idx].0 as usize, seq[idx].1 as usize);
            if !active[t] && !active[c] {
                let mut cur = idx;
                while cur > left_end && cnots_commute(seq[cur - 1], seq[cur]) {
                    seq.swap(cur - 1, cur);
                    cur -= 1;
                }
                if cur == left_end {
                    left_end += 1;
                }
            }
        }
        // Pass 2: bubble remaining non-active gates RIGHT out of [left_end..span_end]
        let mut right_start = span_end;
        for idx in (left_end..span_end).rev() {
            let (t, c) = (seq[idx].0 as usize, seq[idx].1 as usize);
            if !active[t] && !active[c] {
                let mut cur = idx;
                while cur + 1 < right_start && cnots_commute(seq[cur], seq[cur + 1]) {
                    seq.swap(cur, cur + 1);
                    cur += 1;
                }
                if cur + 1 == right_start {
                    right_start -= 1;
                }
            }
        }
        a = left_end;
        b = right_start.min(a + w);
        if b <= a + 3 {
            return None;
        }
    }
    let is_tail = (b == len) && allow_perm;
    let win = &seq[a..b];
    let win_len = win.len();
    if win_len < 4 {
        return None;
    }

    // Identify active qubits touched in `win`
    let mut active_qubits: Vec<u8> = Vec::new();
    let mut q_to_local = vec![u8::MAX; n];
    for &(t, c) in win {
        if q_to_local[t as usize] == u8::MAX {
            q_to_local[t as usize] = active_qubits.len() as u8;
            active_qubits.push(t);
        }
        if q_to_local[c as usize] == u8::MAX {
            q_to_local[c as usize] = active_qubits.len() as u8;
            active_qubits.push(c);
        }
    }
    let r = active_qubits.len();
    if r > 32 {
        return None;
    }

    // Compute exact r x r matrix W of the window
    let mut w_rows: Vec<BitVec> = (0..r).map(BitVec::unit).collect();
    for &(t, c) in win {
        let lt = q_to_local[t as usize] as usize;
        let lc = q_to_local[c as usize] as usize;
        w_rows[lt] = w_rows[lt].xor(w_rows[lc]);
    }
    let w_mat = Matrix { rows: r, cols: r, data: w_rows };
    let w_inv = w_mat.invert().ok()?;

    // Try fast exact MITM if win_len <= 8 and r <= 10 (up to k=5 for r<=8, k=4 for r<=10)!
    let mut best_rep: Option<Vec<(u8, u8)>> = None;
    if !is_tail && r <= 10 && win_len <= 8 {
        let mitm_k = if r <= 8 { (win_len - 1).min(5) } else { (win_len - 1).min(4) };
        if let Some(mitm) = exact_small_cnot_resynth(&w_mat, mitm_k) {
            best_rep = Some(mitm);
        }
    }

    // Otherwise run randomized XZLBZ / depth-oriented across all 4 dual forms of W!
    if best_rep.is_none() {
        let w_t = w_mat.transpose();
        let w_it = w_inv.transpose();
        // forms_inv: for xzlbz_reduce_to_perm (which reduces A -> A^-1)
        let forms_inv = [&w_inv, &w_mat, &w_it, &w_t];
        // forms_dir: for depth_oriented_cnot_construct (which reduces M directly -> P*M)
        let forms_dir = [&w_mat, &w_inv, &w_t, &w_it];
        let cap = if allow_plateau { win_len } else { win_len - 1 };

        // Note: For non-tail interior windows, we MUST preserve exact wire order (allow_perm = false)!
        // For tail windows (b == len) with global allow_perm, we can relax to allow_perm = true!
        let local_allow_perm = is_tail && allow_perm;

        for attempt in 0..8 {
            let fi = attempt % 4;
            let raw_opt = match obj {
                SxorObjective::MinCnot => {
                    xzlbz_reduce_to_perm(forms_inv[fi], local_allow_perm, attempt < 4, 1 + (attempt % 4), Some(cap), rng)
                }
                SxorObjective::MinQdepth => {
                    if attempt % 2 == 0 {
                        depth_oriented_cnot_construct(forms_dir[fi], local_allow_perm, None, None, rng)
                    } else {
                        xzlbz_reduce_to_perm(forms_inv[fi], local_allow_perm, true, 2, Some(cap + 4), rng)
                    }
                }
            };
            if let Some(raw) = raw_opt {
                let mapped = match fi {
                    0 => raw,
                    1 => raw.from_inverse_circuit(),
                    2 => raw.from_transpose_circuit(),
                    _ => raw.from_inv_transpose_circuit(),
                };
                if mapped.verify(&w_mat, local_allow_perm).is_ok() {
                    let peep = cnot_peephole(&mapped.cnots);
                    if obj == SxorObjective::MinCnot {
                        if peep.len() <= cap {
                            if best_rep.as_ref().map_or(true, |prev| peep.len() < prev.len()) {
                                best_rep = Some(peep);
                            }
                        }
                    } else {
                        if best_rep.as_ref().map_or(true, |prev| peep.len() < prev.len()) {
                            best_rep = Some(peep);
                        }
                    }
                }
            }
        }
    }

    let rep_local = best_rep?;
    // Map local active qubit indices back to global qubit indices
    let rep_global: Vec<(u8, u8)> = rep_local
        .into_iter()
        .map(|(lt, lc)| (active_qubits[lt as usize], active_qubits[lc as usize]))
        .collect();

    let mut new_seq = Vec::with_capacity(seq.len() - win_len + rep_global.len());
    new_seq.extend_from_slice(&seq[..a]);
    new_seq.extend_from_slice(&rep_global);
    new_seq.extend_from_slice(&seq[b..]);
    let new_seq = cnot_peephole(&new_seq);
    let new_seq = if obj == SxorObjective::MinQdepth {
        cnot_depth_compact(&new_seq, n)
    } else {
        new_seq
    };

    let cand = SxorCircuit {
        n_wires: n,
        cnots: new_seq,
        perm: circ.perm.clone(),
    };
    if let Ok((new_qd, new_perm)) = cand.verify(target, allow_perm) {
        let mut c = cand;
        c.perm = new_perm;
        let old_len = circ.cnots.len();
        let old_qd = circ.qdepth();
        let accept = match obj {
            SxorObjective::MinCnot => {
                c.cnots.len() < old_len
                    || (c.cnots.len() == old_len && new_qd < old_qd)
                    || (allow_plateau && c.cnots.len() == old_len)
            }
            SxorObjective::MinQdepth => {
                (new_qd < old_qd && c.cnots.len() <= old_len + 4)
                    || (new_qd == old_qd && c.cnots.len() < old_len)
                    || (allow_plateau && new_qd == old_qd && c.cnots.len() <= old_len + 2)
            }
        };
        if accept {
            return Some(c);
        }
    }
    None
}

/// Engine 2: 24-Thread CNOT Peephole + Commutation-Clustering Window LNS + 4-Way Duality Cycling!
pub fn parallel_lns_sxor(
    seed_circ: &SxorCircuit,
    target: &Matrix,
    allow_perm: bool,
    obj: SxorObjective,
    min_w: usize,
    max_w: usize,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> (SxorCircuit, usize) {
    let minv = target.invert().expect("invertible matrix required");
    let mt = target.transpose();
    let minvt = minv.transpose();

    // Peephole & depth-compact initial seed
    let mut init = seed_circ.clone();
    init.cnots = cnot_peephole(&init.cnots);
    if obj == SxorObjective::MinQdepth {
        init.cnots = cnot_depth_compact(&init.cnots, init.n_wires);
    }
    let (init_qd, init_perm) = init.verify(target, allow_perm).expect("invalid seed s-XOR circuit");
    init.perm = init_perm;

    let init_metric = match obj {
        SxorObjective::MinCnot => init.cnots.len(),
        SxorObjective::MinQdepth => init_qd,
    };
    let best_metric = AtomicUsize::new(init_metric);
    let improvements = AtomicUsize::new(0);
    let global_best: Mutex<SxorCircuit> = Mutex::new(init);

    let start = Instant::now();
    let budget = Duration::from_secs(seconds);

    std::thread::scope(|s| {
        for tid in 0..threads {
            let t_ref = target;
            let minv_ref = &minv;
            let mt_ref = &mt;
            let minvt_ref = &minvt;
            let bm_ref = &best_metric;
            let gb_ref = &global_best;
            let imp_ref = &improvements;

            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 29).wrapping_mul(0x94D049BB133111EB)));
                let mut local = gb_ref.lock().unwrap().clone();
                // form: 0=M, 1=M^-1, 2=M^T, 3=M^-T
                let mut form: usize = 0;
                let mut stale = 0usize;

                while start.elapsed() < budget {
                    let gbest_m = bm_ref.load(Ordering::Relaxed);
                    let loc_m = match obj {
                        SxorObjective::MinCnot => local.cnots.len(),
                        SxorObjective::MinQdepth => local.qdepth(),
                    };
                    if loc_m > gbest_m + 2 || stale > 500 {
                        local = gb_ref.lock().unwrap().clone();
                        form = 0;
                        stale = 0;
                    }

                    // Random adjacent commuting-pair shuffle every 40 stale steps to expose fresh windows!
                    if stale > 0 && stale % 40 == 0 {
                        random_commute_perturb(&mut local.cnots, 3, &mut rng);
                    }

                    // 4-Way Duality Cycling! Every 80 stale steps, cycle M -> M^-1 / M^T / M^-T!
                    if stale > 0 && stale % 80 == 0 {
                        // First bring back to M
                        let in_m = match form {
                            0 => local.clone(),
                            1 => local.from_inverse_circuit(),
                            2 => local.from_transpose_circuit(),
                            _ => local.from_inv_transpose_circuit(),
                        };
                        let next_form = (form + 1 + rng.usize_range(3)) % 4;
                        let transformed = match next_form {
                            0 => in_m,
                            1 => in_m.from_inverse_circuit(),
                            2 => in_m.from_transpose_circuit(),
                            _ => in_m.from_inv_transpose_circuit(),
                        };
                        let next_t = match next_form {
                            0 => t_ref,
                            1 => minv_ref,
                            2 => mt_ref,
                            _ => minvt_ref,
                        };
                        if let Ok((_, np)) = transformed.verify(next_t, allow_perm) {
                            local = transformed;
                            local.perm = np;
                            form = next_form;
                        }
                    }

                    let cur_t = match form {
                        0 => t_ref,
                        1 => minv_ref,
                        2 => mt_ref,
                        _ => minvt_ref,
                    };
                    let allow_plateau = (stale % 2 == 0) || (tid % 3 == 0);
                    let eff_max_w = if stale > 180 { max_w } else { (min_w + max_w) / 2 };

                    if let Some(cand) = sxor_window_lns_once(
                        &local,
                        cur_t,
                        allow_perm,
                        obj,
                        min_w,
                        eff_max_w,
                        allow_plateau,
                        &mut rng,
                    ) {
                        let old_len = local.cnots.len();
                        let old_qd = local.qdepth();
                        let new_len = cand.cnots.len();
                        let new_qd = cand.qdepth();
                        local = cand;

                        let strict_imp = match obj {
                            SxorObjective::MinCnot => new_len < old_len || (new_len == old_len && new_qd < old_qd),
                            SxorObjective::MinQdepth => new_qd < old_qd || (new_qd == old_qd && new_len < old_len),
                        };

                        if strict_imp {
                            stale = 0;
                            let in_m = match form {
                                0 => local.clone(),
                                1 => local.from_inverse_circuit(),
                                2 => local.from_transpose_circuit(),
                                _ => local.from_inv_transpose_circuit(),
                            };
                            if let Ok((qd_m, p_m)) = in_m.verify(t_ref, allow_perm) {
                                let mut c_m = in_m;
                                c_m.perm = p_m;
                                let mut guard = gb_ref.lock().unwrap();
                                let better = match obj {
                                    SxorObjective::MinCnot => {
                                        c_m.cnots.len() < guard.cnots.len()
                                            || (c_m.cnots.len() == guard.cnots.len() && qd_m < guard.qdepth())
                                    }
                                    SxorObjective::MinQdepth => {
                                        qd_m < guard.qdepth()
                                            || (qd_m == guard.qdepth() && c_m.cnots.len() < guard.cnots.len())
                                    }
                                };
                                if better {
                                    let pm = match obj {
                                        SxorObjective::MinCnot => c_m.cnots.len(),
                                        SxorObjective::MinQdepth => qd_m,
                                    };
                                    bm_ref.store(pm, Ordering::Relaxed);
                                    *guard = c_m;
                                    imp_ref.fetch_add(1, Ordering::Relaxed);
                                }
                            }
                        } else {
                            stale += 1;
                        }
                    } else {
                        stale += 1;
                    }
                }
            });
        }
    });

    (global_best.into_inner().unwrap(), improvements.load(Ordering::Relaxed))
}
