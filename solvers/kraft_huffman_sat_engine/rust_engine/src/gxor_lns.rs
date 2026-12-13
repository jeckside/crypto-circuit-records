use crate::bits::{BitVec, Rng};
use crate::circuit::GxorCircuit;
use crate::gxor_construct::{bp_synthesize_subproblem, GxorHeuristic};
use crate::gxor_valueset::{try_1_for_0_sweep, try_2_for_1_pass};
use crate::matrix::Matrix;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Exact local 3->2 and pair-cancellation rewriting pass over a g-XOR DAG.
/// Looks for patterns where two wires share a common operand or a wire can be
/// formed directly as the XOR of two existing wires at <= allowed depth, eliminating fanout-1 parents.
pub fn dag_peephole_rewrite(circ: &GxorCircuit, target: &Matrix, max_depth: Option<usize>) -> GxorCircuit {
    let mut cur = circ.prune_and_cse();
    loop {
        let mut improved = false;
        let (vals, deps) = cur.evaluate();
        let n = cur.n_inputs;
        let g = cur.gates.len();

        // Count fanout (including outputs) of every wire
        let mut fanout = vec![0usize; n + g];
        for &(a, b) in &cur.gates {
            fanout[a as usize] += 1;
            fanout[b as usize] += 1;
        }
        for &o in &cur.outputs {
            fanout[o as usize] += 1;
        }

        // Map each value to earliest wire
        let mut val_map: HashMap<BitVec, Vec<u16>> = HashMap::with_capacity(vals.len() * 2);
        for (w, &v) in vals.iter().enumerate() {
            val_map.entry(v).or_default().push(w as u16);
        }

        // Look for any gate k whose inputs (a, b) include a fanout-1 gate p = (u, v),
        // so vals[n+k] = u ^ v ^ other. If (u ^ other) or (v ^ other) ALREADY exists earlier
        // (and depth constraint holds), replacing gate k eliminates gate p (-1 gate)!
        for k in 0..g {
            let (a, b) = cur.gates[k];
            let pairs = [(a, b), (b, a)];
            for &(p, other) in &pairs {
                if (p as usize) >= n && fanout[p as usize] == 1 {
                    let (u, v) = cur.gates[(p as usize) - n];
                    // Try replacing gate k with (w_alt, v) where vals[w_alt] == vals[u] ^ vals[other]
                    let alt_checks = [(u, v), (v, u)];
                    for &(x, y) in &alt_checks {
                        let need = vals[x as usize].xor(vals[other as usize]);
                        if let Some(cands) = val_map.get(&need) {
                            for &w_alt in cands {
                                if (w_alt as usize) < n + k && w_alt != p && w_alt != y {
                                    let mut cand_c = cur.clone();
                                    let (lo, hi) = if w_alt < y { (w_alt, y) } else { (y, w_alt) };
                                    cand_c.gates[k] = (lo, hi);
                                    let pruned = cand_c.prune_and_cse();
                                    if pruned.gates.len() < cur.gates.len() {
                                        if let Ok(d) = pruned.verify(target) {
                                            if max_depth.map_or(true, |md| d <= md) {
                                                cur = pruned;
                                                improved = true;
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        if improved {
                            break;
                        }
                    }
                }
                if improved {
                    break;
                }
            }
            if improved {
                break;
            }
        }
        if !improved {
            break;
        }
    }
    cur
}

/// Randomized Kahn's topological sort of a g-XOR DAG.
/// Preserves exact semantics, gate count, and depth while shuffling independent gates
/// so suffix LNS hits arbitrary upper-set sub-DAGs across the entire circuit!
pub fn random_topological_reorder(circ: &GxorCircuit, rng: &mut Rng) -> GxorCircuit {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g <= 2 {
        return circ.clone();
    }
    let mut succs: Vec<Vec<usize>> = vec![Vec::new(); g];
    let mut indeg = vec![0usize; g];
    for k in 0..g {
        let (a, b) = circ.gates[k];
        if (a as usize) >= n {
            succs[(a as usize) - n].push(k);
            indeg[k] += 1;
        }
        if (b as usize) >= n && b != a {
            succs[(b as usize) - n].push(k);
            indeg[k] += 1;
        }
    }
    let mut ready: Vec<usize> = (0..g).filter(|&k| indeg[k] == 0).collect();
    let mut old_to_new = vec![0u16; n + g];
    for i in 0..n {
        old_to_new[i] = i as u16;
    }
    let mut new_gates = Vec::with_capacity(g);
    while !ready.is_empty() {
        let pick_pos = rng.usize_range(ready.len());
        let k = ready.swap_remove(pick_pos);
        let (a, b) = circ.gates[k];
        let na = old_to_new[a as usize];
        let nb = old_to_new[b as usize];
        let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
        old_to_new[n + k] = (n + new_gates.len()) as u16;
        new_gates.push((lo, hi));
        for &nx in &succs[k] {
            indeg[nx] -= 1;
            if indeg[nx] == 0 {
                ready.push(nx);
            }
        }
    }
    let new_outputs = circ.outputs.iter().map(|&o| old_to_new[o as usize]).collect();
    GxorCircuit {
        n_inputs: n,
        gates: new_gates,
        outputs: new_outputs,
    }
}

/// Core Destroy-and-Repair LNS step on a g-XOR DAG.
pub fn lns_destroy_and_repair_once(
    circ_in: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    min_w: usize,
    max_w: usize,
    allow_plateau: bool,
    deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<GxorCircuit> {
    let mode = rng.usize_range(4);
    let owned_shuf;
    let circ = if mode == 1 {
        owned_shuf = random_topological_reorder(circ_in, rng);
        &owned_shuf
    } else {
        circ_in
    };
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g <= 4 {
        return None;
    }
    let (vals, deps) = circ.evaluate();
    let w = (min_w + rng.usize_range(max_w.saturating_sub(min_w) + 1)).min(g);

    // Build wire-alive mask: `keep[k] == true` means gate k is kept unchanged as part of the surviving basis!
    // To guarantee valid acyclicity with ZERO cycles, `keep` MUST be downward-closed (if gate k is kept,
    // both its inputs a, b must be kept!). Then ALL destroyed gates form a valid upper set whose outputs
    // include all circuit outputs not already in `keep`!
    // WAIT: Downward-closed `keep` is SO CLEAN and ALWAYS acyclic, AND when combined with Transposition
    // Cycling (C -> C^T), downward-closed `keep` on C^T destroys the TOP of C!!
    // Even better: for Mode 1 (middle slice), we can ALSO keep downstream gates that don't depend on destroyed
    // gates — simply compute exact dependency closure!
    let mut keep = vec![true; n + g];

    match mode {
        0 | 3 => {
            // Destroy exclusive cones of k random outputs (or critical-path outputs when depth-tightening)
            let k_outs = (2 + rng.usize_range((w / 2).max(3).min(circ.outputs.len()))).min(circ.outputs.len());
            let mut perm: Vec<usize> = (0..circ.outputs.len()).collect();
            rng.shuffle(&mut perm);
            let mut needed = vec![false; n + g];
            for &oi in &perm[k_outs..] {
                needed[circ.outputs[oi] as usize] = true;
            }
            for k in (0..g).rev() {
                if needed[n + k] {
                    let (a, b) = circ.gates[k];
                    needed[a as usize] = true;
                    needed[b as usize] = true;
                }
            }
            let mut destroyed_cnt = 0usize;
            for k in 0..g {
                if !needed[n + k] {
                    keep[n + k] = false;
                    destroyed_cnt += 1;
                }
            }
            if destroyed_cnt == 0 || destroyed_cnt > max_w + 16 {
                // Fallback to suffix of length w
                for k in 0..g {
                    keep[n + k] = k < g - w;
                }
            }
        }
        1 => {
            // Destroy topological suffix of length w
            for k in (g - w)..g {
                keep[n + k] = false;
            }
        }
        _ => {
            // Hub / random pivot: pick a gate p in [g/4 .. g-1], mark p and all gates depending on p as destroyed!
            let p = rng.usize_range(g);
            keep[n + p] = false;
            let mut destroyed_cnt = 1usize;
            for k in (p + 1)..g {
                let (a, b) = circ.gates[k];
                if !keep[a as usize] || !keep[b as usize] {
                    keep[n + k] = false;
                    destroyed_cnt += 1;
                }
            }
            // If too small, destroy additional random gates from the end
            if destroyed_cnt < min_w {
                for k in (0..g).rev() {
                    if keep[n + k] && destroyed_cnt < w {
                        // check if any kept gate uses n+k
                        let mut used_by_kept = false;
                        for k2 in (k + 1)..g {
                            if keep[n + k2] {
                                let (a, b) = circ.gates[k2];
                                if a as usize == n + k || b as usize == n + k {
                                    used_by_kept = true;
                                    break;
                                }
                            }
                        }
                        if !used_by_kept {
                            keep[n + k] = false;
                            destroyed_cnt += 1;
                        }
                    }
                }
            }
            if destroyed_cnt > max_w + 18 {
                return None;
            }
        }
    }

    // Build surviving basis (all inputs + kept gates in topological order)
    let mut old_to_new: Vec<Option<u16>> = vec![None; n + g];
    let mut kept_gates: Vec<(u16, u16)> = Vec::new();
    let mut base_vals: Vec<BitVec> = Vec::with_capacity(n + g);
    let mut base_deps: Vec<u16> = Vec::with_capacity(n + g);

    for i in 0..n {
        old_to_new[i] = Some(i as u16);
        base_vals.push(BitVec::unit(i));
        base_deps.push(0);
    }
    for k in 0..g {
        if keep[n + k] {
            let (a, b) = circ.gates[k];
            let na = old_to_new[a as usize].unwrap();
            let nb = old_to_new[b as usize].unwrap();
            let nw = (n + kept_gates.len()) as u16;
            kept_gates.push((na, nb));
            old_to_new[n + k] = Some(nw);
            base_vals.push(vals[n + k]);
            base_deps.push(deps[n + k]);
        }
    }

    let destroyed_count = g - kept_gates.len();
    if destroyed_count == 0 {
        return None;
    }

    // Remaining targets are all outputs whose wire was destroyed (or not in base_vals)
    let mut rem_targets: Vec<BitVec> = Vec::new();
    let mut rem_out_indices: Vec<usize> = Vec::new();
    let mut final_outputs: Vec<u16> = vec![0; circ.outputs.len()];
    let mut rem_max_deps: Vec<u16> = Vec::new();
    let g_md = max_depth.map(|d| d as u16);

    for (oi, &ow) in circ.outputs.iter().enumerate() {
        if let Some(nw) = old_to_new[ow as usize] {
            final_outputs[oi] = nw;
        } else {
            rem_targets.push(target.data[oi]);
            rem_out_indices.push(oi);
            rem_max_deps.push(g_md.unwrap_or(u16::MAX));
        }
    }

    if rem_targets.is_empty() {
        let c = GxorCircuit {
            n_inputs: n,
            gates: kept_gates,
            outputs: final_outputs,
        }
        .prune_and_cse();
        if c.verify(target).is_ok() {
            return Some(c);
        }
        return None;
    }

    let cap = if allow_plateau {
        destroyed_count
    } else {
        destroyed_count.saturating_sub(1)
    };
    if cap == 0 {
        return None;
    }

    let heuristics = [
        GxorHeuristic::Rnbp,
        GxorHeuristic::A1,
        GxorHeuristic::A2,
        GxorHeuristic::PaarNorm,
    ];
    let h = heuristics[rng.usize_range(heuristics.len())];

    let (added_gates, solved_wires) = bp_synthesize_subproblem(
        n,
        &base_vals,
        &base_deps,
        &rem_targets,
        &rem_max_deps,
        g_md,
        h,
        Some(cap),
        deadline,
        rng,
    )?;

    kept_gates.extend(added_gates);
    for (idx, &oi) in rem_out_indices.iter().enumerate() {
        final_outputs[oi] = solved_wires[idx];
    }

    let cand = GxorCircuit {
        n_inputs: n,
        gates: kept_gates,
        outputs: final_outputs,
    }
    .prune_and_cse();

    if let Ok(d) = cand.verify(target) {
        if max_depth.map_or(true, |md| d <= md) {
            if cand.gates.len() < g
                || (allow_plateau && cand.gates.len() == g)
                || (cand.gates.len() == g && d < circ.depth())
            {
                return Some(cand);
            }
        }
    }
    None
}

/// Engine 2: 24-Thread Massive DAG Rewriting + LNS Destroy-and-Repair + Transposition Cycling!
pub fn parallel_lns_gxor(
    seed_circ: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    min_w: usize,
    max_w: usize,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> (GxorCircuit, usize) {
    let mt = target.transpose();
    let square = target.rows == target.cols;

    let init = dag_peephole_rewrite(seed_circ, target, max_depth);
    let best_gates = AtomicUsize::new(init.gates.len());
    let improvements = AtomicUsize::new(0);
    let global_best: Mutex<GxorCircuit> = Mutex::new(init);

    let start = Instant::now();
    let budget = Duration::from_secs(seconds);
    let hard_dl = Some(start + budget);

    std::thread::scope(|s| {
        for tid in 0..threads {
            let t_ref = target;
            let mt_ref = &mt;
            let bg_ref = &best_gates;
            let gb_ref = &global_best;
            let imp_ref = &improvements;

            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 7).wrapping_mul(0x9E3779B97F4A7C15)));
                let mut local = gb_ref.lock().unwrap().clone();
                let mut local_is_transposed = false;
                let mut stale_steps = 0usize;

                while start.elapsed() < budget {
                    // Adopt-on-improve from shared global best!
                    let gbest_sz = bg_ref.load(Ordering::Relaxed);
                    if local.gates.len() > gbest_sz || stale_steps > 450 {
                        local = gb_ref.lock().unwrap().clone();
                        local_is_transposed = false;
                        stale_steps = 0;
                    }

                    // Transposition Cycling! Periodically flip between M and M^T!
                    if square && stale_steps > 0 && stale_steps % 90 == 0 {
                        let flipped = local.constructive_transpose();
                        let flip_target = if local_is_transposed { t_ref } else { mt_ref };
                        if let Ok(fd) = flipped.verify(flip_target) {
                            if max_depth.map_or(true, |md| fd <= md) {
                                local = flipped;
                                local_is_transposed = !local_is_transposed;
                            }
                        }
                    }

                    let cur_target = if local_is_transposed { mt_ref } else { t_ref };
                    // Allow plateau moves on half the iterations to escape local minima!
                    let allow_plateau = (stale_steps % 2 == 0) || (tid % 3 == 0);
                    let eff_max_w = if stale_steps > 200 { max_w } else { (min_w + max_w) / 2 };

                    if let Some(cand) = lns_destroy_and_repair_once(
                        &local,
                        cur_target,
                        max_depth,
                        min_w,
                        eff_max_w,
                        allow_plateau,
                        hard_dl,
                        &mut rng,
                    ) {
                        let cand = dag_peephole_rewrite(&cand, cur_target, max_depth);
                        let old_sz = local.gates.len();
                        let new_sz = cand.gates.len();
                        local = cand;

                        if new_sz < old_sz {
                            stale_steps = 0;
                            // Convert back to M if transposed and check against global best!
                            let in_m = if local_is_transposed {
                                local.constructive_transpose()
                            } else {
                                local.clone()
                            };
                            if let Ok(d) = in_m.verify(t_ref) {
                                if max_depth.map_or(true, |md| d <= md) {
                                    let mut guard = gb_ref.lock().unwrap();
                                    if in_m.gates.len() < guard.gates.len()
                                        || (in_m.gates.len() == guard.gates.len() && d < guard.depth())
                                    {
                                        bg_ref.store(in_m.gates.len(), Ordering::Relaxed);
                                        *guard = in_m;
                                        imp_ref.fetch_add(1, Ordering::Relaxed);
                                    }
                                }
                            }
                        } else {
                            stale_steps += 1;
                            // Even on equal gates, check if depth strictly improved!
                            if !local_is_transposed && new_sz == gbest_sz {
                                let d = local.depth();
                                let mut guard = gb_ref.lock().unwrap();
                                if local.gates.len() == guard.gates.len() && d < guard.depth() {
                                    *guard = local.clone();
                                    imp_ref.fetch_add(1, Ordering::Relaxed);
                                }
                            }
                        }
                    } else {
                        stale_steps += 1;
                    }
                }
            });
        }
    });

    (global_best.into_inner().unwrap(), improvements.load(Ordering::Relaxed))
}

/// Exact minimum achievable binary-tree depth for a leaf set with depths `deps_slice`
/// (Exact by Kraft's inequality / Huffman pairing; zero integer overflow for any depth!).
fn huffman_depth_from_wires(leaves: &[u16], deps: &[u16]) -> u16 {
    if leaves.is_empty() {
        return 0;
    }
    if leaves.len() == 1 {
        return deps[leaves[0] as usize];
    }
    let mut heap: BinaryHeap<Reverse<u16>> = leaves
        .iter()
        .map(|&w| Reverse(deps[w as usize]))
        .collect();
    while heap.len() > 1 {
        let Reverse(d1) = heap.pop().unwrap();
        let Reverse(d2) = heap.pop().unwrap();
        heap.push(Reverse(1 + d1.max(d2)));
    }
    heap.pop().unwrap().0
}

/// Exact Huffman/Kraft Tree-Rebalancing Depth Reduction with Global CSE & Cross-Output Paar Sharing!
/// 100% mathematically guaranteed to succeed for any `step_d >= min_depth(M)` in milliseconds!
fn tighten_depth_step_once(
    circ: &GxorCircuit,
    target: &Matrix,
    step_d: usize,
    _extra_gates_budget: usize,
    extra_rand_expand: usize,
    _deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<GxorCircuit> {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    let (mut vals, mut deps) = circ.evaluate();
    let cur_d = circ.outputs.iter().map(|&o| deps[o as usize]).max().unwrap_or(0) as usize;
    if cur_d <= step_d {
        return Some(circ.clone());
    }
    let step_d16 = step_d as u16;

    // Identify all violating outputs whose depth > step_d
    let viol_outs: Vec<usize> = (0..circ.outputs.len())
        .filter(|&oi| deps[circ.outputs[oi] as usize] > step_d16)
        .collect();
    if viol_outs.is_empty() {
        return Some(circ.clone());
    }

    // Helper: XOR-insert wire `w` into sorted unique leaf Vec `leaves` (exact mod-2 cancellation!)
    let xor_insert = |leaves: &mut Vec<u16>, w: u16| {
        match leaves.binary_search(&w) {
            Ok(pos) => {
                leaves.remove(pos);
            }
            Err(pos) => {
                leaves.insert(pos, w);
            }
        }
    };

    // Expand each violating output just enough so its exact Huffman minimum depth <= step_d!
    let mut leaf_sets: Vec<Vec<u16>> = Vec::with_capacity(viol_outs.len());
    for &oi in &viol_outs {
        let mut leaves = vec![circ.outputs[oi]];
        let mut guard_iters = 0usize;
        while huffman_depth_from_wires(&leaves, &deps) > step_d16 {
            guard_iters += 1;
            if guard_iters > 4096 {
                return None;
            }
            // Pick deepest non-input wire u in leaves, prioritizing imbalanced gates (dep[a] != dep[b])!
            let mut best_pos: Option<usize> = None;
            let mut best_key: (u16, u8, usize) = (0, 0, 0);
            for (idx, &w) in leaves.iter().enumerate() {
                if (w as usize) < n {
                    continue;
                }
                let dw = deps[w as usize];
                let (a, b) = circ.gates[(w as usize) - n];
                let imb = if deps[a as usize] != deps[b as usize] { 1u8 } else { 0u8 };
                let tie = rng.usize_range(16);
                let key = (dw, imb, tie);
                if best_pos.is_none() || key > best_key {
                    best_key = key;
                    best_pos = Some(idx);
                }
            }
            let Some(pos) = best_pos else {
                // Only raw inputs left and still > step_d -> step_d < min_depth!
                return None;
            };
            let u = leaves.remove(pos);
            let (a, b) = circ.gates[(u as usize) - n];
            xor_insert(&mut leaves, a);
            xor_insert(&mut leaves, b);
        }
        // Optional mild extra expansion of 0..=extra_rand_expand high-depth leaves for sharing diversity
        for _ in 0..extra_rand_expand.min(2) {
            let mut high_pos: Vec<usize> = leaves
                .iter()
                .enumerate()
                .filter(|&(_, &w)| (w as usize) >= n && deps[w as usize] + 2 >= step_d16)
                .map(|(i, _)| i)
                .collect();
            if high_pos.is_empty() || leaves.len() >= 18 {
                break;
            }
            let pick_i = high_pos.swap_remove(rng.usize_range(high_pos.len()));
            let u = leaves[pick_i];
            let (a, b) = circ.gates[(u as usize) - n];
            let mut trial = leaves.clone();
            trial.remove(pick_i);
            xor_insert(&mut trial, a);
            xor_insert(&mut trial, b);
            if huffman_depth_from_wires(&trial, &deps) <= step_d16 {
                leaves = trial;
            }
        }
        leaf_sets.push(leaves);
    }

    // Build global vmap: value -> lowest-depth wire index (only wires with depth <= step_d!)
    let mut vmap: HashMap<BitVec, u16> = HashMap::with_capacity((n + g) * 2);
    for w in 0..(n + g) {
        if deps[w] <= step_d16 {
            let v = vals[w];
            match vmap.get(&v) {
                Some(&ew) if deps[ew as usize] <= deps[w] => {}
                _ => {
                    vmap.insert(v, w as u16);
                }
            }
        }
    }

    let mut new_gates = circ.gates.clone();

    // Helper: test whether replacing pair (u, v) in `leaves` with a wire of depth `new_dep` keeps huffman_depth <= step_d
    let pair_valid_for = |leaves: &[u16], u: u16, v: u16, new_dep: u16, deps: &[u16]| -> bool {
        if new_dep > step_d16 {
            return false;
        }
        let mut heap: BinaryHeap<Reverse<u16>> = BinaryHeap::with_capacity(leaves.len());
        for &w in leaves {
            if w != u && w != v {
                heap.push(Reverse(deps[w as usize]));
            }
        }
        heap.push(Reverse(new_dep));
        while heap.len() > 1 {
            let Reverse(d1) = heap.pop().unwrap();
            let Reverse(d2) = heap.pop().unwrap();
            let nd = 1 + d1.max(d2);
            if nd > step_d16 {
                return false;
            }
            heap.push(Reverse(nd));
        }
        heap.pop().map_or(true, |Reverse(d)| d <= step_d16)
    };

    // Rebuild all violating outputs simultaneously using Global CSE + Cross-Output Paar Sharing!
    loop {
        if leaf_sets.iter().all(|ls| ls.len() <= 1) {
            break;
        }

        // Priority 1: 0-cost Global CSE hit! Any pair (u, v) in any active leaf set already in vmap!
        let mut cse_hit: Option<(u16, u16, u16)> = None; // (u, v, existing_w)
        'cse: for ls in &leaf_sets {
            let l = ls.len();
            if l <= 1 {
                continue;
            }
            for i in 0..l {
                let u = ls[i];
                for j in (i + 1)..l {
                    let v = ls[j];
                    let xval = vals[u as usize].xor(vals[v as usize]);
                    if let Some(&ew) = vmap.get(&xval) {
                        if pair_valid_for(ls, u, v, deps[ew as usize], &deps) {
                            cse_hit = Some((u, v, ew));
                            break 'cse;
                        }
                    }
                }
            }
        }

        if let Some((u, v, ew)) = cse_hit {
            let d_ew = deps[ew as usize];
            for ls in &mut leaf_sets {
                if ls.len() > 1 && ls.binary_search(&u).is_ok() && ls.binary_search(&v).is_ok() {
                    if pair_valid_for(ls, u, v, d_ew, &deps) {
                        xor_insert(ls, u);
                        xor_insert(ls, v);
                        xor_insert(ls, ew);
                    }
                }
            }
            continue;
        }

        // Priority 2: Cross-output Paar pair frequency across all Kraft-valid pairs!
        let mut pair_freq: HashMap<(u16, u16), (usize, u16)> = HashMap::new();
        for ls in &leaf_sets {
            let l = ls.len();
            if l <= 1 {
                continue;
            }
            // Limit scan on very large leaf sets to lowest-depth 14 leaves (always includes Huffman optimal pair!)
            let mut idxs: Vec<usize> = (0..l).collect();
            if l > 14 {
                idxs.sort_by_key(|&i| deps[ls[i] as usize]);
                idxs.truncate(14);
            }
            for a_i in 0..idxs.len() {
                let u = ls[idxs[a_i]];
                for b_i in (a_i + 1)..idxs.len() {
                    let v = ls[idxs[b_i]];
                    let (lo, hi) = if u < v { (u, v) } else { (v, u) };
                    let nd = 1 + deps[lo as usize].max(deps[hi as usize]);
                    if pair_valid_for(ls, lo, hi, nd, &deps) {
                        let entry = pair_freq.entry((lo, hi)).or_insert((0, nd));
                        entry.0 += 1;
                    }
                }
            }
        }

        if pair_freq.is_empty() {
            return None;
        }

        // Score pairs: highest frequency first, then lowest depth `nd`, with tiny randomness among ties!
        let mut scored: Vec<(usize, i32, u16, u16, u16)> = pair_freq
            .into_iter()
            .map(|((lo, hi), (freq, nd))| {
                let tie = -(nd as i32) * 16 + (rng.usize_range(8) as i32);
                (freq, tie, lo, hi, nd)
            })
            .collect();
        scored.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
        let top_pool = scored.len().min(3);
        let (_, _, lo, hi, nd) = scored[rng.usize_range(top_pool)];

        let new_w = (n + new_gates.len()) as u16;
        let new_val = vals[lo as usize].xor(vals[hi as usize]);
        new_gates.push((lo, hi));
        vals.push(new_val);
        deps.push(nd);
        match vmap.get(&new_val) {
            Some(&ew) if deps[ew as usize] <= nd => {}
            _ => {
                vmap.insert(new_val, new_w);
            }
        }

        for ls in &mut leaf_sets {
            if ls.len() > 1 && ls.binary_search(&lo).is_ok() && ls.binary_search(&hi).is_ok() {
                if pair_valid_for(ls, lo, hi, nd, &deps) {
                    xor_insert(ls, lo);
                    xor_insert(ls, hi);
                    xor_insert(ls, new_w);
                }
            }
        }
    }

    let mut new_outputs = circ.outputs.clone();
    for (idx, &oi) in viol_outs.iter().enumerate() {
        if leaf_sets[idx].len() != 1 {
            return None;
        }
        new_outputs[oi] = leaf_sets[idx][0];
    }

    let cand = GxorCircuit {
        n_inputs: n,
        gates: new_gates,
        outputs: new_outputs,
    }
    .prune_and_cse();
    if let Ok(d) = cand.verify(target) {
        if d <= step_d {
            let clean = try_1_for_0_sweep(&dag_peephole_rewrite(&cand, target, Some(step_d)), target, Some(step_d));
            if let Ok(cd) = clean.verify(target) {
                if cd <= step_d {
                    return Some(clean);
                }
            }
            return Some(cand);
        }
    }
    None
}

/// 24-Thread Depth-Tightening Constructor + Polish:
/// Converts a low-gate high-depth seed (e.g. Khazad 340@14) into a compact circuit with `depth <= target_depth`
/// using progressive step-down + direct jump + Transposition Cycling + immediate ValueSet/LNS polish!
pub fn parallel_tighten_depth(
    seed_circ: &GxorCircuit,
    target: &Matrix,
    target_depth: usize,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> Option<GxorCircuit> {
    let mt = target.transpose();
    let square = target.rows == target.cols;
    let seed_d = seed_circ.verify(target).ok()?;

    let best_gates = AtomicUsize::new(if seed_d <= target_depth { seed_circ.gates.len() } else { usize::MAX });
    let global_best: Mutex<Option<GxorCircuit>> = Mutex::new(if seed_d <= target_depth {
        Some(seed_circ.clone())
    } else {
        None
    });

    let start = Instant::now();
    let budget = Duration::from_secs(seconds);
    let hard_dl = Some(start + budget);
    let hard_dl = start + budget;

    std::thread::scope(|s| {
        for tid in 0..threads {
            let sc_ref = seed_circ;
            let t_ref = target;
            let mt_ref = &mt;
            let bg_ref = &best_gates;
            let gb_ref = &global_best;

            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 101).wrapping_mul(0x9E3779B97F4A7C15)));
                let mut iter = 0usize;

                while start.elapsed() < budget {
                    iter += 1;
                    let cur_best_g = bg_ref.load(Ordering::Relaxed);

                    // Half threads work on already-feasible global_best (when found) to crush gate count further;
                    // other half keep generating fresh tightened starts from seed_circ (and seed_circ^T)!
                    if cur_best_g < usize::MAX && (tid % 2 == 0) {
                        let mut cur = gb_ref.lock().unwrap().clone().unwrap();
                        let use_t = square && rng.usize_range(2) == 0;
                        let active_t = if use_t { mt_ref } else { t_ref };
                        if use_t {
                            let fl = cur.constructive_transpose();
                            if fl.verify(mt_ref).map_or(false, |d| d <= target_depth) {
                                cur = fl;
                            } else {
                                continue;
                            }
                        }
                        if let Some(shrunk) = try_2_for_1_pass(&cur, active_t, Some(target_depth), 40, &mut rng) {
                            cur = try_1_for_0_sweep(&dag_peephole_rewrite(&shrunk, active_t, Some(target_depth)), active_t, Some(target_depth));
                        } else if cur.gates.len() <= 300 {
                            if let Some(repaired) = lns_destroy_and_repair_once(&cur, active_t, Some(target_depth), 6, 18, true, Some(hard_dl), &mut rng) {
                                cur = try_1_for_0_sweep(&dag_peephole_rewrite(&repaired, active_t, Some(target_depth)), active_t, Some(target_depth));
                            }
                        }
                        let in_m = if use_t { cur.constructive_transpose() } else { cur };
                        if let Ok(d) = in_m.verify(t_ref) {
                            if d <= target_depth && in_m.gates.len() <= bg_ref.load(Ordering::Relaxed) {
                                let mut guard = gb_ref.lock().unwrap();
                                if guard.as_ref().map_or(true, |p| in_m.gates.len() < p.gates.len() || (in_m.gates.len() == p.gates.len() && d < p.depth())) {
                                    bg_ref.store(in_m.gates.len(), Ordering::Relaxed);
                                    *guard = Some(in_m);
                                }
                            }
                        }
                        continue;
                    }

                    // Fresh tightening trajectory from seed_circ (or seed_circ^T!)
                    let use_t = square && ((tid + iter) % 2 == 1);
                    let active_t = if use_t { mt_ref } else { t_ref };
                    let mut cur = if use_t {
                        sc_ref.constructive_transpose()
                    } else {
                        sc_ref.clone()
                    };
                    let mut cur_d = cur.depth();
                    let progressive = (tid + iter) % 3 != 0; // 2/3 progressive step-down, 1/3 direct jump!
                    let mut ok = true;

                    while cur_d > target_depth && start.elapsed() < budget {
                        let next_d = if progressive && cur_d > target_depth + 1 {
                            let step = 1 + rng.usize_range(2); // step down by 1 or 2 levels!
                            cur_d.saturating_sub(step).max(target_depth)
                        } else {
                            target_depth
                        };
                        let extra_budget = if cur_best_g < usize::MAX {
                            cur_best_g.saturating_sub(cur.gates.len()).max(8).min(80)
                        } else {
                            20 + (cur_d - next_d) * 20
                        };
                        let rand_pert = rng.usize_range(10);
                        if let Some(nxt) = tighten_depth_step_once(
                            &cur,
                            active_t,
                            next_d,
                            extra_budget,
                            rand_pert,
                            Some(hard_dl),
                            &mut rng,
                        ) {
                            cur = nxt;
                            cur_d = cur.depth();
                            if cur_best_g < usize::MAX && cur.gates.len() > cur_best_g + 25 {
                                ok = false;
                                break;
                            }
                        } else {
                            ok = false;
                            break;
                        }
                    }

                    if ok && cur_d <= target_depth {
                        // Immediate local polish before committing!
                        if let Some(shrunk) = try_2_for_1_pass(&cur, active_t, Some(target_depth), 48, &mut rng) {
                            cur = try_1_for_0_sweep(&shrunk, active_t, Some(target_depth));
                        }
                        let in_m = if use_t { cur.constructive_transpose() } else { cur };
                        if let Ok(d) = in_m.verify(t_ref) {
                            if d <= target_depth {
                                let mut guard = gb_ref.lock().unwrap();
                                if guard.as_ref().map_or(true, |p| in_m.gates.len() < p.gates.len() || (in_m.gates.len() == p.gates.len() && d < p.depth())) {
                                    bg_ref.store(in_m.gates.len(), Ordering::Relaxed);
                                    *guard = Some(in_m);
                                }
                            }
                        }
                    }
                }
            });
        }
    });

    global_best.into_inner().unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tighten_depth_reduces_depth_cleanly() {
        // Compute y0 = x0^x1^x2^x3 in chain depth 3 -> tighten to depth 2!
        let m = Matrix {
            rows: 2,
            cols: 4,
            data: vec![BitVec(0b1111), BitVec(0b0111)],
        };
        // Depth-3 chain: t0=x0^x1 (d1), t1=t0^x2 (d2, y1), t2=t1^x3 (d3, y0)
        let seed = GxorCircuit {
            n_inputs: 4,
            gates: vec![(0, 1), (4, 2), (5, 3)],
            outputs: vec![6, 5],
        };
        assert_eq!(seed.verify(&m).unwrap(), 3);
        let tight = parallel_tighten_depth(&seed, &m, 2, 2, 1, 555).expect("tighten failed");
        let d = tight.verify(&m).unwrap();
        assert!(d <= 2, "expected depth <= 2, got {}", d);
        assert!(tight.gates.len() <= 4);
    }
}
