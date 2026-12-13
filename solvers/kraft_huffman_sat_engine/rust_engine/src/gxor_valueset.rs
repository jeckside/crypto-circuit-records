use crate::bits::{BitVec, Rng};
use crate::circuit::GxorCircuit;
use crate::gxor_construct::{bp_synthesize_subproblem, GxorHeuristic};
use crate::gxor_lns::{dag_peephole_rewrite, lns_destroy_and_repair_once};
use crate::matrix::Matrix;
use std::collections::{HashMap, VecDeque};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Computes backward allowed depth for every wire under a global max_depth cap D.
fn compute_allowed_depths(circ: &GxorCircuit, max_depth: Option<usize>) -> Vec<u16> {
    let total = circ.n_inputs + circ.gates.len();
    let Some(md) = max_depth else {
        return vec![u16::MAX; total];
    };
    let mut allow = vec![md as u16; total];
    let n = circ.n_inputs;
    for k in (0..circ.gates.len()).rev() {
        let lim = allow[n + k].saturating_sub(1);
        let (a, b) = circ.gates[k];
        if lim < allow[a as usize] {
            allow[a as usize] = lim;
        }
        if lim < allow[b as usize] {
            allow[b as usize] = lim;
        }
    }
    allow
}

/// Checks if `val` can be expressed as `s1 ^ s2` with s1, s2 in `s_wires` (`s_map`)
/// and `1 + max(dep[s1], dep[s2]) <= max_d`. Returns `Some((s1, s2, d))`!
#[inline]
fn find_pair_in_set(
    val: BitVec,
    s_wires: &[u16],
    vals: &[BitVec],
    deps: &[u16],
    s_map: &HashMap<BitVec, u16>,
    max_d: u16,
) -> Option<(u16, u16, u16)> {
    let mut best: Option<(u16, u16, u16)> = None;
    for &w1 in s_wires {
        let d1 = deps[w1 as usize];
        if d1 >= max_d {
            continue;
        }
        let need = val.xor(vals[w1 as usize]);
        if let Some(&w2) = s_map.get(&need) {
            if w2 != w1 {
                let d = 1 + d1.max(deps[w2 as usize]);
                if d <= max_d && best.map_or(true, |(_, _, bd)| d < bd) {
                    best = Some((w1, w2, d));
                    if d <= 1 {
                        return best;
                    }
                }
            }
        }
    }
    best
}

/// Move 1: Exact 1-for-0 Gate Elimination (Exhaustive Scan).
/// Deletes any non-output gate k whose consumers can ALL be re-wired using existing wires strictly before each consumer!
pub fn try_1_for_0_sweep(circ: &GxorCircuit, target: &Matrix, max_depth: Option<usize>) -> GxorCircuit {
    let mut cur = circ.prune_and_cse();
    loop {
        let n = cur.n_inputs;
        let g = cur.gates.len();
        let (vals, deps) = cur.evaluate();
        let allow = compute_allowed_depths(&cur, max_depth);
        let mut is_out = vec![false; n + g];
        for &o in &cur.outputs {
            is_out[o as usize] = true;
        }
        let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); n + g];
        for (k, &(a, b)) in cur.gates.iter().enumerate() {
            consumers[a as usize].push(k);
            consumers[b as usize].push(k);
        }

        let mut improved = false;
        for k in 0..g {
            let wk = n + k;
            if is_out[wk] {
                continue;
            }
            let cons = &consumers[wk];
            if cons.is_empty() {
                continue;
            }
            // For every consumer u in cons, try finding (a', b') < n + u (not wk) realizing vals[n+u] within allow[n+u]!
            let mut replacements: Vec<(usize, u16, u16)> = Vec::with_capacity(cons.len());
            let mut all_ok = true;

            // Build incremental map up to max consumer
            let max_c = *cons.iter().max().unwrap();
            let mut vmap: HashMap<BitVec, u16> = HashMap::with_capacity((n + max_c) * 2);
            let mut avail: Vec<u16> = Vec::with_capacity(n + max_c);
            let mut cursor = 0usize;

            for &u in cons {
                while cursor < n + u {
                    if cursor != wk {
                        let v = vals[cursor];
                        match vmap.get(&v) {
                            Some(&ew) if deps[ew as usize] <= deps[cursor] => {}
                            _ => {
                                vmap.insert(v, cursor as u16);
                            }
                        }
                        avail.push(cursor as u16);
                    }
                    cursor += 1;
                }
                if let Some((a, b, _)) = find_pair_in_set(vals[n + u], &avail, &vals, &deps, &vmap, allow[n + u]) {
                    replacements.push((u, a, b));
                } else {
                    all_ok = false;
                    break;
                }
            }

            if all_ok {
                let mut cand = cur.clone();
                for (u, a, b) in replacements {
                    let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                    cand.gates[u] = (lo, hi);
                }
                let pruned = cand.prune_and_cse();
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
        if !improved {
            break;
        }
    }
    cur
}

/// Move 2: Exact 2-for-1 Gate Pair Shrink (`O(|S|)` per pair via `w = u_0 ^ s`!).
/// Picks interacting pairs (k1, k2) (parent-child, shared input, shared consumer, or nearby gates),
/// tests if all consumers of {k1, k2} can be satisfied by ONE new bridge gate w = pa ^ pb!
pub fn try_2_for_1_pass(
    circ: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    max_pairs_to_test: usize,
    rng: &mut Rng,
) -> Option<GxorCircuit> {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g < 3 {
        return None;
    }
    let (vals, deps) = circ.evaluate();
    let allow = compute_allowed_depths(circ, max_depth);
    let mut is_out = vec![false; n + g];
    for &o in &circ.outputs {
        is_out[o as usize] = true;
    }
    let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); n + g];
    for (k, &(a, b)) in circ.gates.iter().enumerate() {
        consumers[a as usize].push(k);
        consumers[b as usize].push(k);
    }

    // Collect high-value candidate pairs (k1, k2) where both are non-outputs:
    // 1) Parent-child edges, 2) Siblings sharing an input, 3) Gates sharing a consumer!
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(g * 4);
    for k in 0..g {
        let (a, b) = circ.gates[k];
        if !is_out[n + k] {
            if (a as usize) >= n && !is_out[a as usize] {
                pairs.push(((a as usize) - n, k));
            }
            if (b as usize) >= n && !is_out[b as usize] {
                pairs.push(((b as usize) - n, k));
            }
        }
        // Two parents of gate k!
        if (a as usize) >= n && (b as usize) >= n && !is_out[a as usize] && !is_out[b as usize] {
            let p1 = (a as usize) - n;
            let p2 = (b as usize) - n;
            if p1 != p2 {
                pairs.push((p1.min(p2), p1.max(p2)));
            }
        }
    }
    // Add siblings sharing an input wire
    for w in 0..(n + g) {
        let cs = &consumers[w];
        if cs.len() >= 2 && cs.len() <= 16 {
            for i in 0..cs.len() {
                if is_out[n + cs[i]] { continue; }
                for j in (i + 1)..cs.len() {
                    if is_out[n + cs[j]] { continue; }
                    pairs.push((cs[i].min(cs[j]), cs[i].max(cs[j])));
                }
            }
        }
    }
    if pairs.is_empty() {
        return None;
    }
    rng.shuffle(&mut pairs);
    pairs.truncate(max_pairs_to_test);

    for (k1, k2) in pairs {
        let w1 = n + k1;
        let w2 = n + k2;
        // Immediate consumers of {w1, w2} OUTSIDE {k1, k2}
        let mut u_list: Vec<usize> = Vec::new();
        for &c in &consumers[w1] {
            if c != k2 && !u_list.contains(&c) {
                u_list.push(c);
            }
        }
        for &c in &consumers[w2] {
            if c != k1 && !u_list.contains(&c) {
                u_list.push(c);
            }
        }
        if u_list.is_empty() || u_list.len() > 10 {
            continue;
        }
        u_list.sort_unstable();
        let min_cons = u_list[0];
        if min_cons <= k1 {
            continue;
        }

        // Surviving basis strictly before `min_cons` excluding {w1, w2} (and any gate depending on w1/w2)
        let mut bad = vec![false; n + min_cons];
        bad[w1] = true;
        if w2 < n + min_cons {
            bad[w2] = true;
        }
        for kk in (k1 + 1)..min_cons {
            let (a, b) = circ.gates[kk];
            if bad[a as usize] || bad[b as usize] {
                bad[n + kk] = true;
            }
        }
        let mut s_wires: Vec<u16> = Vec::with_capacity(n + min_cons);
        let mut s_map: HashMap<BitVec, u16> = HashMap::with_capacity((n + min_cons) * 2);
        for w in 0..(n + min_cons) {
            if !bad[w] {
                s_wires.push(w as u16);
                match s_map.get(&vals[w]) {
                    Some(&ew) if deps[ew as usize] <= deps[w] => {}
                    _ => {
                        s_map.insert(vals[w], w as u16);
                    }
                }
            }
        }

        // Partition u_list into already-covered-by-pair vs remaining U_rem
        let mut direct_fix: Vec<(usize, u16, u16)> = Vec::new();
        let mut u_rem: Vec<usize> = Vec::new();
        for &u in &u_list {
            if let Some((a, b, _)) = find_pair_in_set(vals[n + u], &s_wires, &vals, &deps, &s_map, allow[n + u]) {
                direct_fix.push((u, a, b));
            } else {
                u_rem.push(u);
            }
        }

        if u_rem.is_empty() {
            // Instant -2 gates!!
            let mut cand = circ.clone();
            for (u, a, b) in direct_fix {
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                cand.gates[u] = (lo, hi);
            }
            let pruned = cand.prune_and_cse();
            if pruned.gates.len() < g {
                if let Ok(d) = pruned.verify(target) {
                    if max_depth.map_or(true, |md| d <= md) {
                        return Some(pruned);
                    }
                }
            }
            continue;
        }

        // Need ONE bridge gate `w_val = pa ^ pb` (from s_wires) such that EVERY u in u_rem has (vals[n+u] ^ w_val) in s_map!
        let u0 = u_rem[0];
        let max_bridge_dep = u_rem
            .iter()
            .map(|&u| allow[n + u].saturating_sub(1))
            .min()
            .unwrap_or(u16::MAX);
        if max_bridge_dep == 0 {
            continue;
        }

        for &s0 in &s_wires {
            if deps[s0 as usize] >= allow[n + u0] {
                continue;
            }
            let w_val = vals[n + u0].xor(vals[s0 as usize]);
            if w_val.0 == 0 || s_map.contains_key(&w_val) {
                continue;
            }
            // Fast consumer filter BEFORE checking PairSet! (Rejects 99.9% in ~10 ns!)
            let mut partners: Vec<(usize, u16)> = Vec::with_capacity(u_rem.len());
            partners.push((u0, s0));
            let mut ok_all = true;
            for &u in &u_rem[1..] {
                let need = vals[n + u].xor(w_val);
                if let Some(&sp) = s_map.get(&need) {
                    if deps[sp as usize] < allow[n + u] {
                        partners.push((u, sp));
                        continue;
                    }
                }
                ok_all = false;
                break;
            }
            if !ok_all {
                continue;
            }
            // Now check if w_val = pa ^ pb in s_wires with depth <= max_bridge_dep!
            if let Some((pa, pb, dw)) = find_pair_in_set(w_val, &s_wires, &vals, &deps, &s_map, max_bridge_dep) {
                // Verify depth for every partner
                if partners.iter().all(|&(u, sp)| 1 + dw.max(deps[sp as usize]) <= allow[n + u]) {
                    // Rewrite gate k1 as bridge `pa ^ pb` (guaranteed k1 < min_cons, and pa,pb < min_cons;
                    // if pa or pb > k1, place bridge right before min_cons by replacing k1 or inserting!)
                    // Safest acyclic splice: insert bridge gate right at index `min_cons`, rewire u_list, then prune k1 & k2!
                    let mut new_gates = Vec::with_capacity(g + 1);
                    let bridge_w = (n + min_cons) as u16;
                    let shift_w = |w: u16| -> u16 {
                        if (w as usize) >= n + min_cons { w + 1 } else { w }
                    };
                    for idx in 0..min_cons {
                        new_gates.push(circ.gates[idx]);
                    }
                    let (lo, hi) = if pa < pb { (pa, pb) } else { (pb, pa) };
                    new_gates.push((lo, hi));
                    for idx in min_cons..g {
                        let (a, b) = circ.gates[idx];
                        new_gates.push((shift_w(a), shift_w(b)));
                    }
                    for (u, a, b) in &direct_fix {
                        let (lo, hi) = if *a < *b { (*a, *b) } else { (*b, *a) };
                        new_gates[u + 1] = (lo, hi);
                    }
                    for (u, sp) in &partners {
                        let (lo, hi) = if bridge_w < *sp { (bridge_w, *sp) } else { (*sp, bridge_w) };
                        new_gates[u + 1] = (lo, hi);
                    }
                    let new_outs = circ.outputs.iter().map(|&o| shift_w(o)).collect();
                    let cand = GxorCircuit { n_inputs: n, gates: new_gates, outputs: new_outs }.prune_and_cse();
                    if cand.gates.len() < g {
                        if let Ok(d) = cand.verify(target) {
                            if max_depth.map_or(true, |md| d <= md) {
                                return Some(cand);
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// Move 2B: Exact 3-for-2 Local Sub-DAG Cone Shrink!
/// Picks connected triples of non-output gates (k1, k2, k3), deletes them, computes surviving
/// basis strictly before earliest external consumer `min_cons`, and checks if ALL unsatisfied
/// external consumers can be satisfied by <= 2 new bridge gates (plus rewiring each consumer)!
pub fn try_3_for_2_local_cone(
    circ: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    max_triples: usize,
    deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<GxorCircuit> {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g < 5 {
        return None;
    }
    let (vals, deps) = circ.evaluate();
    let allow = compute_allowed_depths(circ, max_depth);
    let mut is_out = vec![false; n + g];
    for &o in &circ.outputs {
        is_out[o as usize] = true;
    }
    let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); n + g];
    for (k, &(a, b)) in circ.gates.iter().enumerate() {
        consumers[a as usize].push(k);
        consumers[b as usize].push(k);
    }

    let g_md = max_depth.map(|d| d as u16);

    for _ in 0..max_triples {
        // Pick a random non-output pivot gate k2, then grow a connected triple {k1, k2, k3}
        let k2 = rng.usize_range(g);
        if is_out[n + k2] {
            continue;
        }
        let mut neighbors: Vec<usize> = Vec::new();
        let (a2, b2) = circ.gates[k2];
        if (a2 as usize) >= n && !is_out[a2 as usize] {
            neighbors.push((a2 as usize) - n);
        }
        if (b2 as usize) >= n && !is_out[b2 as usize] {
            neighbors.push((b2 as usize) - n);
        }
        for &c in &consumers[n + k2] {
            if !is_out[n + c] && !neighbors.contains(&c) {
                neighbors.push(c);
            }
        }
        if neighbors.len() < 2 {
            continue;
        }
        rng.shuffle(&mut neighbors);
        let mut triple = [k2, neighbors[0], neighbors[1]];
        triple.sort_unstable();
        if triple[0] == triple[1] || triple[1] == triple[2] {
            continue;
        }
        let [k1, km, k3] = triple;
        let w1 = n + k1;
        let wm = n + km;
        let w3 = n + k3;

        // Collect all external consumers of {w1, wm, w3}
        let mut u_list: Vec<usize> = Vec::new();
        for &wk in &[w1, wm, w3] {
            for &c in &consumers[wk] {
                if c != k1 && c != km && c != k3 && !u_list.contains(&c) {
                    u_list.push(c);
                }
            }
        }
        if u_list.is_empty() || u_list.len() > 8 {
            continue;
        }
        u_list.sort_unstable();
        let min_cons = u_list[0];
        if min_cons <= k1 {
            continue;
        }

        // Surviving basis strictly before min_cons excluding {w1, wm, w3} and anything depending on them
        let mut bad = vec![false; n + min_cons];
        bad[w1] = true;
        if wm < n + min_cons { bad[wm] = true; }
        if w3 < n + min_cons { bad[w3] = true; }
        for kk in (k1 + 1)..min_cons {
            let (a, b) = circ.gates[kk];
            if bad[a as usize] || bad[b as usize] {
                bad[n + kk] = true;
            }
        }
        let mut s_wires: Vec<u16> = Vec::with_capacity(n + min_cons);
        let mut s_vals: Vec<BitVec> = Vec::with_capacity(n + min_cons);
        let mut s_deps: Vec<u16> = Vec::with_capacity(n + min_cons);
        let mut s_map: HashMap<BitVec, u16> = HashMap::with_capacity((n + min_cons) * 2);
        for w in 0..(n + min_cons) {
            if !bad[w] {
                s_wires.push(w as u16);
                s_vals.push(vals[w]);
                s_deps.push(deps[w]);
                match s_map.get(&vals[w]) {
                    Some(&ew) if deps[ew as usize] <= deps[w] => {}
                    _ => { s_map.insert(vals[w], w as u16); }
                }
            }
        }

        // Find consumers NOT already computable in 1 XOR from s_wires
        let mut direct_fix: Vec<(usize, u16, u16)> = Vec::new();
        let mut u_rem: Vec<usize> = Vec::new();
        for &u in &u_list {
            if let Some((a, b, _)) = find_pair_in_set(vals[n + u], &s_wires, &vals, &deps, &s_map, allow[n + u]) {
                direct_fix.push((u, a, b));
            } else {
                u_rem.push(u);
            }
        }
        if u_rem.is_empty() {
            let mut cand = circ.clone();
            for (u, a, b) in direct_fix {
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                cand.gates[u] = (lo, hi);
            }
            let pruned = cand.prune_and_cse();
            if pruned.gates.len() < g {
                if let Ok(d) = pruned.verify(target) {
                    if max_depth.map_or(true, |md| d <= md) {
                        return Some(pruned);
                    }
                }
            }
            continue;
        }
        if u_rem.len() > 6 {
            continue;
        }

        // Synthesize ALL targets {vals[n+u] for u in u_rem} directly from s_vals in <= u_rem.len() + 2 gates!
        // Wait: each consumer u ALREADY has 1 gate in the circuit, so we can afford AT MOST (u_rem.len() + 2) total
        // gates for u_rem (replacing 3 deleted gates + u_rem.len() consumer gates with <= u_rem.len() + 2 gates -> net -1!)
        let rem_targets: Vec<BitVec> = u_rem.iter().map(|&u| vals[n + u]).collect();
        let rem_max_deps: Vec<u16> = u_rem.iter().map(|&u| allow[n + u]).collect();
        let cap = u_rem.len() + 2;
        if let Some((added, solved)) = bp_synthesize_subproblem(
            n,
            &s_vals,
            &s_deps,
            &rem_targets,
            &rem_max_deps,
            g_md,
            GxorHeuristic::Rnbp,
            Some(cap),
            deadline,
            rng,
        ) {
            // Splice `added` right before `min_cons`!
            let k_add = added.len();
            let s_len = s_wires.len();
            let shift_w = |w: u16| -> u16 {
                if (w as usize) >= n + min_cons { w + (k_add as u16) } else { w }
            };
            let map_local = |idx: u16| -> u16 {
                let iu = idx as usize;
                if iu < s_len { s_wires[iu] } else { (n + min_cons + (iu - s_len)) as u16 }
            };

            let mut new_gates = Vec::with_capacity(g + k_add);
            for idx in 0..min_cons {
                new_gates.push(circ.gates[idx]);
            }
            for &(la, lb) in &added {
                let ma = map_local(la);
                let mb = map_local(lb);
                let (lo, hi) = if ma < mb { (ma, mb) } else { (mb, ma) };
                new_gates.push((lo, hi));
            }
            // Remap u_rem wires (which are >= min_cons) to their newly synthesized wires!
            let mut u_remap: HashMap<u16, u16> = HashMap::new();
            for (&u, &sw) in u_rem.iter().zip(solved.iter()) {
                u_remap.insert((n + u) as u16, map_local(sw));
            }
            let remap_after = |w: u16| -> u16 {
                if let Some(&rw) = u_remap.get(&w) { rw } else { shift_w(w) }
            };
            for idx in min_cons..g {
                let (a, b) = circ.gates[idx];
                let na = remap_after(a);
                let nb = remap_after(b);
                let (lo, hi) = if na < nb { (na, nb) } else { (nb, na) };
                new_gates.push((lo, hi));
            }
            for (u, a, b) in &direct_fix {
                let (lo, hi) = if *a < *b { (*a, *b) } else { (*b, *a) };
                new_gates[u + k_add] = (lo, hi);
            }
            let new_outs = circ.outputs.iter().map(|&o| remap_after(o)).collect();
            let cand = GxorCircuit { n_inputs: n, gates: new_gates, outputs: new_outs }.prune_and_cse();
            if cand.gates.len() < g {
                if let Ok(d) = cand.verify(target) {
                    if max_depth.map_or(true, |md| d <= md) {
                        return Some(cand);
                    }
                }
            }
        }
    }
    None
}

/// Move 3B: Controlled "+1" Inflate-then-Crush Escape Move!
/// Picks a non-output hub gate k (fanout >= 3), splits its consumers into two halves, and re-wires
/// one half through a fresh alternative bridge w' != vals[wk], increasing gates by +1 to unlock
/// downstream -2/-3 collapses!
fn try_1_for_2_escape(
    circ: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    rng: &mut Rng,
) -> Option<GxorCircuit> {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g < 5 {
        return None;
    }
    let (vals, deps) = circ.evaluate();
    let allow = compute_allowed_depths(circ, max_depth);
    let mut is_out = vec![false; n + g];
    for &o in &circ.outputs {
        is_out[o as usize] = true;
    }
    let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); n + g];
    for (k, &(a, b)) in circ.gates.iter().enumerate() {
        consumers[a as usize].push(k);
        consumers[b as usize].push(k);
    }

    let mut hubs: Vec<usize> = (0..g)
        .filter(|&k| !is_out[n + k] && consumers[n + k].len() >= 3 && consumers[n + k].len() <= 10)
        .collect();
    if hubs.is_empty() {
        return None;
    }
    rng.shuffle(&mut hubs);

    for &k in hubs.iter().take(6) {
        let wk = n + k;
        let mut subset = consumers[wk].clone();
        rng.shuffle(&mut subset);
        let half = (subset.len() / 2).max(1);
        subset.truncate(half);
        subset.sort_unstable();
        let min_cons = subset[0];
        if min_cons <= k {
            continue;
        }
        let mut s_wires: Vec<u16> = Vec::with_capacity(n + min_cons);
        let mut s_map: HashMap<BitVec, u16> = HashMap::with_capacity((n + min_cons) * 2);
        for w in 0..(n + min_cons) {
            if w != wk {
                s_wires.push(w as u16);
                match s_map.get(&vals[w]) {
                    Some(&ew) if deps[ew as usize] <= deps[w] => {}
                    _ => { s_map.insert(vals[w], w as u16); }
                }
            }
        }
        let u0 = subset[0];
        let max_bdep = subset.iter().map(|&u| allow[n + u].saturating_sub(1)).min().unwrap_or(u16::MAX);
        if max_bdep == 0 {
            continue;
        }
        let mut s_order = s_wires.clone();
        rng.shuffle(&mut s_order);
        s_order.truncate(64);
        for &s0 in &s_order {
            if deps[s0 as usize] >= allow[n + u0] {
                continue;
            }
            let w_val = vals[n + u0].xor(vals[s0 as usize]);
            if w_val.0 == 0 || w_val == vals[wk] || s_map.contains_key(&w_val) {
                continue;
            }
            let mut partners = vec![(u0, s0)];
            let mut ok = true;
            for &u in &subset[1..] {
                let need = vals[n + u].xor(w_val);
                if let Some(&sp) = s_map.get(&need) {
                    if deps[sp as usize] < allow[n + u] {
                        partners.push((u, sp));
                        continue;
                    }
                }
                ok = false;
                break;
            }
            if !ok {
                continue;
            }
            if let Some((pa, pb, dw)) = find_pair_in_set(w_val, &s_wires, &vals, &deps, &s_map, max_bdep) {
                if partners.iter().all(|&(u, sp)| 1 + dw.max(deps[sp as usize]) <= allow[n + u]) {
                    let mut new_gates = Vec::with_capacity(g + 1);
                    let bridge_w = (n + min_cons) as u16;
                    let shift_w = |w: u16| -> u16 { if (w as usize) >= n + min_cons { w + 1 } else { w } };
                    for idx in 0..min_cons {
                        new_gates.push(circ.gates[idx]);
                    }
                    let (lo, hi) = if pa < pb { (pa, pb) } else { (pb, pa) };
                    new_gates.push((lo, hi));
                    for idx in min_cons..g {
                        let (a, b) = circ.gates[idx];
                        new_gates.push((shift_w(a), shift_w(b)));
                    }
                    for &(u, sp) in &partners {
                        let (lo, hi) = if bridge_w < sp { (bridge_w, sp) } else { (sp, bridge_w) };
                        new_gates[u + 1] = (lo, hi);
                    }
                    let new_outs = circ.outputs.iter().map(|&o| shift_w(o)).collect();
                    let cand = GxorCircuit { n_inputs: n, gates: new_gates, outputs: new_outs }.prune_and_cse();
                    if cand.gates.len() <= g + 1 {
                        if let Ok(d) = cand.verify(target) {
                            if max_depth.map_or(true, |md| d <= md) {
                                return Some(cand);
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// Move 3: Exact 1-for-1 Hub-Value Plateau Move!
/// Picks a random non-output gate k, finds an alternative bridge w != vals[n+k] satisfying
/// ALL its consumers (at <= allowed depth), and mutates the value set to escape local optima!
fn try_1_for_1_plateau(
    circ: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    tabu: &VecDeque<(u128, u128)>,
    rng: &mut Rng,
) -> Option<(GxorCircuit, u128, u128)> {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g < 3 {
        return None;
    }
    let (vals, deps) = circ.evaluate();
    let allow = compute_allowed_depths(circ, max_depth);
    let mut is_out = vec![false; n + g];
    for &o in &circ.outputs {
        is_out[o as usize] = true;
    }
    let mut consumers: Vec<Vec<usize>> = vec![Vec::new(); n + g];
    for (k, &(a, b)) in circ.gates.iter().enumerate() {
        consumers[a as usize].push(k);
        consumers[b as usize].push(k);
    }

    // Try up to 12 random non-output gates
    for _ in 0..12 {
        let k = rng.usize_range(g);
        let wk = n + k;
        if is_out[wk] {
            continue;
        }
        let cons = &consumers[wk];
        if cons.is_empty() || cons.len() > 8 {
            continue;
        }
        let min_cons = *cons.iter().min().unwrap();
        if min_cons <= k {
            continue;
        }

        // Surviving wires strictly before `min_cons` not depending on wk
        let mut bad = vec![false; n + min_cons];
        bad[wk] = true;
        for kk in (k + 1)..min_cons {
            let (a, b) = circ.gates[kk];
            if bad[a as usize] || bad[b as usize] {
                bad[n + kk] = true;
            }
        }
        let mut s_wires: Vec<u16> = Vec::with_capacity(n + min_cons);
        let mut s_map: HashMap<BitVec, u16> = HashMap::with_capacity((n + min_cons) * 2);
        for w in 0..(n + min_cons) {
            if !bad[w] {
                s_wires.push(w as u16);
                match s_map.get(&vals[w]) {
                    Some(&ew) if deps[ew as usize] <= deps[w] => {}
                    _ => {
                        s_map.insert(vals[w], w as u16);
                    }
                }
            }
        }

        let u0 = cons[0];
        let max_bridge_dep = cons
            .iter()
            .map(|&u| allow[n + u].saturating_sub(1))
            .min()
            .unwrap_or(u16::MAX);
        if max_bridge_dep == 0 {
            continue;
        }

        let old_v = vals[wk];
        let mut alt_cands: Vec<(BitVec, u16, u16, Vec<(usize, u16)>)> = Vec::new();

        // Sample or scan s_wires (cap scan to 96 random wires for huge 128x128 circuits!)
        let mut s_order = s_wires.clone();
        if s_order.len() > 96 {
            rng.shuffle(&mut s_order);
            s_order.truncate(96);
        } else {
            rng.shuffle(&mut s_order);
        }

        for &s0 in &s_order {
            if deps[s0 as usize] >= allow[n + u0] {
                continue;
            }
            let w_val = vals[n + u0].xor(vals[s0 as usize]);
            if w_val.0 == 0 || w_val == old_v || s_map.contains_key(&w_val) {
                continue;
            }
            if tabu.iter().any(|&(ov, nv)| ov == w_val.0 && nv == old_v.0) {
                continue;
            }
            let mut partners = Vec::with_capacity(cons.len());
            partners.push((u0, s0));
            let mut ok = true;
            for &u in &cons[1..] {
                let need = vals[n + u].xor(w_val);
                if let Some(&sp) = s_map.get(&need) {
                    if deps[sp as usize] < allow[n + u] {
                        partners.push((u, sp));
                        continue;
                    }
                }
                ok = false;
                break;
            }
            if !ok {
                continue;
            }
            if let Some((pa, pb, dw)) = find_pair_in_set(w_val, &s_wires, &vals, &deps, &s_map, max_bridge_dep) {
                if partners.iter().all(|&(u, sp)| 1 + dw.max(deps[sp as usize]) <= allow[n + u]) {
                    alt_cands.push((w_val, pa, pb, partners));
                    if alt_cands.len() >= 6 {
                        break;
                    }
                }
            }
        }

        if !alt_cands.is_empty() {
            let pick = &alt_cands[rng.usize_range(alt_cands.len())];
            let (new_v, pa, pb, ref partners) = *pick;
            let mut new_gates = Vec::with_capacity(g + 1);
            let bridge_w = (n + min_cons) as u16;
            let shift_w = |w: u16| -> u16 {
                if (w as usize) >= n + min_cons { w + 1 } else { w }
            };
            for idx in 0..min_cons {
                new_gates.push(circ.gates[idx]);
            }
            let (lo, hi) = if pa < pb { (pa, pb) } else { (pb, pa) };
            new_gates.push((lo, hi));
            for idx in min_cons..g {
                let (a, b) = circ.gates[idx];
                new_gates.push((shift_w(a), shift_w(b)));
            }
            for &(u, sp) in partners {
                let (lo, hi) = if bridge_w < sp { (bridge_w, sp) } else { (sp, bridge_w) };
                new_gates[u + 1] = (lo, hi);
            }
            let new_outs = circ.outputs.iter().map(|&o| shift_w(o)).collect();
            let cand = GxorCircuit { n_inputs: n, gates: new_gates, outputs: new_outs }.prune_and_cse();
            if cand.gates.len() <= g {
                if let Ok(d) = cand.verify(target) {
                    if max_depth.map_or(true, |md| d <= md) {
                        return Some((cand, old_v.0, new_v.0));
                    }
                }
            }
        }
    }
    None
}

/// 24-Thread AVX2 Rust Value-Set Local Search + 1-for-0 + 2-for-1 + 1-for-1 Plateau + Transposition Cycling!
pub fn parallel_valueset_gxor(
    seed_circ: &GxorCircuit,
    target: &Matrix,
    max_depth: Option<usize>,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> (GxorCircuit, usize) {
    let mt = target.transpose();
    let square = target.rows == target.cols;

    let mut init = dag_peephole_rewrite(seed_circ, target, max_depth);
    init = try_1_for_0_sweep(&init, target, max_depth);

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
                let mut rng = Rng::new(seed ^ ((tid as u64 + 41).wrapping_mul(0x517CC1B727220A95)));
                let mut local = gb_ref.lock().unwrap().clone();
                let mut is_t = false;
                let mut stale = 0usize;
                let mut inflated_steps = 0usize;
                let mut tabu: VecDeque<(u128, u128)> = VecDeque::with_capacity(20);

                while start.elapsed() < budget {
                    let gbest_sz = bg_ref.load(Ordering::Relaxed);
                    if local.gates.len() > gbest_sz + 1
                        || (local.gates.len() > gbest_sz && inflated_steps > 35)
                        || stale > 600
                    {
                        local = gb_ref.lock().unwrap().clone();
                        is_t = false;
                        stale = 0;
                        inflated_steps = 0;
                        tabu.clear();
                    }
                    if local.gates.len() > gbest_sz {
                        inflated_steps += 1;
                    } else {
                        inflated_steps = 0;
                    }

                    // Transposition Cycling! Periodically flip C <-> C^T so Value-Set attacks BOTH ends of the DAG!
                    if square && stale > 0 && stale % 120 == 0 {
                        let flipped = local.constructive_transpose();
                        let flip_t = if is_t { t_ref } else { mt_ref };
                        if let Ok(fd) = flipped.verify(flip_t) {
                            if max_depth.map_or(true, |md| fd <= md) {
                                local = flipped;
                                is_t = !is_t;
                                tabu.clear();
                            }
                        }
                    }

                    let cur_t = if is_t { mt_ref } else { t_ref };
                    let old_sz = local.gates.len();

                    // Periodic Hybrid Cone-LNS (every 50 stale steps) to shatter local basins (only for <= 450 gates so O(s^2) stays snappy)!
                    if stale > 0 && stale % 50 == 0 && local.gates.len() <= 450 {
                        if let Some(repaired) = lns_destroy_and_repair_once(&local, cur_t, max_depth, 6, 18, true, hard_dl, &mut rng) {
                            let mut cleaned = try_1_for_0_sweep(&dag_peephole_rewrite(&repaired, cur_t, max_depth), cur_t, max_depth);
                            if let Some(s2) = try_2_for_1_pass(&cleaned, cur_t, max_depth, 32, &mut rng) {
                                cleaned = try_1_for_0_sweep(&s2, cur_t, max_depth);
                            }
                            if cleaned.gates.len() <= old_sz {
                                local = cleaned;
                            }
                        }
                    }

                    // 1. Try 2-for-1 exact gate-pair shrink, then 3-for-2 local cone shrink,
                    //    then occasional +1 inflate-crush escape, then 1-for-1 plateau move!
                    let batch = if old_sz <= 150 { 48 } else { 32 };
                    if let Some(shrunk) = try_2_for_1_pass(&local, cur_t, max_depth, batch, &mut rng) {
                        local = try_1_for_0_sweep(&dag_peephole_rewrite(&shrunk, cur_t, max_depth), cur_t, max_depth);
                    } else if (stale % 7 == 0) && local.gates.len() <= 380 {
                        if let Some(shrunk3) = try_3_for_2_local_cone(&local, cur_t, max_depth, 12, hard_dl, &mut rng) {
                            local = try_1_for_0_sweep(&dag_peephole_rewrite(&shrunk3, cur_t, max_depth), cur_t, max_depth);
                        } else if let Some((mutated, ov, nv)) = try_1_for_1_plateau(&local, cur_t, max_depth, &tabu, &mut rng) {
                            if tabu.len() >= 16 { tabu.pop_front(); }
                            tabu.push_back((ov, nv));
                            local = try_1_for_0_sweep(&mutated, cur_t, max_depth);
                        } else {
                            stale += 5;
                            continue;
                        }
                    } else if stale > 80 && local.gates.len() == gbest_sz && rng.usize_range(33) == 0 {
                        // Controlled +1 Inflate-then-Crush Escape!
                        if let Some(inf) = try_1_for_2_escape(&local, cur_t, max_depth, &mut rng) {
                            local = inf;
                            inflated_steps = 1;
                            tabu.clear();
                        } else {
                            stale += 1;
                        }
                    } else if let Some((mutated, ov, nv)) = try_1_for_1_plateau(&local, cur_t, max_depth, &tabu, &mut rng) {
                        if tabu.len() >= 16 {
                            tabu.pop_front();
                        }
                        tabu.push_back((ov, nv));
                        local = try_1_for_0_sweep(&mutated, cur_t, max_depth);
                        if local.gates.len() == old_sz {
                            // Immediately probe 2-for-1 right after plateau mutation!
                            if let Some(shrunk2) = try_2_for_1_pass(&local, cur_t, max_depth, 24, &mut rng) {
                                local = try_1_for_0_sweep(&shrunk2, cur_t, max_depth);
                            }
                        }
                    } else {
                        stale += 5;
                        continue;
                    }

                    if local.gates.len() < old_sz {
                        stale = 0;
                        let in_m = if is_t { local.constructive_transpose() } else { local.clone() };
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
                        stale += 1;
                        if !is_t && local.gates.len() == gbest_sz {
                            let d = local.depth();
                            let mut guard = gb_ref.lock().unwrap();
                            if local.gates.len() == guard.gates.len() && d < guard.depth() {
                                *guard = local.clone();
                                imp_ref.fetch_add(1, Ordering::Relaxed);
                            }
                        }
                    }
                }
            });
        }
    });

    (global_best.into_inner().unwrap(), improvements.load(Ordering::Relaxed))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_valueset_shrinks_redundant_circuit() {
        // Compute y0 = x0^x1^x2, y1 = x0^x1^x3, y2 = x2^x3 inefficiently (5 gates) -> should shrink to <= 4!
        let m = Matrix {
            rows: 3,
            cols: 4,
            data: vec![
                BitVec(0b0111),
                BitVec(0b1011),
                BitVec(0b1100),
            ],
        };
        // Inefficient 5-gate circuit: t0=x0^x2, t1=t0^x1 (y0), t2=x0^x3, t3=t2^x1 (y1), t4=x2^x3 (y2)
        // Optimal is 4 gates: t0=x0^x1, t1=t0^x2 (y0), t2=t0^x3 (y1), t3=x2^x3 (y2)
        let seed = GxorCircuit {
            n_inputs: 4,
            gates: vec![(0, 2), (4, 1), (0, 3), (6, 1), (2, 3)],
            outputs: vec![5, 7, 8],
        };
        assert!(seed.verify(&m).is_ok());
        let (opt, _) = parallel_valueset_gxor(&seed, &m, None, 2, 1, 777);
        assert!(opt.verify(&m).is_ok());
        assert!(opt.gates.len() <= 4, "expected <= 4 gates, got {}", opt.gates.len());
    }
}
