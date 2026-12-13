use crate::bits::{BitVec, Rng};
use crate::circuit::{GxorCircuit, SxorCircuit};
use crate::gxor_lns::random_topological_reorder;
use crate::matrix::Matrix;
use crate::sxor_lns::{cnot_depth_compact, cnot_peephole};
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SxorObjective {
    MinCnot,
    MinQdepth,
}

/// True Bidirectional Row + Column XZLBZ Reducer (Xiang et al. ToSC 2020 + Yuan et al. ToSC 2024):
/// Reduces M to a permutation matrix P using BOTH:
///   - Row ops `row[t] ^= row[c]`  (LEFT mult by E_{t,c}, peeling a CNOT off the output end)
///   - Col ops `col[c] ^= col[t]`  (RIGHT mult by E_{t,c}, peeling a CNOT off the input start)
/// Because E_{L_p} ... E_{L_1} * M * E_{R_1} ... E_{R_q} = P:
///   P^{-1} * M = E_{sigma(L_1)} ... E_{sigma(L_p)} * E_{R_q} ... E_{R_1}
/// where sigma(i) = col_of_row[i] (row i of P is e_{sigma(i)})!
/// Applying CNOTs [R_1, ..., R_q, sigma(L_p), ..., sigma(L_1)] in order computes P^{-1} * M!
///
/// Key rule: STRICTLY prioritize maximum weight reduction `delta` FIRST (never let delta=1
/// unit creation hijack delta >= 2 cancellations!), breaking ties by maximizing pairwise
/// overlap / 2-step cancellation potential!
pub fn xzlbz_bidirectional_reduce(
    m_init: &Matrix,
    allow_perm: bool,
    use_both_sides: bool,
    top_k_rand: usize,
    gate_cap: Option<usize>,
    deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<SxorCircuit> {
    let n = m_init.rows;
    let mut rows = m_init.data.clone();
    let mut cols: Vec<BitVec> = m_init.transpose().data;
    let mut left_ops: Vec<(u8, u8)> = Vec::with_capacity(n * 4);
    let mut right_ops: Vec<(u8, u8)> = Vec::with_capacity(n * 4);
    let mut total_w: usize = rows.iter().map(|r| r.weight() as usize).sum();

    // Candidate move: (delta, tie_score, is_col, t, c)
    // is_col=false: row[t] ^= row[c] (left op (t, c))
    // is_col=true:  col[c] ^= col[t] (right op (t, c))
    let mut cands: Vec<(i32, i32, bool, u8, u8)> = Vec::with_capacity(n * n * 2);
    let mut steps = 0usize;
    let mut last_op: Option<(bool, u8, u8)> = None;
    let mut min_total_w_seen = total_w;
    let mut stagnant_steps = 0usize;

    while total_w > n {
        if total_w < min_total_w_seen {
            min_total_w_seen = total_w;
            stagnant_steps = 0;
        } else {
            stagnant_steps += 1;
        }
        steps += 1;
        if (steps & 7) == 0 {
            if let Some(dl) = deadline {
                if Instant::now() >= dl {
                    return None;
                }
            }
        }
        if let Some(cap) = gate_cap {
            if left_ops.len() + right_ops.len() >= cap {
                return None;
            }
        }
        if left_ops.len() + right_ops.len() > n * n + 100 {
            return None;
        }

        cands.clear();
        let mut max_delta = i32::MIN;
        let mut bridges: Vec<(i32, i32, bool, u8, u8)> = Vec::new();
        let allow_bridges = stagnant_steps < 6 && (n <= 48 || (n <= 64 && total_w <= 220));

        // 1. Scan all row ops (t, c)
        for t in 0..n {
            let wt = rows[t].weight() as i32;
            if wt <= 1 {
                continue;
            }
            for c in 0..n {
                if t == c || last_op == Some((false, t as u8, c as u8)) {
                    continue;
                }
                let nw = rows[t].xor(rows[c]).weight() as i32;
                let delta = wt - nw;
                if delta > 0 {
                    if delta > max_delta {
                        max_delta = delta;
                    }
                    let unit_pen = if delta == 1 && nw == 1 { -5 } else if nw == 1 { 20 } else { 0 };
                    let tie_score = unit_pen + wt;
                    cands.push((delta, tie_score, false, t as u8, c as u8));
                } else if allow_bridges && delta >= -1 && max_delta <= 1 && (rows[t].0 & rows[c].0).count_ones() >= 2 && bridges.len() < 96 {
                    bridges.push((delta, wt, false, t as u8, c as u8));
                }
            }
        }

        // 2. Scan all col ops: col[c] ^= col[t] => right mult by E_{t,c}
        if use_both_sides {
            for c in 0..n {
                let wc = cols[c].weight() as i32;
                if wc <= 1 {
                    continue;
                }
                for t in 0..n {
                    if t == c || last_op == Some((true, t as u8, c as u8)) {
                        continue;
                    }
                    let nw = cols[c].xor(cols[t]).weight() as i32;
                    let delta = wc - nw;
                    if delta > 0 {
                        if delta > max_delta {
                            max_delta = delta;
                        }
                        let unit_pen = if delta == 1 && nw == 1 { -5 } else if nw == 1 { 20 } else { 0 };
                        let tie_score = unit_pen + wc;
                        cands.push((delta, tie_score, true, t as u8, c as u8));
                    } else if allow_bridges && delta >= -1 && max_delta <= 1 && (cols[c].0 & cols[t].0).count_ones() >= 2 && bridges.len() < 160 {
                        bridges.push((delta, wc, true, t as u8, c as u8));
                    }
                }
            }
        }

        // When no single-step move reduces weight by >= 2, include non-greedy delta=0 / -1 bridge moves!
        if max_delta <= 1 && !bridges.is_empty() {
            rng.shuffle(&mut bridges);
            bridges.truncate(48);
            cands.extend(bridges);
        }

        let mut did_markowitz = false;
        let chosen_opt = if stagnant_steps >= 16 {
            None
        } else if !cands.is_empty() {
            let min_delta_allowed = if max_delta >= 2 {
                if top_k_rand > 2 && rng.usize_range(8) == 0 {
                    max_delta - 1
                } else {
                    max_delta
                }
            } else {
                -1
            };
            cands.retain(|x| x.0 >= min_delta_allowed);

            // True 2-step net weight reduction lookahead (skip on dense n>=64 so restarts stay <20ms!)
            if (n < 64 || total_w <= 220) && !cands.is_empty() {
                let pool_cap = if n >= 64 { 24 } else { 64 };
                if cands.len() > pool_cap {
                    rng.shuffle(&mut cands);
                    cands.truncate(pool_cap);
                }
                for cand in &mut cands {
                    let (d1, _, is_col, t, c) = *cand;
                    let (ti, ci) = (t as usize, c as usize);
                    let mut best2 = 0i32;
                    let mut multi_hits = 0i32;
                    if !is_col {
                        let nr = rows[ti].xor(rows[ci]);
                        let nrw = nr.weight() as i32;
                        for k in 0..n {
                            if k != ti && rows[k].weight() > 1 {
                                let d2 = (rows[k].weight() as i32) - (rows[k].xor(nr).weight() as i32);
                                if d2 > best2 {
                                    best2 = d2;
                                }
                                if d2 >= 2 {
                                    multi_hits += d2;
                                }
                                if nrw > 1 {
                                    let d3 = nrw - (nr.xor(rows[k]).weight() as i32);
                                    if d3 > best2 {
                                        best2 = d3;
                                    }
                                }
                            }
                        }
                    } else {
                        let nc = cols[ci].xor(cols[ti]);
                        let ncw = nc.weight() as i32;
                        for k in 0..n {
                            if k != ci && cols[k].weight() > 1 {
                                let d2 = (cols[k].weight() as i32) - (cols[k].xor(nc).weight() as i32);
                                if d2 > best2 {
                                    best2 = d2;
                                }
                                if d2 >= 2 {
                                    multi_hits += d2;
                                }
                                if ncw > 1 {
                                    let d3 = ncw - (nc.xor(cols[k]).weight() as i32);
                                    if d3 > best2 {
                                        best2 = d3;
                                    }
                                }
                            }
                        }
                    }
                    // For bridge moves (d1 <= 0), require strictly net >= 2 (d1==0 -> best2>=2; d1==-1 -> best2>=3)!
                    let net_2step = if d1 == -1 && best2 < 3 {
                        -10
                    } else if d1 == 0 && best2 < 2 {
                        -10
                    } else {
                        d1 + best2
                    };
                    cand.0 = net_2step;
                    cand.1 = d1 * 100 + multi_hits * 25 + cand.1;
                }
                cands.retain(|x| x.0 > 0);
            }

            if !cands.is_empty() {
                cands.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
                let top_d = cands[0].0;
                let top_s = cands[0].1;
                let tie_cnt = cands.iter().take_while(|x| x.0 == top_d && x.1 == top_s).count();
                let pool = if top_k_rand <= 1 {
                    tie_cnt
                } else if rng.usize_range(5) == 0 {
                    cands.len().min(top_k_rand)
                } else {
                    tie_cnt
                };
                Some(cands[rng.usize_range(pool.max(1))])
            } else {
                None
            }
        } else {
            None
        };

        if let Some((_, _, is_col, t, c)) = chosen_opt {
            last_op = Some((is_col, t, c));
            let (ti, ci) = (t as usize, c as usize);
            if !is_col {
                let old_w = rows[ti].weight() as usize;
                let diff = rows[ci];
                rows[ti] = rows[ti].xor(diff);
                let new_w = rows[ti].weight() as usize;
                total_w = total_w + new_w - old_w;
                let mut m = diff.0;
                while m != 0 {
                    let col_idx = m.trailing_zeros() as usize;
                    cols[col_idx].toggle(ti);
                    m &= m - 1;
                }
                left_ops.push((t, c));
            } else {
                let old_w = cols[ci].weight() as usize;
                let diff = cols[ti];
                cols[ci] = cols[ci].xor(diff);
                let new_w = cols[ci].weight() as usize;
                total_w = total_w + new_w - old_w;
                let mut m = diff.0;
                while m != 0 {
                    let row_idx = m.trailing_zeros() as usize;
                    rows[row_idx].toggle(ci);
                    m &= m - 1;
                }
                right_ops.push((t, c));
            }
        } else {
            // Atomic Schur-Complement Pivot (ZERO oscillation, strict n -> n-1 reduction!):
            // Pick (piv, col) with rows[piv][col]==1, wr>=2, wc>=2 minimizing Markowitz product (wr-1)*(wc-1)+(wr+wc).
            let mut best_pivot: Option<(usize, usize)> = None;
            let mut best_score = usize::MAX;
            for r in 0..n {
                let wr = rows[r].weight() as usize;
                if wr <= 1 {
                    continue;
                }
                let mut m = rows[r].0;
                while m != 0 {
                    let c = m.trailing_zeros() as usize;
                    m &= m - 1;
                    let wc = cols[c].weight() as usize;
                    if wc <= 1 {
                        continue;
                    }
                    let sc = (wr - 1) * (wc - 1) + wr + wc;
                    if sc < best_score || (sc == best_score && rng.usize_range(4) == 0) {
                        best_score = sc;
                        best_pivot = Some((r, c));
                    }
                }
            }
            let Some((piv, col)) = best_pivot else {
                return None;
            };
            // Step 1 (Row sweep): clear column `col` using `piv` -> cols[col] becomes pure e_{piv}!
            let diff = rows[piv];
            for targ in 0..n {
                if targ != piv && rows[targ].get(col) {
                    let old_w = rows[targ].weight() as usize;
                    rows[targ] = rows[targ].xor(diff);
                    let new_w = rows[targ].weight() as usize;
                    total_w = total_w + new_w - old_w;
                    let mut m = diff.0;
                    while m != 0 {
                        let ci = m.trailing_zeros() as usize;
                        cols[ci].toggle(targ);
                        m &= m - 1;
                    }
                    left_ops.push((targ as u8, piv as u8));
                }
            }
            // Step 2 (Zero-fill-in Column sweep): clear remaining 1s in row `piv` using cols[col] (= e_{piv})!
            let mut rmask = rows[piv].0 ^ (1u128 << col);
            while rmask != 0 {
                let j = rmask.trailing_zeros() as usize;
                rmask &= rmask - 1;
                cols[j].toggle(piv);
                rows[piv].toggle(j);
                total_w -= 1;
                right_ops.push((col as u8, j as u8));
            }
            last_op = None;
            stagnant_steps = 0;
            did_markowitz = true;
        }
        let _ = did_markowitz;
    }

    // Now rows[i] == e_{sigma[i]} (permutation matrix P):
    let mut sigma = vec![0u8; n];
    for i in 0..n {
        sigma[i] = rows[i].trailing_zeros() as u8;
    }

    // Build CNOT sequence for P^{-1} * M:
    // First apply right_ops in FORWARD order (R_1, ..., R_q),
    // then left_ops in REVERSE order conjugated by sigma (sigma(L_p), ..., sigma(L_1))!
    let mut cnots: Vec<(u8, u8)> = Vec::with_capacity(left_ops.len() + right_ops.len());
    for &(t, c) in &right_ops {
        cnots.push((t, c));
    }
    for &(t, c) in left_ops.iter().rev() {
        cnots.push((sigma[t as usize], sigma[c as usize]));
    }

    // Wire holding row j of M: in P^{-1} * M, row j of M sits at wire sigma[j]!
    let mut perm = sigma;

    if !allow_perm {
        let mut cur_loc = perm.clone();
        let mut wire_holds = vec![0usize; n];
        for (j, &w) in cur_loc.iter().enumerate() {
            wire_holds[w as usize] = j;
        }
        for i in 0..n {
            let w = cur_loc[i] as usize;
            if w != i {
                cnots.push((i as u8, w as u8));
                cnots.push((w as u8, i as u8));
                cnots.push((i as u8, w as u8));
                let other_j = wire_holds[i];
                wire_holds.swap(i, w);
                cur_loc[i] = i as u8;
                cur_loc[other_j] = w as u8;
            }
        }
        perm = (0..n as u8).collect();
    }

    Some(SxorCircuit { n_wires: n, cnots, perm })
}

/// Wrapper preserving the previous signature used by `sxor_lns.rs` (reducing `a_init = W^{-1}` -> P*W)
pub fn xzlbz_reduce_to_perm(
    a_init: &Matrix,
    allow_perm: bool,
    lookahead: bool,
    top_k_rand: usize,
    gate_cap: Option<usize>,
    rng: &mut Rng,
) -> Option<SxorCircuit> {
    let c = xzlbz_bidirectional_reduce(a_init, allow_perm, lookahead, top_k_rand, gate_cap, None, rng)?;
    Some(c.from_inverse_circuit())
}

/// Bidirectional Row+Col Parallel Layer Packing CNOT Synthesizer (inspired by Shi & Feng ASIACRYPT 2024):
/// Reduces `m_init` to a permutation matrix by packing full parallel disjoint layers of row OR col CNOTs!
/// Strongly prioritizes shrinking maximum row/col weights AND allows delta=0 bridge moves when max_delta <= 1.
pub fn depth_oriented_cnot_construct(
    m_init: &Matrix,
    allow_perm: bool,
    depth_cap: Option<usize>,
    deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<SxorCircuit> {
    let n = m_init.rows;
    let mut rows = m_init.data.clone();
    let mut cols: Vec<BitVec> = m_init.transpose().data;
    let mut left_ops: Vec<(u8, u8)> = Vec::with_capacity(n * 8);
    let mut right_ops: Vec<(u8, u8)> = Vec::with_capacity(n * 8);
    let mut total_w: usize = rows.iter().map(|r| r.weight() as usize).sum();
    let mut layers = 0usize;
    let use_both_sides = rng.usize_range(4) != 0; // 75% bidirectional, 25% row-only diversity

    let mut pairs: Vec<(i32, u8, u8)> = Vec::with_capacity(n * n);

    while total_w > n {
        layers += 1;
        if (layers & 7) == 0 {
            if let Some(dl) = deadline {
                if Instant::now() >= dl {
                    return None;
                }
            }
        }
        if let Some(dcap) = depth_cap {
            if layers > dcap + 2 {
                return None;
            }
        }
        if layers > n * 4 + 32 {
            return None;
        }

        let max_rw = rows.iter().map(|r| r.weight()).max().unwrap_or(1) as i32;
        let max_cw = cols.iter().map(|c| c.weight()).max().unwrap_or(1) as i32;

        // Evaluate choosing a row-layer vs a col-layer: pick side with better greedy parallel packing!
        let try_col = use_both_sides
            && (max_cw > max_rw || (max_cw == max_rw && rng.usize_range(2) == 0));

        let mut used = vec![false; n];
        let mut layer_added = 0usize;

        if !try_col {
            loop {
                pairs.clear();
                let mut best_d = i32::MIN;
                for t in 0..n {
                    if used[t] || rows[t].weight() == 1 {
                        continue;
                    }
                    let wt = rows[t].weight() as i32;
                    for c in 0..n {
                        if used[c] || t == c {
                            continue;
                        }
                        let nw = rows[t].xor(rows[c]).weight() as i32;
                        let delta = wt - nw;
                        if delta > 0 {
                            if delta > best_d {
                                best_d = delta;
                            }
                            let max_bonus = if wt == max_rw { 350 } else if wt + 1 >= max_rw { 150 } else { 0 };
                            let score = delta * 1000 + wt * 60 + max_bonus + (rng.usize_range(45) as i32);
                            pairs.push((score, t as u8, c as u8));
                        } else if delta == 0 && best_d <= 1 && (rows[t].0 & rows[c].0).count_ones() >= 2 && pairs.len() < 48 {
                            let score = 100 + wt * 20 + (rng.usize_range(30) as i32);
                            pairs.push((score, t as u8, c as u8));
                        }
                    }
                }
                if pairs.is_empty() {
                    break;
                }
                pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                let pick = pairs[rng.usize_range(pairs.len().min(3))];
                let (t, c) = (pick.1 as usize, pick.2 as usize);
                used[t] = true;
                used[c] = true;
                let ow = rows[t].weight() as usize;
                let diff = rows[c];
                rows[t] = rows[t].xor(diff);
                let nw = rows[t].weight() as usize;
                total_w = total_w + nw - ow;
                let mut m = diff.0;
                while m != 0 {
                    let ci = m.trailing_zeros() as usize;
                    cols[ci].toggle(t);
                    m &= m - 1;
                }
                left_ops.push((t as u8, c as u8));
                layer_added += 1;
            }
        } else {
            loop {
                pairs.clear();
                let mut best_d = i32::MIN;
                for c in 0..n {
                    if used[c] || cols[c].weight() == 1 {
                        continue;
                    }
                    let wc = cols[c].weight() as i32;
                    for t in 0..n {
                        if used[t] || t == c {
                            continue;
                        }
                        let nw = cols[c].xor(cols[t]).weight() as i32;
                        let delta = wc - nw;
                        if delta > 0 {
                            if delta > best_d {
                                best_d = delta;
                            }
                            let max_bonus = if wc == max_cw { 350 } else if wc + 1 >= max_cw { 150 } else { 0 };
                            let score = delta * 1000 + wc * 60 + max_bonus + (rng.usize_range(45) as i32);
                            pairs.push((score, t as u8, c as u8));
                        } else if delta == 0 && best_d <= 1 && (cols[c].0 & cols[t].0).count_ones() >= 2 && pairs.len() < 48 {
                            let score = 100 + wc * 20 + (rng.usize_range(30) as i32);
                            pairs.push((score, t as u8, c as u8));
                        }
                    }
                }
                if pairs.is_empty() {
                    break;
                }
                pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                let pick = pairs[rng.usize_range(pairs.len().min(3))];
                let (t, c) = (pick.1 as usize, pick.2 as usize);
                used[t] = true;
                used[c] = true;
                let ow = cols[c].weight() as usize;
                let diff = cols[t];
                cols[c] = cols[c].xor(diff);
                let nw = cols[c].weight() as usize;
                total_w = total_w + nw - ow;
                let mut m = diff.0;
                while m != 0 {
                    let ri = m.trailing_zeros() as usize;
                    rows[ri].toggle(c);
                    m &= m - 1;
                }
                right_ops.push((t as u8, c as u8));
                layer_added += 1;
            }
        }

        if layer_added == 0 {
            let mut moved = false;
            for col in 0..n {
                let mut ones = Vec::new();
                for r in 0..n {
                    if rows[r].get(col) {
                        ones.push(r);
                    }
                }
                if ones.len() >= 2 {
                    ones.sort_by_key(|&r| rows[r].weight());
                    let piv = ones[0];
                    let targ = ones[1 + rng.usize_range(ones.len() - 1)];
                    let ow = rows[targ].weight() as usize;
                    let diff = rows[piv];
                    rows[targ] = rows[targ].xor(diff);
                    let nw = rows[targ].weight() as usize;
                    total_w = total_w + nw - ow;
                    let mut m = diff.0;
                    while m != 0 {
                        let ci = m.trailing_zeros() as usize;
                        cols[ci].toggle(targ);
                        m &= m - 1;
                    }
                    left_ops.push((targ as u8, piv as u8));
                    moved = true;
                    break;
                }
            }
            if !moved {
                return None;
            }
        }
    }

    // Reconstruct P^{-1} * M = [right_ops, sigma(rev(left_ops))]
    let mut sigma = vec![0u8; n];
    for i in 0..n {
        sigma[i] = rows[i].trailing_zeros() as u8;
    }
    let mut cnots: Vec<(u8, u8)> = Vec::with_capacity(left_ops.len() + right_ops.len());
    for &(t, c) in &right_ops {
        cnots.push((t, c));
    }
    for &(t, c) in left_ops.iter().rev() {
        cnots.push((sigma[t as usize], sigma[c as usize]));
    }
    let mut perm = sigma;

    if !allow_perm {
        let mut cur_loc = perm.clone();
        let mut wire_holds = vec![0usize; n];
        for (j, &w) in cur_loc.iter().enumerate() {
            wire_holds[w as usize] = j;
        }
        for i in 0..n {
            let w = cur_loc[i] as usize;
            if w != i {
                cnots.push((i as u8, w as u8));
                cnots.push((w as u8, i as u8));
                cnots.push((i as u8, w as u8));
                let other_j = wire_holds[i];
                wire_holds.swap(i, w);
                cur_loc[i] = i as u8;
                cur_loc[other_j] = w as u8;
            }
        }
        perm = (0..n as u8).collect();
    }
    cnots = cnot_depth_compact(&cnot_peephole(&cnots), n);
    Some(SxorCircuit { n_wires: n, cnots, perm })
}

/// Min-Live-Wire-Pressure Topological Order for a g-XOR DAG:
/// Prioritizes ready gates whose operands have remaining_uses == 1 (killing wires early for 1-CNOT in-place reuse!).
fn min_pressure_topological_reorder(circ: &GxorCircuit, rng: &mut Rng) -> GxorCircuit {
    let n = circ.n_inputs;
    let g = circ.gates.len();
    if g <= 2 {
        return circ.clone();
    }
    let mut succs: Vec<Vec<usize>> = vec![Vec::new(); g];
    let mut indeg = vec![0usize; g];
    let mut rem_uses = vec![0usize; n + g];
    let mut is_out = vec![false; n + g];
    for &o in &circ.outputs {
        is_out[o as usize] = true;
    }
    for (k, &(a, b)) in circ.gates.iter().enumerate() {
        rem_uses[a as usize] += 1;
        rem_uses[b as usize] += 1;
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
        // Pick ready gate maximizing dying-operand score (with slight tie randomization)
        let mut best_pos = 0usize;
        let mut best_sc = -1i32;
        for (pos, &k) in ready.iter().enumerate() {
            let (a, b) = circ.gates[k];
            let mut sc = 0i32;
            if rem_uses[a as usize] == 1 && !is_out[a as usize] {
                sc += 10;
            }
            if rem_uses[b as usize] == 1 && !is_out[b as usize] {
                sc += 10;
            }
            if is_out[n + k] {
                sc -= 2; // slightly defer final outputs to keep workspace free
            }
            let r_tie = rng.usize_range(4) as i32;
            if sc * 4 + r_tie > best_sc {
                best_sc = sc * 4 + r_tie;
                best_pos = pos;
            }
        }
        let k = ready.swap_remove(best_pos);
        let (a, b) = circ.gates[k];
        rem_uses[a as usize] = rem_uses[a as usize].saturating_sub(1);
        rem_uses[b as usize] = rem_uses[b as usize].saturating_sub(1);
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
    GxorCircuit { n_inputs: n, gates: new_gates, outputs: new_outputs }
}

/// Dying-Wire In-Place Compiler: converts an arbitrary verified g-XOR circuit for square invertible `target`
/// into a compact zero-ancilla s-XOR (CNOT) circuit across randomized & min-pressure topological orders!
fn compile_gxor_to_sxor_once(
    gcirc_in: &GxorCircuit,
    target: &Matrix,
    allow_perm: bool,
    max_synth_cost: usize,
    deadline: Option<Instant>,
    rng: &mut Rng,
) -> Option<SxorCircuit> {
    let n = target.rows;
    if gcirc_in.n_inputs != n || gcirc_in.outputs.len() != n {
        return None;
    }
    let gcirc = if rng.usize_range(2) == 0 {
        min_pressure_topological_reorder(gcirc_in, rng)
    } else {
        random_topological_reorder(gcirc_in, rng)
    };
    let g = gcirc.gates.len();
    let (vals, _) = gcirc.evaluate();

    // Remaining consumer count for every g-XOR wire (0..n+g)
    let mut rem_uses = vec![0usize; n + g];
    for &(a, b) in &gcirc.gates {
        rem_uses[a as usize] += 1;
        rem_uses[b as usize] += 1;
    }
    let mut is_out_val: Vec<bool> = vec![false; n + g];
    for &o in &gcirc.outputs {
        is_out_val[o as usize] = true;
    }

    // Current invertible basis B[0..n] (initially I_n) and B_inv_t = (B^{-1})^T!
    // Invariant: B[i] . B_inv_t[j] == delta_{i,j} (mod 2).
    // CNOT(t, c): B[t] ^= B[c], B_inv_t[c] ^= B_inv_t[t].
    let mut basis: Vec<BitVec> = (0..n).map(BitVec::unit).collect();
    let mut b_inv_t: Vec<BitVec> = (0..n).map(BitVec::unit).collect();
    let mut wire_gnode: Vec<Option<usize>> = (0..n).map(Some).collect();
    let mut val_to_wire: HashMap<BitVec, usize> = HashMap::with_capacity(n * 2);
    for i in 0..n {
        val_to_wire.insert(basis[i], i);
    }

    let mut cnots: Vec<(u8, u8)> = Vec::with_capacity(g + n * 2);

    let apply_cnot = |t: usize,
                      c: usize,
                      basis: &mut Vec<BitVec>,
                      b_inv_t: &mut Vec<BitVec>,
                      val_to_wire: &mut HashMap<BitVec, usize>,
                      cnots: &mut Vec<(u8, u8)>| {
        if val_to_wire.get(&basis[t]) == Some(&t) {
            val_to_wire.remove(&basis[t]);
        }
        basis[t] = basis[t].xor(basis[c]);
        b_inv_t[c] = b_inv_t[c].xor(b_inv_t[t]);
        val_to_wire.insert(basis[t], t);
        cnots.push((t as u8, c as u8));
    };

    for k in 0..g {
        let (a, b) = gcirc.gates[k];
        let (au, bu) = (a as usize, b as usize);
        let target_v = vals[n + k];
        rem_uses[au] = rem_uses[au].saturating_sub(1);
        rem_uses[bu] = rem_uses[bu].saturating_sub(1);

        if let Some(&existing_w) = val_to_wire.get(&target_v) {
            wire_gnode[existing_w] = Some(n + k);
            continue;
        }

        // Case 1: Both operands currently in registers, and one is dead (not a final output)!
        if let (Some(&wa), Some(&wb)) = (val_to_wire.get(&vals[au]), val_to_wire.get(&vals[bu])) {
            if wa != wb {
                let a_dead = rem_uses[au] == 0 && !is_out_val[au];
                let b_dead = rem_uses[bu] == 0 && !is_out_val[bu];
                if a_dead && (!b_dead || rng.usize_range(2) == 0) {
                    apply_cnot(wa, wb, &mut basis, &mut b_inv_t, &mut val_to_wire, &mut cnots);
                    wire_gnode[wa] = Some(n + k);
                    continue;
                } else if b_dead {
                    apply_cnot(wb, wa, &mut basis, &mut b_inv_t, &mut val_to_wire, &mut cnots);
                    wire_gnode[wb] = Some(n + k);
                    continue;
                }
            }
        }

        // Case 2: Synthesize target_v into ANY dead wire w_dead that participates in target_v's expansion in B!
        let mut coeffs: Vec<usize> = Vec::new();
        for j in 0..n {
            if ((target_v.0 & b_inv_t[j].0).count_ones() & 1) == 1 {
                coeffs.push(j);
            }
        }
        if !coeffs.is_empty() && coeffs.len() - 1 <= max_synth_cost {
            let mut dead_cands: Vec<usize> = Vec::new();
            for &j in &coeffs {
                let is_dead = match wire_gnode[j] {
                    None => true,
                    Some(gn) => rem_uses[gn] == 0 && !is_out_val[gn],
                };
                if is_dead {
                    dead_cands.push(j);
                }
            }
            if !dead_cands.is_empty() {
                let wd = dead_cands[rng.usize_range(dead_cands.len())];
                for &j in &coeffs {
                    if j != wd {
                        apply_cnot(wd, j, &mut basis, &mut b_inv_t, &mut val_to_wire, &mut cnots);
                    }
                }
                wire_gnode[wd] = Some(n + k);
            }
        }
    }

    // Residual transform R = target * B_final^{-1} (so R * B_final == target!)
    // Since b_inv_t[j] is column j of B_final^{-1}, R[i][j] = popcnt(target.data[i] & b_inv_t[j]) % 2!
    let mut rem_rows = vec![BitVec::ZERO; n];
    for i in 0..n {
        let trow = target.data[i].0;
        let mut rv = BitVec::ZERO;
        for j in 0..n {
            if ((trow & b_inv_t[j].0).count_ones() & 1) == 1 {
                rv.set(j);
            }
        }
        rem_rows[i] = rv;
    }
    let rem_mat = Matrix { rows: n, cols: n, data: rem_rows };
    let tail = xzlbz_bidirectional_reduce(&rem_mat, allow_perm, true, 2, None, deadline, rng)?;
    cnots.extend_from_slice(&tail.cnots);
    let cnots = cnot_peephole(&cnots);
    let mut cand = SxorCircuit {
        n_wires: n,
        cnots,
        perm: (0..n as u8).collect(),
    };
    let (_, perm) = cand.verify(target, allow_perm).ok()?;
    cand.perm = perm;
    Some(cand)
}

/// 24-Thread Dying-Wire g-XOR -> s-XOR Compiler across both C (for M) and C^T (for M^T)!
pub fn parallel_convert_gxor_to_sxor(
    gcirc: &GxorCircuit,
    target: &Matrix,
    allow_perm: bool,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> SxorCircuit {
    let gcirc_t = gcirc.constructive_transpose();
    let mt = target.transpose();
    let best_len = AtomicUsize::new(usize::MAX);
    let best_circ: Mutex<Option<SxorCircuit>> = Mutex::new(None);
    let start = Instant::now();
    let budget = Duration::from_secs(seconds);
    let dl = Some(start + budget);

    std::thread::scope(|s| {
        for tid in 0..threads {
            let gc_ref = gcirc;
            let gct_ref = &gcirc_t;
            let t_ref = target;
            let mt_ref = &mt;
            let bl_ref = &best_len;
            let bc_ref = &best_circ;
            let use_t = (tid % 2) == 1;

            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 73).wrapping_mul(0xD1B54A32D192ED03)));
                let mut iter = 0usize;
                while start.elapsed() < budget || bl_ref.load(Ordering::Relaxed) == usize::MAX {
                    if start.elapsed() > budget.saturating_mul(2) && bl_ref.load(Ordering::Relaxed) == usize::MAX {
                        break;
                    }
                    iter += 1;
                    let max_cost = 1 + ((iter + tid) % 5);
                    let run_dl = if bl_ref.load(Ordering::Relaxed) < usize::MAX { dl } else { Some(start + budget.saturating_mul(2)) };
                    let res = if !use_t {
                        compile_gxor_to_sxor_once(gc_ref, t_ref, allow_perm, max_cost, run_dl, &mut rng)
                    } else {
                        compile_gxor_to_sxor_once(gct_ref, mt_ref, allow_perm, max_cost, run_dl, &mut rng)
                            .map(|c| c.from_transpose_circuit())
                    };
                    if let Some(mut c) = res {
                        if let Ok((qd, perm)) = c.verify(t_ref, allow_perm) {
                            c.perm = perm;
                            if c.cnots.len() <= bl_ref.load(Ordering::Relaxed) {
                                let mut guard = bc_ref.lock().unwrap();
                                let better = match guard.as_ref() {
                                    None => true,
                                    Some(prev) => {
                                        c.cnots.len() < prev.cnots.len()
                                            || (c.cnots.len() == prev.cnots.len() && qd < prev.qdepth())
                                    }
                                };
                                if better {
                                    bl_ref.store(c.cnots.len(), Ordering::Relaxed);
                                    *guard = Some(c);
                                }
                            }
                        }
                    }
                    if start.elapsed() >= budget && bl_ref.load(Ordering::Relaxed) < usize::MAX {
                        break;
                    }
                }
            });
        }
    });

    best_circ.into_inner().unwrap().expect("convert-gxor-to-sxor failed")
}

/// Engine 1 Parallel 24-Thread Zero-Ancilla CNOT (s-XOR) Constructor across ALL FOUR dual forms!
pub fn parallel_construct_sxor(
    m: &Matrix,
    allow_perm: bool,
    obj: SxorObjective,
    threads: usize,
    seconds: u64,
    seed: u64,
) -> SxorCircuit {
    let minv = m.invert().expect("matrix must be invertible for s-XOR");
    let mt = m.transpose();
    let minvt = minv.transpose();

    // Direct 4 dual targets {M, M^{-1}, M^T, M^{-T}}
    let targets_direct = [m, &minv, &mt, &minvt];

    let best_metric = AtomicUsize::new(usize::MAX);
    let best_circ: Mutex<Option<SxorCircuit>> = Mutex::new(None);
    let start = Instant::now();
    let budget = Duration::from_secs(seconds);
    let hard_dl = start + budget;

    std::thread::scope(|s| {
        for tid in 0..threads {
            let m_ref = m;
            let bm_ref = &best_metric;
            let bc_ref = &best_circ;
            // Weight threads heavily toward the sparser forms (M and M^T when M is sparser than M^-1!)
            let form_idx = if m.direct_xor() <= minv.direct_xor() {
                match tid % 6 {
                    0 | 1 => 0, // M
                    2 | 3 => 2, // M^T
                    4 => 1,     // M^{-1}
                    _ => 3,     // M^{-T}
                }
            } else {
                match tid % 6 {
                    0 | 1 => 1,
                    2 | 3 => 3,
                    4 => 0,
                    _ => 2,
                }
            };
            let direct_mat = targets_direct[form_idx];

            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 13).wrapping_mul(0xBF58476D1CE4E5B9)));
                let mut iter = 0usize;
                while start.elapsed() < budget || bm_ref.load(Ordering::Relaxed) == usize::MAX {
                    iter += 1;
                    let cur_bm = bm_ref.load(Ordering::Relaxed);
                    let dl_opt = if cur_bm < usize::MAX { Some(hard_dl) } else { None };
                    let raw_opt = match obj {
                        SxorObjective::MinCnot => {
                            let both = (iter + tid) % 3 != 0; // 2/3 bidirectional row+col, 1/3 row-only
                            let top_k = 1 + ((iter + tid) % 4);
                            let cap = if cur_bm < usize::MAX { Some(cur_bm + 2) } else { None };
                            xzlbz_bidirectional_reduce(direct_mat, allow_perm, both, top_k, cap, dl_opt, &mut rng)
                        }
                        SxorObjective::MinQdepth => {
                            let dcap = if cur_bm < usize::MAX { Some(cur_bm) } else { None };
                            depth_oriented_cnot_construct(direct_mat, allow_perm, dcap, dl_opt, &mut rng)
                        }
                    };

                    if let Some(raw) = raw_opt {
                        let mapped = match form_idx {
                            0 => raw,
                            1 => raw.from_inverse_circuit(),
                            2 => raw.from_transpose_circuit(),
                            _ => raw.from_inv_transpose_circuit(),
                        };
                        if let Ok((qd, perm)) = mapped.verify(m_ref, allow_perm) {
                            let mut c = mapped;
                            c.perm = perm;
                            let primary = match obj {
                                SxorObjective::MinCnot => c.cnots.len(),
                                SxorObjective::MinQdepth => qd,
                            };
                            if primary <= bm_ref.load(Ordering::Relaxed) {
                                let mut guard = bc_ref.lock().unwrap();
                                let better = match guard.as_ref() {
                                    None => true,
                                    Some(prev) => match obj {
                                        SxorObjective::MinCnot => {
                                            c.cnots.len() < prev.cnots.len()
                                                || (c.cnots.len() == prev.cnots.len() && qd < prev.qdepth())
                                        }
                                        SxorObjective::MinQdepth => {
                                            qd < prev.qdepth()
                                                || (qd == prev.qdepth() && c.cnots.len() < prev.cnots.len())
                                        }
                                    },
                                };
                                if better {
                                    bm_ref.store(primary, Ordering::Relaxed);
                                    *guard = Some(c);
                                }
                            }
                        }
                    }
                    if start.elapsed() >= budget && bm_ref.load(Ordering::Relaxed) < usize::MAX {
                        break;
                    }
                }
            });
        }
    });

    best_circ.into_inner().unwrap().expect("s-XOR construction failed")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bidirectional_xzlbz_exact_and_perm() {
        let cnots = vec![
            (1, 0), (2, 1), (3, 2), (4, 3), (5, 4), (6, 5), (7, 6),
            (0, 7), (2, 5), (4, 1), (6, 3), (7, 2), (1, 6), (3, 0),
            (5, 2), (0, 4),
        ];
        let sc = SxorCircuit { n_wires: 8, cnots, perm: (0..8).collect() };
        let (rows, _, _) = sc.evaluate();
        let m = Matrix { rows: 8, cols: 8, data: rows };
        let mut rng = Rng::new(12345);
        for both in [false, true] {
            let c_perm = xzlbz_bidirectional_reduce(&m, true, both, 2, None, None, &mut rng).unwrap();
            assert!(c_perm.verify(&m, true).is_ok());
            let c_exact = xzlbz_bidirectional_reduce(&m, false, both, 2, None, None, &mut rng).unwrap();
            assert!(c_exact.verify(&m, false).is_ok());
        }
        let c_qd = depth_oriented_cnot_construct(&m, true, None, None, &mut rng).unwrap();
        assert!(c_qd.verify(&m, true).is_ok());
    }

    #[test]
    fn test_convert_gxor_to_sxor() {
        let cnots = vec![
            (1, 0), (2, 1), (3, 2), (4, 3), (5, 4), (6, 5), (7, 6),
            (0, 7), (2, 5), (4, 1), (6, 3), (7, 2),
        ];
        let sc = SxorCircuit { n_wires: 8, cnots: cnots.clone(), perm: (0..8).collect() };
        let (rows, _, _) = sc.evaluate();
        let m = Matrix { rows: 8, cols: 8, data: rows };
        let mut g_gates = Vec::new();
        let mut cur: Vec<u16> = (0..8).collect();
        for &(t, c) in &cnots {
            let nw = (8 + g_gates.len()) as u16;
            g_gates.push((cur[t as usize], cur[c as usize]));
            cur[t as usize] = nw;
        }
        let gc = GxorCircuit { n_inputs: 8, gates: g_gates, outputs: cur };
        assert!(gc.verify(&m).is_ok());
        let converted = parallel_convert_gxor_to_sxor(&gc, &m, true, 2, 1, 999);
        assert!(converted.verify(&m, true).is_ok());
        assert!(converted.cnots.len() <= 14, "expected <= 14 CNOTs, got {}", converted.cnots.len());
    }
}
