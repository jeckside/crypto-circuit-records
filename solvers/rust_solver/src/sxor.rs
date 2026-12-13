use crate::circuit::{transpose_matrix, Matrix};
use crate::constructive::Rng;
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

/// Invert an n x n binary matrix over F_2 using Gauss-Jordan elimination.
pub fn invert_matrix_f2(mat: &Matrix) -> Option<Matrix> {
    if mat.rows != mat.cols {
        return None;
    }
    let n = mat.rows;
    let mut a = mat.rows_bits.clone();
    let mut inv: Vec<u128> = (0..n).map(|i| 1u128 << i).collect();

    for col in 0..n {
        let bit = 1u128 << col;
        let mut piv = None;
        for r in col..n {
            if (a[r] & bit) != 0 {
                piv = Some(r);
                break;
            }
        }
        let p = piv?;
        a.swap(col, p);
        inv.swap(col, p);
        let ar = a[col];
        let ir = inv[col];
        for r in 0..n {
            if r != col && (a[r] & bit) != 0 {
                a[r] ^= ar;
                inv[r] ^= ir;
            }
        }
    }
    Some(Matrix {
        rows: n,
        cols: n,
        rows_bits: inv,
    })
}

/// Verify an s-XOR sequence: ops are (dst, src) meaning x[dst] ^= x[src], followed by bijection perm y[r] = x[perm[r]].
pub fn verify_sxor(mat: &Matrix, ops: &[(u16, u16)], perm: &[u16]) -> Result<usize, String> {
    let n = mat.rows;
    let mut regs: Vec<u128> = (0..n).map(|i| 1u128 << i).collect();
    let mut depths = vec![0usize; n];
    for &(dst, src) in ops {
        let d = dst as usize;
        let s = src as usize;
        if d >= n || s >= n || d == s {
            return Err(format!("Bad s-XOR op ({}, {})", d, s));
        }
        regs[d] ^= regs[s];
        depths[d] = depths[d].max(depths[s]) + 1;
    }
    if perm.len() != n {
        return Err("Bad perm len".into());
    }
    let mut used = vec![false; n];
    let mut max_d = 0;
    for r in 0..n {
        let ri = perm[r] as usize;
        if ri >= n || used[ri] {
            return Err("Non-bijective perm".into());
        }
        used[ri] = true;
        if regs[ri] != mat.rows_bits[r] {
            return Err(format!("Row {} mismatch in s-XOR", r));
        }
        max_d = max_d.max(depths[ri]);
    }
    Ok(max_d)
}

/// Convert an elimination sequence on M (which reduces rows of M to a permutation of I)
/// into a forward s-XOR program for M, or from M^-1 / M^T / (M^-1)^T into M!
///
/// Algebra:
///   Suppose row operations `E_k ... E_1 M = P` (permutation matrix: row r of E_k..E_1 M is e_{p[r]}).
///   Each `E_t = (i, j)` replaces row_i <- row_i ^ row_j.
///   Then `M = E_1^{-1} ... E_k^{-1} P = E_1 ... E_k P`.
///   Wait: applying `x[i] ^= x[j]` on a vector x computes `E_{i,j} x`!
///   So to compute `y = M x = E_1 ... E_k (P x)`:
///     Let `z_r = x_{p[r]}` (we don't copy; we relabel registers! Initially reg `p[r]` holds `x_{p[r]}`).
///     Applying `E_t = (i, j)` in REVERSE order (`t = k..1`) on registers mapped through `p`:
///       `reg[p[i]] ^= reg[p[j]]`!
///     After all `k` ops, `reg[p[r]]` holds `(M x)_r`! So `y_r = reg[p[r]]`!
///   And for `M^T`:
///     If `E_k ... E_1 M^T = P`, then `M^T = E_1 ... E_k P`, so `M = P^T E_k^T ... E_1^T`!
///     Since `(E_{i,j})^T = E_{j,i}`, applying `reg[j] ^= reg[i]` in FORWARD order `t = 1..k`
///     yields `P M x`, so `y_r = reg[q[r]]` where `q = p^{-1}`!
fn reduce_rows_greedy_rand(mat: &Matrix, rng: &mut Rng, mode: usize) -> Option<(Vec<(u16, u16)>, Vec<u16>)> {
    let n = mat.rows;
    let mut rows = mat.rows_bits.clone();
    let mut ops: Vec<(u16, u16)> = Vec::with_capacity(n * 6);

    loop {
        let mut total_wt = 0u32;
        for &r in &rows {
            total_wt += r.count_ones();
        }
        if total_wt == n as u32 {
            // Every row has weight 1 -> permutation of identity!
            let mut perm = vec![0u16; n];
            for r in 0..n {
                perm[r] = rows[r].trailing_zeros() as u16;
            }
            return Some((ops, perm));
        }

        // Find best row operation (i, j): row[i] ^= row[j] reducing total Hamming weight!
        // Lookahead-1 or lookahead-2 (Xiang-Zeng-Lin style): score = delta_w + tie-break
        let mut best_score: i32 = i32::MIN;
        let mut best_raw_gain: i32 = i32::MIN;
        let mut cands: Vec<(u16, u16)> = Vec::new();

        for i in 0..n {
            let ri = rows[i];
            let wi = ri.count_ones() as i32;
            if wi <= 1 {
                continue;
            }
            for j in 0..n {
                if i == j {
                    continue;
                }
                let rj = rows[j];
                let nw = (ri ^ rj).count_ones() as i32;
                let gain = wi - nw;
                if gain <= 0 {
                    continue;
                }
                if gain > best_raw_gain {
                    best_raw_gain = gain;
                }
                let mut score = gain * 100;
                if nw == 1 {
                    score += 60;
                } else if mode == 1 && nw == 2 {
                    score += 20;
                } else if mode == 2 {
                    score += (rj.count_ones() as i32) * 3;
                }
                if score > best_score {
                    best_score = score;
                    cands.clear();
                    cands.push((i as u16, j as u16));
                } else if score >= best_score - (if mode == 3 { 100 } else { 0 }) {
                    cands.push((i as u16, j as u16));
                }
            }
        }

        if cands.is_empty() || best_raw_gain <= 0 {
            // Xiang-Zeng-Lin pivot-column fallback: pick a column with >=2 ones and fewest total ones,
            // choose the lightest row with a 1 in that column as pivot, and eliminate one other row in that column!
            let mut best_col = None;
            let mut best_col_cnt = usize::MAX;
            for col in 0..n {
                let bit = 1u128 << col;
                let cnt = rows.iter().filter(|&&r| (r & bit) != 0).count();
                if cnt >= 2 && cnt < best_col_cnt {
                    best_col_cnt = cnt;
                    best_col = Some(col);
                }
            }
            let col = best_col?;
            let bit = 1u128 << col;
            let mut col_rows: Vec<usize> = (0..n).filter(|&r| (rows[r] & bit) != 0).collect();
            col_rows.sort_by_key(|&r| rows[r].count_ones());
            let piv = col_rows[0];
            let target = col_rows[1 + rng.usize(col_rows.len() - 1)];
            rows[target] ^= rows[piv];
            ops.push((target as u16, piv as u16));
            if ops.len() > n * 16 {
                return None;
            }
            continue;
        }
        let (i, j) = cands[rng.usize(cands.len())];
        rows[i as usize] ^= rows[j as usize];
        ops.push((i, j));
        if ops.len() > n * 16 {
            return None;
        }
    }
}

/// Local window peephole optimizer on an s-XOR sequence:
/// Uses standard elementary matrix commutation & triangle identities over GL(n, F_2):
///   - E(a,b) E(a,b) = I (cancellation: -2 gates)
///   - E(a,b) E(c,d) = E(c,d) E(a,b) when a!=d and c!=b (commutation!)
///   - E(a,b) E(b,c) = E(b,c) E(a,b) E(a,c) (triangle rule -> also reverse: 3->2!)
fn peephole_sxor(ops: &[(u16, u16)], perm: &[u16], mat: &Matrix, rng: &mut Rng, steps: usize) -> (Vec<(u16, u16)>, Vec<u16>) {
    let mut cur = ops.to_vec();
    let mut cur_perm = perm.to_vec();

    // Quick reduction pass: slide any op (a,b) right past commuting ops to cancel identical (a,b)
    // or collapse triangle E(a,b) E(a,c) E(b,c) -> E(b,c) E(a,b) (-1 gate!)
    let mut improved = true;
    while improved {
        improved = false;
        // Pass 1: try sliding op[i] forward past commuting ops to merge with identical op[j] or triangle
        let mut i = 0;
        while i < cur.len() {
            let (a, b) = cur[i];
            let mut j = i + 1;
            let mut done = false;
            while j < cur.len() {
                let (c, d) = cur[j];
                if a == c && b == d {
                    // Cancel both!
                    cur.remove(j);
                    cur.remove(i);
                    improved = true;
                    done = true;
                    break;
                }
                // Check commutation: E(a,b) and E(c,d) commute iff a != d && b != c
                if a != d && b != c {
                    j += 1;
                } else {
                    break;
                }
            }
            if !done {
                i += 1;
            }
        }
    }

    // Also try randomized local window re-synthesis on segments of length L = 8..22!
    let n = mat.rows;
    let mut best_ops = cur.clone();
    let mut best_perm = cur_perm.clone();

    for _ in 0..steps {
        if cur.len() < 10 {
            break;
        }
        let wlen = 8 + rng.usize(16.min(cur.len() - 7));
        let start = rng.usize(cur.len() - wlen + 1);
        // Compute exact matrix of segment cur[start..start+wlen]
        let mut seg_rows: Vec<u128> = (0..n).map(|i| 1u128 << i).collect();
        for &(dst, src) in &cur[start..start + wlen] {
            seg_rows[dst as usize] ^= seg_rows[src as usize];
        }
        let seg_mat = Matrix {
            rows: n,
            cols: n,
            rows_bits: seg_rows,
        };
        // Try reducing seg_mat back to identity (requiring perm == identity OR propagating perm!)
        let rmode = rng.usize(4);
        if let Some((red_ops, seg_perm)) = reduce_rows_greedy_rand(&seg_mat, rng, rmode) {
            if red_ops.len() < wlen {
                // Reconstruct forward ops for seg_mat:
                // E_k ... E_1 seg_mat = P -> seg_mat = E_1 ... E_k P
                // With perm propagation: apply P to the rest of the suffix!
                let mut inv_p = vec![0usize; n];
                for r in 0..n {
                    inv_p[seg_perm[r] as usize] = r;
                }
                // Forward ops: reg[seg_perm[i]] ^= reg[seg_perm[j]] in reverse order of red_ops
                let mut new_seg: Vec<(u16, u16)> = Vec::with_capacity(red_ops.len());
                for &(i, j) in red_ops.iter().rev() {
                    new_seg.push((seg_perm[i as usize], seg_perm[j as usize]));
                }
                // After new_seg, reg[seg_perm[r]] holds old reg[r]!
                // So in suffix ops, every register index r becomes seg_perm[r]!
                let mut cand = Vec::with_capacity(cur.len() - wlen + new_seg.len());
                cand.extend_from_slice(&cur[..start]);
                cand.extend_from_slice(&new_seg);
                for &(dst, src) in &cur[start + wlen..] {
                    cand.push((seg_perm[dst as usize], seg_perm[src as usize]));
                }
                let cand_perm: Vec<u16> = cur_perm.iter().map(|&r| seg_perm[r as usize]).collect();
                if verify_sxor(mat, &cand, &cand_perm).is_ok() && cand.len() < best_ops.len() {
                    cur = cand.clone();
                    cur_perm = cand_perm.clone();
                    best_ops = cand;
                    best_perm = cand_perm;
                }
            }
        }
    }

    (best_ops, best_perm)
}

fn save_sxor(ops: &[(u16, u16)], perm: &[u16], depth: usize, path: &Path, comment: &str) -> Result<(), String> {
    let mut out = String::new();
    out.push_str(&format!("# {}\n", comment));
    out.push_str(&format!("# model=s-XOR n={} gates={} depth={}\n", perm.len(), ops.len(), depth));
    for &(dst, src) in ops {
        out.push_str(&format!("x{} ^= x{}\n", dst, src));
    }
    for (r, &ri) in perm.iter().enumerate() {
        out.push_str(&format!("y{} = x{}\n", r, ri));
    }
    if let Some(p) = path.parent() {
        let _ = fs::create_dir_all(p);
    }
    fs::write(path, out).map_err(|e| e.to_string())
}

pub fn run_parallel_sxor(mat: Arc<Matrix>, out_path: &Path, dur: Duration, threads: usize) {
    let mat_t = Arc::new(transpose_matrix(&mat));
    let mat_inv = invert_matrix_f2(&mat).map(Arc::new);
    let mat_inv_t = mat_inv.as_ref().map(|m| Arc::new(transpose_matrix(m)));

    let best: Arc<Mutex<Option<(Vec<(u16, u16)>, Vec<u16>, usize)>>> = Arc::new(Mutex::new(None));
    let stop = Arc::new(AtomicBool::new(false));
    let trials = Arc::new(AtomicUsize::new(0));
    let t0 = Instant::now();

    let mut handles = Vec::new();
    for tid in 0..threads {
        let mat_c = Arc::clone(&mat);
        let mat_tc = Arc::clone(&mat_t);
        let mat_ic = mat_inv.clone();
        let mat_itc = mat_inv_t.clone();
        let best_c = Arc::clone(&best);
        let stop_c = Arc::clone(&stop);
        let trials_c = Arc::clone(&trials);

        handles.push(thread::spawn(move || {
            let mut rng = Rng(0xA5A5_1234_5678_9ABCu64 ^ ((tid as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)));
            while !stop_c.load(Ordering::Relaxed) {
                let k = trials_c.fetch_add(1, Ordering::Relaxed);
                let form = k % 4;
                let mode = (k / 4) % 4;

                let cand: Option<(Vec<(u16, u16)>, Vec<u16>)> = match form {
                    0 => {
                        // Reduce M -> forward ops on M
                        reduce_rows_greedy_rand(&mat_c, &mut rng, mode).map(|(red, p)| {
                            let fwd: Vec<(u16, u16)> = red.iter().rev().map(|&(i, j)| (p[i as usize], p[j as usize])).collect();
                            (fwd, p)
                        })
                    }
                    1 => {
                        // Reduce M^T -> dual ops on M!
                        // E_k..E_1 M^T = P => M = P^T E_k^T .. E_1^T; apply (j, i) in forward order 1..k, then y[r] = reg[q[r]]
                        reduce_rows_greedy_rand(&mat_tc, &mut rng, mode).map(|(red, p)| {
                            let n = mat_c.rows;
                            let mut q = vec![0u16; n];
                            for r in 0..n {
                                q[p[r] as usize] = r as u16;
                            }
                            let fwd: Vec<(u16, u16)> = red.iter().map(|&(i, j)| (j, i)).collect();
                            (fwd, q)
                        })
                    }
                    2 => {
                        // Reduce M^-1: E_k..E_1 M^-1 = P => P^-1 E_k..E_1 = M!
                        // Forward ops are literally E_1..E_k in FORWARD order, and y[r] = reg[q[r]] where q = p^-1!
                        mat_ic.as_ref().and_then(|mi| {
                            reduce_rows_greedy_rand(mi, &mut rng, mode).map(|(red, p)| {
                                let n = mat_c.rows;
                                let mut q = vec![0u16; n];
                                for r in 0..n {
                                    q[p[r] as usize] = r as u16;
                                }
                                (red, q)
                            })
                        })
                    }
                    _ => {
                        // Reduce (M^-1)^T: E_k..E_1 (M^-1)^T = P => M^-1 = P^T E_k^T..E_1^T => M = E_1^T..E_k^T P
                        mat_itc.as_ref().and_then(|mit| {
                            reduce_rows_greedy_rand(mit, &mut rng, mode).map(|(red, p)| {
                                let fwd: Vec<(u16, u16)> = red.iter().rev().map(|&(i, j)| (p[j as usize], p[i as usize])).collect();
                                (fwd, p)
                            })
                        })
                    }
                };

                if let Some((ops0, perm0)) = cand {
                    if verify_sxor(&mat_c, &ops0, &perm0).is_ok() {
                        let (ops, perm) = peephole_sxor(&ops0, &perm0, &mat_c, &mut rng, 40);
                        if let Ok(d) = verify_sxor(&mat_c, &ops, &perm) {
                            let mut g = best_c.lock().unwrap();
                            let better = match &*g {
                                None => true,
                                Some((bo, _, bd)) => (ops.len(), d) < (bo.len(), *bd),
                            };
                            if better {
                                println!(
                                    "[s-XOR t={:.2}s trials={} form={}] NEW BEST {}@{}",
                                    t0.elapsed().as_secs_f64(),
                                    k,
                                    form,
                                    ops.len(),
                                    d
                                );
                                *g = Some((ops, perm, d));
                            }
                        }
                    }
                }
            }
        }));
    }

    thread::sleep(dur);
    stop.store(true, Ordering::Relaxed);
    for h in handles {
        h.join().unwrap();
    }

    let g = best.lock().unwrap();
    if let Some((ops, perm, _d)) = &*g {
        let d_check = verify_sxor(&mat, ops, perm).expect("final s-XOR verify");
        save_sxor(ops, perm, d_check, out_path, &format!("s-XOR {}@{}", ops.len(), d_check)).expect("save sxor");
        println!("DONE s-XOR: {}@{} (trials={}) -> {}", ops.len(), d_check, trials.load(Ordering::Relaxed), out_path.display());
    } else {
        eprintln!("No valid s-XOR found!");
    }
}
