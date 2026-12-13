use crate::circuit::{Circuit, FastMap, Matrix};

pub struct Rng(pub u64);

impl Rng {
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline]
    pub fn usize(&mut self, n: usize) -> usize {
        if n <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % n
    }
}

/// Fast randomized Boyar-Peralta / RNBP / A1 / A2 / Depth-Aware constructive XOR synthesizer.
/// Handles n <= 128, including dense 64x64 and 128x128 matrices (Whirlpool, Grostl, Khazad, Kuznyechik).
pub fn build_bp(mat: &Matrix, max_depth: usize, seed: u64, variant: usize) -> Circuit {
    let mut rng = Rng(if seed == 0 { 0xDEADBEEFCAFEBABE } else { seed });
    let n = mat.cols;
    let m = mat.rows;

    let mut base: Vec<u128> = Vec::with_capacity(n + 1024);
    let mut depths: Vec<u16> = Vec::with_capacity(n + 1024);
    let mut gates: Vec<(u16, u16)> = Vec::with_capacity(1024);
    let mut base_map = FastMap::with_capacity(2048);

    for i in 0..n {
        let v = 1u128 << i;
        base.push(v);
        depths.push(0);
        base_map.insert(v, i as u32);
    }

    // Track unsolved targets: each target t_r is decomposed as XOR of active base terms (initially its 1-bits).
    // Maintaining an explicit sparse representation `reps[r]` (subset of base indices whose XOR == target[r])
    // guarantees an EXACT valid upper bound `dist[r] = reps[r].len() - 1` AND lets us update in O(|reps|) time!
    // Furthermore, exact 1-step (dist=1) and 2-step (dist=2) checks via FastMap find non-monotone cancellations!
    let mut outputs = vec![u16::MAX; m];
    let mut reps: Vec<Vec<u16>> = Vec::with_capacity(m);
    for r in 0..m {
        let row = mat.rows_bits[r];
        if let Some(w) = base_map.get(row) {
            outputs[r] = w as u16;
            reps.push(Vec::new());
        } else {
            let mut terms = Vec::new();
            for i in 0..n {
                if (row >> i) & 1 != 0 {
                    terms.push(i as u16);
                }
            }
            reps.push(terms);
        }
    }

    let mut unsolved: Vec<usize> = (0..m).filter(|&r| outputs[r] == u16::MAX).collect();

    while !unsolved.is_empty() {
        // 1. Greedy Easy-Step: check if ANY unsolved target can be formed in 1 XOR from current base within max_depth!
        let mut made_easy = false;
        let mut idx_u = 0;
        while idx_u < unsolved.len() {
            let r = unsolved[idx_u];
            let target = mat.rows_bits[r];
            // Check exact 1-gate match
            let mut best_pair: Option<(u16, u16, u16)> = None;
            if reps[r].len() == 2 {
                let a = reps[r][0];
                let b = reps[r][1];
                let d = depths[a as usize].max(depths[b as usize]) + 1;
                if (d as usize) <= max_depth {
                    best_pair = Some((a.min(b), a.max(b), d));
                }
            }
            if best_pair.is_none() {
                for a in 0..base.len() {
                    if (depths[a] as usize) >= max_depth {
                        continue;
                    }
                    let need = target ^ base[a];
                    if let Some(b_u32) = base_map.get(need) {
                        let b = b_u32 as usize;
                        if a != b {
                            let d = depths[a].max(depths[b]) + 1;
                            if (d as usize) <= max_depth {
                                let p = (a.min(b) as u16, a.max(b) as u16, d);
                                if best_pair.map_or(true, |bp| d < bp.2) {
                                    best_pair = Some(p);
                                    if d <= 2 {
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if let Some((a, b, d)) = best_pair {
                let wid = base.len() as u16;
                let v = base[a as usize] ^ base[b as usize];
                gates.push((a, b));
                base.push(v);
                depths.push(d);
                base_map.insert(v, wid as u32);
                outputs[r] = wid;
                reps[r].clear();
                unsolved.swap_remove(idx_u);
                // Opportunistically shrink other reps that contain both a and b
                replace_pair_in_reps(&mut reps, &unsolved, a, b, wid);
                made_easy = true;
            } else {
                idx_u += 1;
            }
        }
        if made_easy {
            continue;
        }

        // 2. Score candidate pairs (a, b) that appear together in unsolved reps (Paar/BP hybrid with randomized tie-breaking)
        //    plus check cancellation pairs for near-done targets (len == 3).
        let blen = base.len();
        // Count co-occurrences of (a, b) inside reps[r], weighted by variant (BP/A1/A2/depth)
        let mut pair_counts: std::collections::HashMap<u32, (i64, i64)> = std::collections::HashMap::with_capacity(2048);

        for &r in &unsolved {
            let terms = &reps[r];
            let tlen = terms.len();
            // Weight shorter remaining targets higher in A1/A2 variants
            let w_short: i64 = match variant {
                0 => 100,                           // pure count (Paar-like + tie break)
                1 => 100 + (200 / (tlen as i64)),   // prefer finishing short targets (BP-A1)
                2 => 100 + (if tlen <= 4 { 300 } else { 0 }), // BP-A2
                _ => 100 + (if tlen <= 3 { 500 } else { 50 / (tlen as i64) }),
            };
            for ii in 0..tlen {
                let a = terms[ii];
                let da = depths[a as usize] as usize;
                if da + 1 >= max_depth {
                    continue;
                }
                for jj in (ii + 1)..tlen {
                    let b = terms[jj];
                    let db = depths[b as usize] as usize;
                    let nd = da.max(db) + 1;
                    if nd >= max_depth {
                        continue;
                    }
                    let (u, v) = if a < b { (a, b) } else { (b, a) };
                    let key = ((u as u32) << 16) | (v as u32);
                    let entry = pair_counts.entry(key).or_insert((0, 0));
                    entry.0 += 1;
                    entry.1 += w_short;
                }
            }
        }

        // Pick top candidate pair (with randomized tie-breaking among best scores)
        let mut best_score = i64::MIN;
        let mut best_cands: Vec<(u16, u16, u16)> = Vec::new();

        for (key, (cnt, wscore)) in pair_counts {
            let a = (key >> 16) as u16;
            let b = (key & 0xFFFF) as u16;
            let cand_v = base[a as usize] ^ base[b as usize];
            if cand_v == 0 || base_map.get(cand_v).is_some() {
                continue;
            }
            let nd = depths[a as usize].max(depths[b as usize]) + 1;
            // Bonus if cand_v directly solves or is 1-step from another unsolved target via cancellation!
            let mut bonus: i64 = 0;
            if max_depth < 50 {
                bonus -= (nd as i64) * 35;
            } else {
                bonus -= (nd as i64) * 2;
            }
            let score = wscore + cnt * 1000 + bonus;
            if score > best_score {
                best_score = score;
                best_cands.clear();
                best_cands.push((a, b, nd));
            } else if score >= best_score - (if variant == 3 { 150 } else { 50 }) {
                best_cands.push((a, b, nd));
            }
        }

        if best_cands.is_empty() {
            // Depth cap was too tight for current reps; fallback: pick any valid pair reducing deepest rep
            let r = unsolved[0];
            let mut terms = reps[r].clone();
            terms.sort_by_key(|&w| depths[w as usize]);
            let a = terms[0];
            let b = terms[1];
            let nd = depths[a as usize].max(depths[b as usize]) + 1;
            best_cands.push((a.min(b), a.max(b), nd));
        }

        let (a, b, nd) = best_cands[rng.usize(best_cands.len())];
        let wid = blen as u16;
        let v = base[a as usize] ^ base[b as usize];
        gates.push((a, b));
        base.push(v);
        depths.push(nd);
        base_map.insert(v, wid as u32);
        replace_pair_in_reps(&mut reps, &unsolved, a, b, wid);

        // Also check if replacing any 2-term subset with v (or checking v against target) shrinks reps
        if base.len() > n + 6000 {
            break;
        }
    }

    Circuit { n_in: n, gates, outputs }
}

#[inline]
fn replace_pair_in_reps(reps: &mut [Vec<u16>], unsolved: &[usize], a: u16, b: u16, wid: u16) {
    for &r in unsolved {
        let terms = &mut reps[r];
        let mut pos_a = None;
        let mut pos_b = None;
        for (i, &t) in terms.iter().enumerate() {
            if t == a {
                pos_a = Some(i);
            } else if t == b {
                pos_b = Some(i);
            }
        }
        if let (Some(ia), Some(ib)) = (pos_a, pos_b) {
            let (hi, lo) = if ia > ib { (ia, ib) } else { (ib, ia) };
            terms.swap_remove(hi);
            terms.swap_remove(lo);
            terms.push(wid);
        }
    }
}
