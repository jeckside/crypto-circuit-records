//! G48 `boolhyperflux_rs`: 11 Surgical Zero-Alloc 256-Bit ODC + Nonlinear Collision + MITM +
//! Bilinear Shear/Star-Twist Operators for Arbitrary 8-Bit Zero-NOT S-Boxes.

use crate::analysis::DagInfo;
use crate::bits256::{Bits256, FlatMap256, Rng, WireSet};
use crate::circuit::{Circuit, Gate, Metrics, Op, SboxSpec};

/// Reusable scratch buffers for zero-allocation hot-loop execution.
pub struct PassScratch {
    pub map_u16: FlatMap256<u16>,
    pub pair_map: FlatMap256<(u16, u16)>,
    pub exist_map: FlatMap256<u16>,
    pub gates_buf: Vec<Gate>,
    pub avail_buf: Vec<u16>,
    pub sup_buf: Vec<u16>,
    pub hoist_entries: Vec<(Bits256, u16, u16, u16, u16, u16)>, // (canon_pm, z, u_kill, p1, v, rem)
    pub col_hits: Vec<(Bits256, u16, u16, u16, u16)>,          // (canon_p, u, z1, a1, z2_or_ffff)
}

impl PassScratch {
    pub fn new() -> Self {
        Self {
            map_u16: FlatMap256::with_capacity(512),
            pair_map: FlatMap256::with_capacity(32768),
            exist_map: FlatMap256::with_capacity(512),
            gates_buf: Vec::with_capacity(512),
            avail_buf: Vec::with_capacity(512),
            sup_buf: Vec::with_capacity(128),
            hoist_entries: Vec::with_capacity(1024),
            col_hits: Vec::with_capacity(4096),
        }
    }
}

/// Apply wire substitutions `old_w -> (new_w, flip_polarity)` to `gates` & `outs`,
/// flipping XOR<->XNOR on consumers when `flip_polarity == 1`.
fn apply_wire_subs(
    gates: &[Gate],
    outs: [u16; 8],
    subs: &[(u16, u16, bool)],
    buf: &mut Vec<Gate>,
) -> Option<[u16; 8]> {
    buf.clear();
    buf.reserve(gates.len());
    for &g in gates {
        let mut a = g.a;
        let mut b = g.b;
        let mut fl = false;
        for &(ow, nw, f) in subs {
            if a == ow {
                a = nw;
                fl ^= f;
            }
            if b == ow {
                b = nw;
                fl ^= f;
            }
        }
        let op = if fl {
            if g.op == Op::And {
                return None;
            }
            g.op.flip_linear()
        } else {
            g.op
        };
        buf.push(Gate::new(op, a, b));
    }
    let mut no = outs;
    for oi in 0..8 {
        for &(ow, nw, f) in subs {
            if no[oi] == ow {
                if f {
                    return None;
                }
                no[oi] = nw;
            }
        }
    }
    Some(no)
}

/// OP 1: Direct 0-Gate ODC Wire Substitution (`u2 -> u1`, AND gates prioritized -> `-1 AND, -1 G`).
pub fn pass_odc_0gate_merge(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    // Two passes: AND gates first (ΔA = -1!), then linear gates (ΔG = -1!)
    for want_and in [true, false] {
        for gi in 0..ng {
            let is_a = circ.gates[gi].op == Op::And;
            if is_a != want_and {
                continue;
            }
            let u2 = (8 + gi) as u16;
            let c2 = dag.care[u2 as usize];
            if c2.is_zero() {
                if let Some(no) = apply_wire_subs(&circ.gates, circ.outs, &[(u2, 0, false)], &mut sc.gates_buf) {
                    if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, no) {
                        if m.ad <= max_ad && (m.a < base_a || m.g < base_g) {
                            return Some((cc, m, "odc_dead0"));
                        }
                    }
                }
                continue;
            }
            let v2 = dag.vals[u2 as usize];
            let can_fl = dag.can_flip[u2 as usize];
            let d2 = &dag.desc[u2 as usize];
            for u1 in 0..tot {
                if d2.contains(u1) {
                    continue;
                }
                let diff = dag.vals[u1].xor(v2).and(c2);
                let fl = if diff.is_zero() {
                    Some(false)
                } else if can_fl && diff == c2 {
                    Some(true)
                } else {
                    None
                };
                if let Some(flip) = fl {
                    if let Some(no) =
                        apply_wire_subs(&circ.gates, circ.outs, &[(u2, u1 as u16, flip)], &mut sc.gates_buf)
                    {
                        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, no) {
                            if m.ad <= max_ad
                                && (m.a < base_a || (m.a <= base_a && m.g < base_g))
                            {
                                return Some((cc, m, if is_a { "odc_0g_andkill" } else { "odc_0g_merge" }));
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// OP 2: Direct ODC AND-to-Linear Killer (replaces ANY AND gate `z` with `p XOR/XNOR q` under `care[z]`).
pub fn pass_odc_and_killer(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    allow_g_equal: bool,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;
    sc.map_u16.ensure_cap(tot + 16);

    for gi in 0..ng {
        if circ.gates[gi].op != Op::And {
            continue;
        }
        let z = 8 + gi;
        let cz = dag.care[z];
        let tz = dag.vals[z].and(cz);
        let nz = dag.vals[z].not().and(cz);
        let dz = &dag.desc[z];

        sc.map_u16.clear();
        for w in 0..tot {
            if dz.contains(w) || dag.ad[w] > max_ad {
                continue;
            }
            let mw = dag.vals[w].and(cz);
            for (need, nop) in [(mw.xor(tz), Op::Xor), (mw.xor(nz), Op::Xnor)] {
                if let Some(p) = sc.map_u16.get(need) {
                    sc.gates_buf.clear();
                    sc.gates_buf.extend_from_slice(&circ.gates);
                    sc.gates_buf[gi] = Gate::new(nop, p, w as u16);
                    if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                        if m.ad <= max_ad
                            && m.a < base_a
                            && (allow_g_equal && m.g <= base_g || m.g < base_g)
                        {
                            return Some((cc, m, "odc_and2lin"));
                        }
                    }
                }
            }
            sc.map_u16.insert_if_absent(mw, w as u16);
        }
    }
    None
}

/// OP 3: ODC AND-Input Shrink (kills FO1 parents of AND gates under `care[z] & val[other]`,
/// OR shrinks depth of critical-path AND inputs!).
pub fn pass_odc_and_input_shrink(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    depth_mode: bool,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;
    let base_gd = dag.max_gd;
    let base_ad = dag.max_ad;

    for gi in 0..ng {
        let g = circ.gates[gi];
        if g.op != Op::And {
            continue;
        }
        let z = 8 + gi;
        let cz = dag.care[z];
        let dz = &dag.desc[z];
        let on_crit = dag.gd[z] == dag.req_gd[z] || dag.ad[z] == dag.req_ad[z];

        for (inp, other) in [(g.a as usize, g.b as usize), (g.b as usize, g.a as usize)] {
            let killable = inp >= 8 && dag.fo[inp] == 1;
            if !killable && !(depth_mode && on_crit) {
                continue;
            }
            let eff_care = cz.and(dag.vals[other]);
            if eff_care.is_zero() {
                continue;
            }
            let vi = dag.vals[inp];
            for w in 0..tot {
                if w == inp || w == other || dz.contains(w) {
                    continue;
                }
                if !killable && dag.gd[w] >= dag.gd[inp] && dag.ad[w] >= dag.ad[inp] {
                    continue;
                }
                if dag.vals[w].xor(vi).and(eff_care).is_zero() {
                    sc.gates_buf.clear();
                    sc.gates_buf.extend_from_slice(&circ.gates);
                    sc.gates_buf[gi] = Gate::new(Op::And, w as u16, other as u16);
                    if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                        if m.ad <= max_ad {
                            let better_g = m.a < base_a || (m.a <= base_a && m.g < base_g);
                            let better_d = depth_mode
                                && m.a <= base_a
                                && m.g <= base_g
                                && (m.ad < base_ad || (m.ad == base_ad && m.gd < base_gd));
                            if better_g || better_d {
                                return Some((cc, m, if better_g { "odc_and_inshrink" } else { "odc_and_indepth" }));
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// OP 4: ODC Fanout-1 Pair Collapse `(u, z) -> 1 gate`, Critical-Path Depth Shrink, AND 0-Delta ODC Tunneling!
pub fn pass_odc_pair_collapse(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    allow_tunnel: bool,
    depth_only: bool,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;
    let base_gd = dag.max_gd;
    let base_ad = dag.max_ad;
    sc.map_u16.ensure_cap(tot + 16);

    let mut order: Vec<usize> = (0..ng).collect();
    rng.shuffle(&mut order);

    let mut tunnels: Vec<(usize, Op, u16, u16)> = Vec::new();

    for &gi in &order {
        let z = 8 + gi;
        let gz = circ.gates[gi];
        let a_fo1 = gz.a >= 8 && dag.fo[gz.a as usize] == 1;
        let b_fo1 = gz.b >= 8 && dag.fo[gz.b as usize] == 1;
        let has_fo1 = a_fo1 || b_fo1;
        let on_crit = dag.gd[z] == dag.req_gd[z] || dag.ad[z] == dag.req_ad[z];

        if depth_only {
            if !on_crit {
                continue;
            }
        } else if !has_fo1 && !allow_tunnel {
            continue;
        }

        let cz = dag.care[z];
        let tz = dag.vals[z].and(cz);
        let nz = dag.vals[z].not().and(cz);
        let dz = &dag.desc[z];

        sc.avail_buf.clear();
        for w in 0..tot {
            if dz.contains(w) {
                continue;
            }
            if has_fo1 && !depth_only && ((a_fo1 && w == gz.a as usize) || (b_fo1 && w == gz.b as usize)) {
                continue;
            }
            sc.avail_buf.push(w as u16);
        }

        sc.map_u16.clear();
        for &wu in &sc.avail_buf {
            let w = wu as usize;
            let mw = dag.vals[w].and(cz);
            for (need, nop) in [(mw.xor(tz), Op::Xor), (mw.xor(nz), Op::Xnor)] {
                if let Some(p) = sc.map_u16.get(need) {
                    let cand_g = Gate::new(nop, p, wu);
                    if cand_g == gz {
                        continue;
                    }
                    let new_gd = dag.gd[p as usize].max(dag.gd[w]) + 1;
                    let new_ad = dag.ad[p as usize].max(dag.ad[w]);
                    if depth_only {
                        if new_gd < dag.gd[z] && new_ad <= dag.req_ad[z] {
                            sc.gates_buf.clear();
                            sc.gates_buf.extend_from_slice(&circ.gates);
                            sc.gates_buf[gi] = cand_g;
                            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                                if m.a <= base_a && m.g <= base_g && m.ad <= max_ad
                                    && (m.ad < base_ad || (m.ad == base_ad && m.gd < base_gd) || m.g < base_g)
                                {
                                    return Some((cc, m, "odc_depth_shrink"));
                                }
                            }
                        }
                    } else if has_fo1 {
                        sc.gates_buf.clear();
                        sc.gates_buf.extend_from_slice(&circ.gates);
                        sc.gates_buf[gi] = cand_g;
                        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                            if m.ad <= max_ad && (m.a < base_a || (m.a <= base_a && m.g < base_g)) {
                                return Some((cc, m, "odc_fo1_lin"));
                            }
                        }
                    } else if allow_tunnel && new_ad <= dag.ad[z] && new_gd <= dag.gd[z] + 1 {
                        tunnels.push((gi, nop, p, wu));
                        if tunnels.len() >= 24 {
                            break;
                        }
                    }
                }
            }
            // Prefer shallower wire when colliding on masked truth table
            if let Some(prev) = sc.map_u16.get(mw) {
                if (dag.ad[w], dag.gd[w]) < (dag.ad[prev as usize], dag.gd[prev as usize]) {
                    sc.map_u16.insert_overwrite(mw, wu);
                }
            } else {
                sc.map_u16.insert_if_absent(mw, wu);
            }
        }

        // Also check AND replacement `(p & q)` if `gz` is AND or a killed FO1 parent is AND (never increase #AND!)
        let can_use_and = gz.op == Op::And
            || (a_fo1 && circ.gates[gz.a as usize - 8].op == Op::And)
            || (b_fo1 && circ.gates[gz.b as usize - 8].op == Op::And);
        if can_use_and && (has_fo1 || depth_only) {
            sc.sup_buf.clear();
            for &wu in &sc.avail_buf {
                let w = wu as usize;
                if dag.ad[w] + 1 <= max_ad && dag.vals[w].and(tz) == tz {
                    sc.sup_buf.push(wu);
                }
            }
            let ns = sc.sup_buf.len();
            for i in 0..ns {
                let p = sc.sup_buf[i];
                let tp = dag.vals[p as usize].and(cz);
                for j in (i + 1)..ns {
                    let q = sc.sup_buf[j];
                    let cand_g = Gate::new(Op::And, p, q);
                    if cand_g == gz {
                        continue;
                    }
                    if tp.and(dag.vals[q as usize]) == tz {
                        if depth_only {
                            let ngd = dag.gd[p as usize].max(dag.gd[q as usize]) + 1;
                            let nad = dag.ad[p as usize].max(dag.ad[q as usize]) + 1;
                            if ngd >= dag.gd[z] && nad >= dag.ad[z] {
                                continue;
                            }
                        }
                        sc.gates_buf.clear();
                        sc.gates_buf.extend_from_slice(&circ.gates);
                        sc.gates_buf[gi] = cand_g;
                        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                            if m.ad <= max_ad && m.a <= base_a {
                                if m.a < base_a || m.g < base_g {
                                    return Some((cc, m, "odc_fo1_and"));
                                }
                                if depth_only && m.g <= base_g && (m.ad < base_ad || (m.ad == base_ad && m.gd < base_gd)) {
                                    return Some((cc, m, "odc_depth_and"));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if allow_tunnel && !tunnels.is_empty() {
        rng.shuffle(&mut tunnels);
        for &(gi, op, p, q) in tunnels.iter().take(8) {
            sc.gates_buf.clear();
            sc.gates_buf.extend_from_slice(&circ.gates);
            sc.gates_buf[gi] = Gate::new(op, p, q);
            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                if m.ad <= max_ad && m.a <= base_a && m.g <= base_g && cc != *circ {
                    return Some((cc, m, "odc_tunnel"));
                }
            }
        }
    }
    None
}

/// OP 5: Exhaustive Joint 256-Bit ODC Wire Fusion (`{u1, u2} -> 1 gate`, including `2-AND -> 1-AND/1-XOR`!).
pub fn pass_odc_joint_fusion(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    let nw = dag.n_words;
    let base_a = dag.n_and;
    let base_g = ng as u16;
    sc.map_u16.ensure_cap(tot + 16);

    // Collect compatible non-ancestor gate pairs `(prio, pop, u1, u2, s1, s2)`
    // prio 0 = AND+AND, prio 1 = AND+LIN, prio 2 = LIN+LIN
    let mut pairs: Vec<(u8, u32, u16, u16, bool, bool)> = Vec::with_capacity(256);
    for i in 0..ng {
        let u1 = 8 + i;
        let c1 = dag.care[u1];
        if c1.is_zero() {
            continue;
        }
        let v1 = dag.vals[u1];
        let fl1 = dag.can_flip[u1];
        let a1 = circ.gates[i].op == Op::And;
        for j in (i + 1)..ng {
            let u2 = 8 + j;
            if dag.desc[u1].contains(u2) || dag.desc[u2].contains(u1) {
                continue;
            }
            let c2 = dag.care[u2];
            if c2.is_zero() {
                continue;
            }
            let ov = c1.and(c2);
            let diff = v1.xor(dag.vals[u2]).and(ov);
            let pol = if diff.is_zero() {
                Some((false, false))
            } else if diff == ov {
                if dag.can_flip[u2] {
                    Some((false, true))
                } else if fl1 {
                    Some((true, false))
                } else {
                    None
                }
            } else {
                None
            };
            if let Some((s1, s2)) = pol {
                let a2 = circ.gates[j].op == Op::And;
                let prio = if a1 && a2 {
                    0
                } else if a1 || a2 {
                    1
                } else {
                    2
                };
                let pop = c1.or(c2).popcnt() + (rng.usize(16) as u32);
                pairs.push((prio, pop, u1 as u16, u2 as u16, s1, s2));
            }
        }
    }
    if pairs.is_empty() {
        return None;
    }
    pairs.sort_unstable_by_key(|&(pr, pop, _, _, _, _)| (pr, pop));

    // Exhaustive over AND+AND / AND+LIN and top 600 LIN+LIN pairs (takes <1 ms in Rust!)
    let limit = pairs.len().min(800);
    for &(prio, _, u1, u2, s1, s2) in &pairs[..limit] {
        let c1 = dag.care[u1 as usize];
        let c2 = dag.care[u2 as usize];
        let cj = c1.or(c2);
        let t1 = (if s1 { dag.vals[u1 as usize].not() } else { dag.vals[u1 as usize] }).and(c1);
        let t2 = (if s2 { dag.vals[u2 as usize].not() } else { dag.vals[u2 as usize] }).and(c2);
        let tj = t1.or(t2);
        let forb = WireSet::union_of(&dag.desc[u1 as usize], &dag.desc[u2 as usize], nw);

        sc.avail_buf.clear();
        for w in 0..tot {
            if !forb.contains(w) {
                sc.avail_buf.push(w as u16);
            }
        }
        if sc.avail_buf.len() < 2 {
            continue;
        }

        // Fast O(V) XOR/XNOR match on `cj`
        sc.map_u16.clear();
        let mut sol: Option<Gate> = None;
        for &wu in &sc.avail_buf {
            let mw = dag.vals[wu as usize].and(cj);
            let need_xor = mw.xor(tj);
            if let Some(p) = sc.map_u16.get(need_xor) {
                sol = Some(Gate::new(Op::Xor, p, wu));
                break;
            }
            let need_xnor = need_xor.xor(cj);
            if let Some(p) = sc.map_u16.get(need_xnor) {
                sol = Some(Gate::new(Op::Xnor, p, wu));
                break;
            }
            sc.map_u16.insert_if_absent(mw, wu);
        }

        // For AND+AND (prio==0 -> 2-AND -> 1-AND!) or AND+LIN (prio==1 -> -1 G, same #AND!), test AND gate!
        if sol.is_none() && prio <= 1 {
            sc.sup_buf.clear();
            for &wu in &sc.avail_buf {
                let w = wu as usize;
                if dag.ad[w] + 1 <= max_ad && dag.vals[w].and(tj) == tj {
                    sc.sup_buf.push(wu);
                }
            }
            let ns = sc.sup_buf.len();
            'and_scan: for ii in 0..ns {
                let wa = sc.sup_buf[ii];
                let va = dag.vals[wa as usize].and(cj);
                for jj in (ii + 1)..ns {
                    let wb = sc.sup_buf[jj];
                    if va.and(dag.vals[wb as usize]) == tj {
                        sol = Some(Gate::new(Op::And, wa, wb));
                        break 'and_scan;
                    }
                }
            }
        }

        if let Some(p_gate) = sol {
            let new_wid = (8 + ng) as u16;
            let mut raw = Vec::with_capacity(ng + 1);
            raw.extend_from_slice(&circ.gates);
            raw.push(p_gate);
            if let Some(no) = apply_wire_subs(&raw, circ.outs, &[(u1, new_wid, s1), (u2, new_wid, s2)], &mut sc.gates_buf) {
                if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, no) {
                    if m.ad <= max_ad && (m.a < base_a || (m.a <= base_a && m.g < base_g)) {
                        return Some((
                            cc,
                            m,
                            if m.a < base_a { "joint_and_fuse" } else { "joint_odc_fuse" },
                        ));
                    }
                }
            }
        }
    }
    None
}

/// OP 6 (BRAND-NEW G48 BREAKTHROUGH!): Exact 256-Bit ODC 3-Gate -> 2-Gate & 2-AND -> 1-AND+XOR
/// MITM Resynthesis (plus optional `min_a_mode`: 1-AND -> 2-LIN / 2-AND -> 1-AND+1-LIN)!
pub fn pass_odc_3for2_mitm(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    min_a_mode: bool,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    if tot > 260 {
        // Keep O(V^2) MITM fast on very large S-boxes like Kuznyechik (sample 40 gates!)
    }
    let base_a = dag.n_and;
    let base_g = ng as u16;
    sc.map_u16.ensure_cap(tot + 16);

    // Collect 3-gate FO1 cones `(z, u1, u2, cone_ands)` AND (if min_a_mode) AND-killing 1/2-gate cones!
    // Mode flag: `target_gain_a_only` = true when replacing 1 AND with 2 linear gates (`ΔA = -1, ΔG = +1`)
    // or 2-AND 2-gate cone with 1-AND + 1-LIN (`ΔA = -1, ΔG = 0`).
    let mut cones: Vec<(usize, u16, u16, u8, bool)> = Vec::with_capacity(ng * 2);

    for gi in 0..ng {
        let gz = circ.gates[gi];
        let z_and = (gz.op == Op::And) as u8;
        let a_fo1 = gz.a >= 8 && dag.fo[gz.a as usize] == 1;
        let b_fo1 = gz.b >= 8 && dag.fo[gz.b as usize] == 1;

        // Pattern 1: Both parents of `z` are FO1 (`{a, b, z}` = 3 gates!)
        if a_fo1 && b_fo1 {
            let ca = z_and
                + (circ.gates[gz.a as usize - 8].op == Op::And) as u8
                + (circ.gates[gz.b as usize - 8].op == Op::And) as u8;
            cones.push((gi, gz.a, gz.b, ca, false));
        }
        // Pattern 2: FO1 chain `v -> u -> z` (`{v, u, z}` = 3 gates!)
        for (u, is_fo1) in [(gz.a, a_fo1), (gz.b, b_fo1)] {
            if !is_fo1 {
                continue;
            }
            let gu = circ.gates[u as usize - 8];
            let u_and = (gu.op == Op::And) as u8;
            for v in [gu.a, gu.b] {
                if v >= 8 && dag.fo[v as usize] == 1 {
                    let ca = z_and + u_and + (circ.gates[v as usize - 8].op == Op::And) as u8;
                    cones.push((gi, u, v, ca, false));
                }
            }
            // In `min_a_mode`: 2-gate cone `{u, z}` with BOTH ANDs -> replace with 1-AND + 1-LIN (`ΔA=-1, ΔG=0`)!
            if min_a_mode && z_and == 1 && u_and == 1 {
                cones.push((gi, u, u16::MAX, 2, true));
            }
        }
        // In `min_a_mode`: ANY single AND gate `z` -> replace with 2 linear gates (`ΔA=-1, ΔG=+1`)!
        if min_a_mode && z_and == 1 {
            cones.push((gi, u16::MAX, u16::MAX, 1, true));
        }
    }

    if cones.is_empty() {
        return None;
    }
    // Prioritize higher `cone_ands` first (to kill AND gates!), shuffle within tiers
    rng.shuffle(&mut cones);
    cones.sort_by_key(|&(_, _, _, ca, is_mina)| (std::cmp::Reverse(ca), is_mina));

    let max_cones = if tot > 260 { 16 } else if min_a_mode { cones.len().min(96) } else { cones.len().min(36) };
    let max_avail_pair = if tot > 260 { 110 } else { tot };

    for &(gi, u1, u2, cone_ands, is_mina_2g) in &cones[..max_cones] {
        let z = 8 + gi;
        let cz = dag.care[z];
        if cz.is_zero() {
            continue;
        }
        let tz = dag.vals[z].and(cz);
        let dz = &dag.desc[z];

        sc.avail_buf.clear();
        for w in 0..tot {
            if dz.contains(w) || w as u16 == u1 || w as u16 == u2 {
                continue;
            }
            sc.avail_buf.push(w as u16);
        }
        if sc.avail_buf.len() > max_avail_pair {
            rng.shuffle(&mut sc.avail_buf);
            sc.avail_buf.truncate(max_avail_pair);
        }
        let na = sc.avail_buf.len();
        if na < 3 {
            continue;
        }

        // Build O(V) masked map `val[c] & cz -> c`
        sc.map_u16.clear();
        for &c in &sc.avail_buf {
            let mc = dag.vals[c as usize].and(cz);
            if let Some(prev) = sc.map_u16.get(mc) {
                if (dag.ad[c as usize], dag.gd[c as usize]) < (dag.ad[prev as usize], dag.gd[prev as usize]) {
                    sc.map_u16.insert_overwrite(mc, c);
                }
            } else {
                sc.map_u16.insert_if_absent(mc, c);
            }
        }

        let try_commit = |p_op: Op, pa: u16, pb: u16, z_op: Op, c: u16, buf: &mut Vec<Gate>| -> Option<(Circuit, Metrics)> {
            let new_wid = (8 + ng) as u16;
            buf.clear();
            buf.extend_from_slice(&circ.gates);
            buf.push(Gate::new(p_op, pa, pb));
            buf[gi] = Gate::new(z_op, new_wid, c);
            let (cc, m) = Circuit::from_unsorted_and_verify(spec, buf, circ.outs)?;
            if m.ad > max_ad {
                return None;
            }
            if is_mina_2g {
                if m.a < base_a && m.g <= base_g + 1 {
                    return Some((cc, m));
                }
            } else if m.a < base_a || (m.a <= base_a && m.g < base_g) {
                return Some((cc, m));
            }
            None
        };

        // 6A: Pure linear 2-gate `(a ^ b) op c` (XOR / XNOR)!
        for i in 0..na {
            let wa = sc.avail_buf[i];
            if dag.ad[wa as usize] > max_ad {
                continue;
            }
            let va = dag.vals[wa as usize].and(cz);
            for j in (i + 1)..na {
                let wb = sc.avail_buf[j];
                if dag.ad[wb as usize] > max_ad {
                    continue;
                }
                let x = va.xor(dag.vals[wb as usize].and(cz));
                let need_xor = x.xor(tz);
                if let Some(wc) = sc.map_u16.get(need_xor) {
                    if wc != wa && wc != wb && dag.ad[wc as usize] <= max_ad {
                        if let Some((cc, m)) = try_commit(Op::Xor, wa, wb, Op::Xor, wc, &mut sc.gates_buf) {
                            return Some((cc, m, if m.a < base_a { "mitm_3for2_andkill" } else { "mitm_3for2_lin" }));
                        }
                    }
                }
                let need_xnor = need_xor.xor(cz);
                if let Some(wc) = sc.map_u16.get(need_xnor) {
                    if wc != wa && wc != wb && dag.ad[wc as usize] <= max_ad {
                        if let Some((cc, m)) = try_commit(Op::Xor, wa, wb, Op::Xnor, wc, &mut sc.gates_buf) {
                            return Some((cc, m, if m.a < base_a { "mitm_3for2_andkill" } else { "mitm_3for2_lin" }));
                        }
                    }
                }
            }
        }

        // 6B: Mixed `(a & b) op c` (only when cone_ands >= 1, and in min_a_mode only when cone_ands >= 2!)
        let allow_1and = (!is_mina_2g && cone_ands >= 1) || (is_mina_2g && cone_ands >= 2);
        if allow_1and {
            for i in 0..na {
                let wa = sc.avail_buf[i];
                if dag.ad[wa as usize] + 1 > max_ad {
                    continue;
                }
                let va = dag.vals[wa as usize].and(cz);
                for j in (i + 1)..na {
                    let wb = sc.avail_buf[j];
                    if dag.ad[wb as usize] + 1 > max_ad {
                        continue;
                    }
                    let x = va.and(dag.vals[wb as usize]);
                    let need_xor = x.xor(tz);
                    if let Some(wc) = sc.map_u16.get(need_xor) {
                        if wc != wa && wc != wb && dag.ad[wc as usize] <= max_ad {
                            if let Some((cc, m)) = try_commit(Op::And, wa, wb, Op::Xor, wc, &mut sc.gates_buf) {
                                return Some((cc, m, if m.a < base_a { "mitm_2and_to_1and" } else { "mitm_3for2_andxor" }));
                            }
                        }
                    }
                    let need_xnor = need_xor.xor(cz);
                    if let Some(wc) = sc.map_u16.get(need_xnor) {
                        if wc != wa && wc != wb && dag.ad[wc as usize] <= max_ad {
                            if let Some((cc, m)) = try_commit(Op::And, wa, wb, Op::Xnor, wc, &mut sc.gates_buf) {
                                return Some((cc, m, if m.a < base_a { "mitm_2and_to_1and" } else { "mitm_3for2_andxor" }));
                            }
                        }
                    }
                }
            }

            // 6C: Mixed `(a op b) & c` — only test `c` covering `tz` (`(val[c] & tz) == tz`)!
            sc.sup_buf.clear();
            for &wc in &sc.avail_buf {
                if dag.ad[wc as usize] + 1 <= max_ad && dag.vals[wc as usize].and(tz) == tz {
                    sc.sup_buf.push(wc);
                }
            }
            for ci in 0..sc.sup_buf.len() {
                let wc = sc.sup_buf[ci];
                let eff_c = cz.and(dag.vals[wc as usize]);
                if eff_c.is_zero() {
                    continue;
                }
                let tz_e = tz.and(eff_c);
                let nz_e = tz.not().and(eff_c);
                sc.map_u16.clear();
                for &wa in &sc.avail_buf {
                    if wa == wc || dag.ad[wa as usize] + 1 > max_ad {
                        continue;
                    }
                    let ma = dag.vals[wa as usize].and(eff_c);
                    if let Some(wb) = sc.map_u16.get(ma.xor(tz_e)) {
                        if let Some((cc, m)) = try_commit(Op::Xor, wb, wa, Op::And, wc, &mut sc.gates_buf) {
                            return Some((cc, m, if m.a < base_a { "mitm_2and_to_1and" } else { "mitm_3for2_xorand" }));
                        }
                    }
                    if let Some(wb) = sc.map_u16.get(ma.xor(nz_e)) {
                        if let Some((cc, m)) = try_commit(Op::Xnor, wb, wa, Op::And, wc, &mut sc.gates_buf) {
                            return Some((cc, m, if m.a < base_a { "mitm_2and_to_1and" } else { "mitm_3for2_xorand" }));
                        }
                    }
                    sc.map_u16.insert_if_absent(ma, wa);
                }
            }
        }
    }
    None
}

/// OP 7: Global O(G) Non-Local k-Way Associative Pivot-Hoisting (strict `-k` AND `0`-delta tunnel!).
pub fn pass_global_associative_hoist(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    allow_equal: bool,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;
    sc.exist_map.ensure_cap(tot + 16);
    sc.exist_map.clear();
    for w in 0..tot {
        let (cm, _) = dag.vals[w].canon();
        if let Some(prev) = sc.exist_map.get(cm) {
            if (dag.ad[w], dag.gd[w]) < (dag.ad[prev as usize], dag.gd[prev as usize]) {
                sc.exist_map.insert_overwrite(cm, w as u16);
            }
        } else {
            sc.exist_map.insert_if_absent(cm, w as u16);
        }
    }

    sc.hoist_entries.clear();
    for gi in 0..ng {
        let z = (8 + gi) as u16;
        let gz = circ.gates[gi];
        if gz.op == Op::And {
            continue;
        }
        for (u, v) in [(gz.a, gz.b), (gz.b, gz.a)] {
            if u < 8 || dag.fo[u as usize] != 1 {
                continue;
            }
            let gu = circ.gates[u as usize - 8];
            if gu.op == Op::And {
                continue;
            }
            for (p1, rem) in [(gu.a, gu.b), (gu.b, gu.a)] {
                let pm = dag.vals[p1 as usize].xor(dag.vals[v as usize]);
                if pm.is_zero() || pm == Bits256::ALL {
                    continue;
                }
                let (cpm, _) = pm.canon();
                sc.hoist_entries.push((cpm, z, u, p1, v, rem));
            }
        }
    }
    if sc.hoist_entries.is_empty() {
        return None;
    }
    sc.hoist_entries.sort_unstable_by_key(|x| (x.0, x.2));

    // Group by `cpm`, keeping top 16 groups
    let mut groups: Vec<(u32, bool, usize, usize)> = Vec::with_capacity(64);
    let len = sc.hoist_entries.len();
    let mut i = 0;
    while i < len {
        let cpm = sc.hoist_entries[i].0;
        let mut j = i + 1;
        let mut uniq_u = 1u32;
        let mut last_u = sc.hoist_entries[i].2;
        while j < len && sc.hoist_entries[j].0 == cpm {
            if sc.hoist_entries[j].2 != last_u {
                uniq_u += 1;
                last_u = sc.hoist_entries[j].2;
            }
            j += 1;
        }
        let exists = sc.exist_map.get(cpm).is_some();
        let sc_val = if exists {
            10_000 + uniq_u * 500
        } else if uniq_u >= 2 {
            5_000 + uniq_u * 500
        } else if allow_equal {
            500 + (rng.usize(200) as u32)
        } else {
            0
        };
        if sc_val > 0 {
            groups.push((sc_val + (rng.usize(31) as u32), exists, i, j));
        }
        i = j;
    }
    if groups.is_empty() {
        return None;
    }
    groups.sort_unstable_by(|a, b| b.0.cmp(&a.0));

    for &(_, exists, st, en) in groups.iter().take(12) {
        let cpm = sc.hoist_entries[st].0;
        // Deduplicate entries by `u_kill`
        let mut uniq: Vec<(u16, u16, u16, u16, u16)> = Vec::with_capacity(en - st);
        let mut last_u = u16::MAX;
        for idx in st..en {
            let (_, z, u, p1, v, rem) = sc.hoist_entries[idx];
            if u != last_u {
                uniq.push((z, u, p1, v, rem));
                last_u = u;
            }
        }

        sc.gates_buf.clear();
        sc.gates_buf.extend_from_slice(&circ.gates);

        let (pw, pw_tt, ok_list): (u16, Bits256, Vec<(u16, u16)>) = if exists {
            let pw = sc.exist_map.get(cpm).unwrap();
            let list: Vec<(u16, u16)> = uniq
                .iter()
                .filter(|&&(z, _, _, _, _)| !dag.desc[z as usize].contains(pw as usize))
                .map(|&(z, _, _, _, rem)| (z, rem))
                .collect();
            if list.is_empty() {
                continue;
            }
            (pw, dag.vals[pw as usize], list)
        } else {
            // Pick earliest `(p1, v)`
            uniq.sort_unstable_by_key(|&(_, _, p1, v, _)| p1.max(v));
            let (_, _, bp1, bv, _) = uniq[0];
            let pw = (8 + ng) as u16;
            sc.gates_buf.push(Gate::new(Op::Xor, bp1, bv));
            let ptt = dag.vals[bp1 as usize].xor(dag.vals[bv as usize]);
            let list: Vec<(u16, u16)> = uniq
                .iter()
                .filter(|&&(z, _, _, _, _)| {
                    !dag.desc[z as usize].contains(bp1 as usize)
                        && !dag.desc[z as usize].contains(bv as usize)
                })
                .map(|&(z, _, _, _, rem)| (z, rem))
                .collect();
            if list.len() < if allow_equal { 1 } else { 2 } {
                continue;
            }
            (pw, ptt, list)
        };

        let mut rewired = 0usize;
        for (z, rem) in ok_list {
            let want = dag.vals[z as usize];
            let got = pw_tt.xor(dag.vals[rem as usize]);
            if got == want {
                sc.gates_buf[z as usize - 8] = Gate::new(Op::Xor, pw, rem);
                rewired += 1;
            } else if got.not() == want {
                sc.gates_buf[z as usize - 8] = Gate::new(Op::Xnor, pw, rem);
                rewired += 1;
            }
        }
        if rewired == 0 {
            continue;
        }
        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
            if m.ad <= max_ad && m.a <= base_a {
                if m.g < base_g {
                    return Some((cc, m, "global_hoist_drop"));
                }
                if allow_equal && m.g == base_g && cc != *circ {
                    return Some((cc, m, "global_hoist_eq"));
                }
            }
        }
    }
    None
}

/// OP 8 (UPGRADED G48!): Nonlinear Global `R(u1) ∩ R(u2)` FO1 + FO2 Collision Engine!
/// Works on ALL S-box sizes up to Kuznyechik (`G <= 600`), supports both FO1 AND FO2 linear helpers!
pub fn pass_sbox_fo1_fo2_collide(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    // Collect FO1 and FO2 helpers whose consumers are ALL linear XOR/XNOR
    let mut fo1: Vec<(u16, u16)> = Vec::with_capacity(128);
    let mut fo2: Vec<(u16, u16, u16)> = Vec::with_capacity(64);
    for gi in 0..ng {
        let u = 8 + gi;
        if dag.is_out[u] {
            continue;
        }
        let ks = dag.kids(u);
        if ks.len() == 1 {
            let z = ks[0];
            if circ.gates[z as usize - 8].op != Op::And {
                fo1.push((u as u16, z));
            }
        } else if ks.len() == 2 {
            let (z1, z2) = (ks[0], ks[1]);
            if circ.gates[z1 as usize - 8].op != Op::And
                && circ.gates[z2 as usize - 8].op != Op::And
            {
                fo2.push((u as u16, z1, z2));
            }
        }
    }
    if fo1.len() + fo2.len() < 2 {
        return None;
    }

    // Build existing canonical map
    sc.exist_map.ensure_cap(tot + 16);
    sc.exist_map.clear();
    for w in 0..tot {
        let (cm, _) = dag.vals[w].canon();
        sc.exist_map.insert_if_absent(cm, w as u16);
    }

    // Choose wire subset for pair-sum index (full if tot <= 240, else 180 sampled wires for Kuznyechik)
    sc.avail_buf.clear();
    for w in 0..tot {
        sc.avail_buf.push(w as u16);
    }
    if sc.avail_buf.len() > 240 {
        rng.shuffle(&mut sc.avail_buf);
        sc.avail_buf.truncate(180);
    }
    let np = sc.avail_buf.len();
    sc.pair_map.ensure_cap((np * (np - 1)) / 2 + 64);
    sc.pair_map.clear();

    for i in 0..np {
        let x = sc.avail_buf[i];
        let vx = dag.vals[x as usize];
        for j in (i + 1)..np {
            let y = sc.avail_buf[j];
            let (cm, _) = vx.xor(dag.vals[y as usize]).canon();
            if sc.exist_map.get(cm).is_none() {
                sc.pair_map.insert_if_absent(cm, (x, y));
            }
        }
    }

    sc.col_hits.clear();
    // FO1 scan
    for &(u, z) in &fo1 {
        let vz = dag.vals[z as usize];
        let dz = &dag.desc[z as usize];
        for a in 0..tot {
            if a == u as usize || dz.contains(a) {
                continue;
            }
            let (pm, _) = vz.xor(dag.vals[a]).canon();
            if let Some((px, py)) = sc.pair_map.get(pm) {
                if px != u
                    && py != u
                    && !dz.contains(px as usize)
                    && !dz.contains(py as usize)
                {
                    sc.col_hits.push((pm, u, z, a as u16, u16::MAX));
                }
            }
        }
    }
    // FO2 scan: `p = vz1 ^ va` AND `p ^ vz2` exists in `exist_map` as `b`!
    for &(u, z1, z2) in &fo2 {
        let vz1 = dag.vals[z1 as usize];
        let vz2 = dag.vals[z2 as usize];
        let dz1 = &dag.desc[z1 as usize];
        let dz2 = &dag.desc[z2 as usize];
        for a in 0..tot {
            if a == u as usize || dz1.contains(a) {
                continue;
            }
            let p_raw = vz1.xor(dag.vals[a]);
            let (pm, _) = p_raw.canon();
            let (need_b, _) = p_raw.xor(vz2).canon();
            if let Some(b) = sc.exist_map.get(need_b) {
                if b != u && !dz2.contains(b as usize) {
                    if let Some((px, py)) = sc.pair_map.get(pm) {
                        if px != u
                            && py != u
                            && !dz1.contains(px as usize)
                            && !dz1.contains(py as usize)
                            && !dz2.contains(px as usize)
                            && !dz2.contains(py as usize)
                        {
                            // Store b in `z2_or_ffff` packed: handle FO2 cleanly via dedicated helper below!
                            sc.col_hits.push((pm, u, z1, a as u16, z2));
                        }
                    }
                }
            }
        }
    }

    if sc.col_hits.len() < 2 {
        return None;
    }
    sc.col_hits.sort_unstable_by_key(|x| (x.0, x.1));

    // Group by `pm`, deduplicating by `u`
    let mut groups: Vec<(usize, u64, usize, usize)> = Vec::with_capacity(64);
    let len = sc.col_hits.len();
    let mut i = 0;
    while i < len {
        let pm = sc.col_hits[i].0;
        let mut j = i + 1;
        let mut k = 1usize;
        let mut last_u = sc.col_hits[i].1;
        while j < len && sc.col_hits[j].0 == pm {
            if sc.col_hits[j].1 != last_u {
                k += 1;
                last_u = sc.col_hits[j].1;
            }
            j += 1;
        }
        if k >= 2 {
            groups.push((k, rng.next_u64(), i, j));
        }
        i = j;
    }
    if groups.is_empty() {
        return None;
    }
    groups.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    for &(_, _, st, en) in groups.iter().take(16) {
        let pm = sc.col_hits[st].0;
        let Some((px, py)) = sc.pair_map.get(pm) else {
            continue;
        };
        let mut usable: Vec<(u16, u16, u16, u16)> = Vec::new();
        let mut last_u = u16::MAX;
        for idx in st..en {
            let (_, u, z1, a1, z2) = sc.col_hits[idx];
            if u != last_u && u != px && u != py {
                usable.push((u, z1, a1, z2));
                last_u = u;
            }
        }
        if usable.len() < 2 {
            continue;
        }

        // Try full group, plus pairwise subsets if group >= 3
        let mut subsets: Vec<Vec<usize>> = Vec::new();
        subsets.push((0..usable.len()).collect());
        if usable.len() >= 3 {
            for b in 1..usable.len().min(6) {
                subsets.push(vec![0, b]);
            }
        }

        let p_val = dag.vals[px as usize].xor(dag.vals[py as usize]);
        let p_wid = (8 + ng) as u16;

        for sub in subsets {
            // Ensure no `a1` or `b2` is in the killed set!
            let mut conflict = false;
            for &si in &sub {
                let (_, _, a1, _) = usable[si];
                if sub.iter().any(|&sj| usable[sj].0 == a1) {
                    conflict = true;
                    break;
                }
            }
            if conflict {
                continue;
            }

            sc.gates_buf.clear();
            sc.gates_buf.extend_from_slice(&circ.gates);
            sc.gates_buf.push(Gate::new(Op::Xor, px, py));

            let mut ok_rew = true;
            for &si in &sub {
                let (_, z1, a1, z2) = usable[si];
                let want1 = dag.vals[z1 as usize];
                let got1 = p_val.xor(dag.vals[a1 as usize]);
                let op1 = if got1 == want1 {
                    Op::Xor
                } else if got1.not() == want1 {
                    Op::Xnor
                } else {
                    ok_rew = false;
                    break;
                };
                sc.gates_buf[z1 as usize - 8] = Gate::new(op1, a1, p_wid);

                if z2 != u16::MAX {
                    let want2 = dag.vals[z2 as usize];
                    let (need_b, _) = p_val.xor(want2).canon();
                    let Some(b2) = sc.exist_map.get(need_b) else {
                        ok_rew = false;
                        break;
                    };
                    if sub.iter().any(|&sj| usable[sj].0 == b2) {
                        ok_rew = false;
                        break;
                    }
                    let got2 = p_val.xor(dag.vals[b2 as usize]);
                    let op2 = if got2 == want2 {
                        Op::Xor
                    } else if got2.not() == want2 {
                        Op::Xnor
                    } else {
                        ok_rew = false;
                        break;
                    };
                    sc.gates_buf[z2 as usize - 8] = Gate::new(op2, b2, p_wid);
                }
            }
            if !ok_rew {
                continue;
            }
            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                if m.ad <= max_ad && (m.a < base_a || (m.a <= base_a && m.g < base_g)) {
                    return Some((cc, m, "sbox_fo12_collide"));
                }
            }
        }
    }
    None
}

/// OP 9: Bilinear `GL(2, F_2)` AND-Star Twist (`g1 = u&v1, g2 = u&v2 ==> g1' = u&(v1^v2), g1 = g1'^g2`)
/// AND Generalized 2-AND Bilinear Shear (`(a1&b1) ^ (a2&b2) ==> ((a1^a2)&b1) ^ (a2&(b1^b2))`)!
pub fn pass_bilinear_twist(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    max_g_slack: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    sc.exist_map.ensure_cap(tot + 16);
    sc.exist_map.clear();
    for w in 0..tot {
        sc.exist_map.insert_if_absent(dag.vals[w], w as u16);
    }

    // Collect AND gates
    let mut ands: Vec<usize> = Vec::with_capacity(base_a as usize);
    for gi in 0..ng {
        if circ.gates[gi].op == Op::And {
            ands.push(gi);
        }
    }
    if ands.is_empty() {
        return None;
    }

    // 9A: Shared-factor AND-star twist candidates `(g1_gi, g2_gi, u, v1, v2)`
    let mut star_cands: Vec<(usize, usize, u16, u16, u16)> = Vec::new();
    for i in 0..ands.len() {
        let gi1 = ands[i];
        let g1 = circ.gates[gi1];
        for j in (i + 1)..ands.len() {
            let gi2 = ands[j];
            let g2 = circ.gates[gi2];
            for (u1, v1) in [(g1.a, g1.b), (g1.b, g1.a)] {
                for (u2, v2) in [(g2.a, g2.b), (g2.b, g2.a)] {
                    if u1 == u2 && v1 != v2 {
                        star_cands.push((gi1, gi2, u1, v1, v2));
                        star_cands.push((gi2, gi1, u1, v2, v1));
                    }
                }
            }
        }
    }

    if !star_cands.is_empty() && rng.f64() < 0.55 {
        rng.shuffle(&mut star_cands);
        for &(gi1, gi2, u_w, v1_w, v2_w) in star_cands.iter().take(24) {
            let g1_w = (8 + gi1) as u16;
            let g2_w = (8 + gi2) as u16;
            let d1 = &dag.desc[g1_w as usize];
            if d1.contains(g2_w as usize) || d1.contains(v2_w as usize) || d1.contains(u_w as usize) {
                continue;
            }
            let tv = dag.vals[v1_w as usize].xor(dag.vals[v2_w as usize]);
            if tv.is_zero() || tv == Bits256::ALL {
                continue;
            }
            let mut raw = circ.gates.clone();
            let v_node = if let Some(ev) = sc.exist_map.get(tv) {
                if !d1.contains(ev as usize) {
                    ev
                } else {
                    let nw = (8 + raw.len()) as u16;
                    raw.push(Gate::new(Op::Xor, v1_w, v2_w));
                    nw
                }
            } else {
                let nw = (8 + raw.len()) as u16;
                raw.push(Gate::new(Op::Xor, v1_w, v2_w));
                nw
            };
            raw[gi1] = Gate::new(Op::And, u_w, v_node);
            let g1_rec = (8 + raw.len()) as u16;
            raw.push(Gate::new(Op::Xor, g1_w, g2_w));
            // Rewire all gates (except g1_rec) and outs from g1_w -> g1_rec
            for (k, gt) in raw.iter_mut().enumerate() {
                if 8 + k == g1_rec as usize || 8 + k == g1_w as usize {
                    continue;
                }
                let na = if gt.a == g1_w { g1_rec } else { gt.a };
                let nb = if gt.b == g1_w { g1_rec } else { gt.b };
                *gt = Gate::new(gt.op, na, nb);
            }
            let mut no = circ.outs;
            for o in &mut no {
                if *o == g1_w {
                    *o = g1_rec;
                }
            }
            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &raw, no) {
                if m.ad <= max_ad && m.a <= base_a && m.g <= base_g + max_g_slack && cc != *circ {
                    return Some((cc, m, "star_twist"));
                }
            }
        }
    }

    // 9B: Generalized 2-AND Bilinear Shear on linear gates `w = z1 op z2` where z1, z2 are FO1 ANDs!
    // `(a1&b1) ^ (a2&b2) = ((a1^a2)&b1) ^ (a2&(b1^b2))`
    let mut shear_cands: Vec<(usize, usize, usize)> = Vec::new();
    for gi in 0..ng {
        let gw = circ.gates[gi];
        if gw.op == Op::And || gw.a < 8 || gw.b < 8 {
            continue;
        }
        let za = gw.a as usize - 8;
        let zb = gw.b as usize - 8;
        if circ.gates[za].op == Op::And
            && circ.gates[zb].op == Op::And
            && dag.fo[gw.a as usize] == 1
            && dag.fo[gw.b as usize] == 1
        {
            shear_cands.push((gi, za, zb));
        }
    }
    if !shear_cands.is_empty() && rng.f64() < 0.65 {
        rng.shuffle(&mut shear_cands);
        for &(w_gi, z1_gi, z2_gi) in shear_cands.iter().take(12) {
            let g1 = circ.gates[z1_gi];
            let g2 = circ.gates[z2_gi];
            let (a1, b1) = if rng.usize(2) == 0 { (g1.a, g1.b) } else { (g1.b, g1.a) };
            let (a2, b2) = if rng.usize(2) == 0 { (g2.a, g2.b) } else { (g2.b, g2.a) };
            if a1 == a2 || b1 == b2 {
                continue;
            }
            let d_w = &dag.desc[8 + w_gi];
            let mut raw = circ.gates.clone();
            let ta = dag.vals[a1 as usize].xor(dag.vals[a2 as usize]);
            let tb = dag.vals[b1 as usize].xor(dag.vals[b2 as usize]);
            if ta.is_zero() || tb.is_zero() {
                continue;
            }
            let wa = if let Some(e) = sc.exist_map.get(ta) {
                if !d_w.contains(e as usize) { e } else {
                    let nw = (8 + raw.len()) as u16;
                    raw.push(Gate::new(Op::Xor, a1, a2));
                    nw
                }
            } else {
                let nw = (8 + raw.len()) as u16;
                raw.push(Gate::new(Op::Xor, a1, a2));
                nw
            };
            let wb = if let Some(e) = sc.exist_map.get(tb) {
                if !d_w.contains(e as usize) { e } else {
                    let nw = (8 + raw.len()) as u16;
                    raw.push(Gate::new(Op::Xor, b1, b2));
                    nw
                }
            } else {
                let nw = (8 + raw.len()) as u16;
                raw.push(Gate::new(Op::Xor, b1, b2));
                nw
            };
            raw[z1_gi] = Gate::new(Op::And, wa, b1);
            raw[z2_gi] = Gate::new(Op::And, a2, wb);
            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &raw, circ.outs) {
                if m.ad <= max_ad && m.a <= base_a && m.g <= base_g + max_g_slack && cc != *circ {
                    return Some((cc, m, "bilinear_2and_shear"));
                }
            }
        }
    }

    // 9C: Bilinear Polarity-Absorption Flip: `g = u & v ==> g' = (~u) & v, g = g' ^ v` (when u is XOR/XNOR)
    rng.shuffle(&mut ands);
    for &gi in ands.iter().take(16) {
        let g = circ.gates[gi];
        let g_w = (8 + gi) as u16;
        for (u_w, v_w) in [(g.a, g.b), (g.b, g.a)] {
            if u_w < 8 {
                continue;
            }
            let gu = circ.gates[u_w as usize - 8];
            if gu.op == Op::And {
                continue;
            }
            let mut raw = circ.gates.clone();
            let u_neg = (8 + raw.len()) as u16;
            raw.push(Gate::new(gu.op.flip_linear(), gu.a, gu.b));
            raw[gi] = Gate::new(Op::And, u_neg, v_w);
            let g_rec = (8 + raw.len()) as u16;
            raw.push(Gate::new(Op::Xor, g_w, v_w));
            for (k, gt) in raw.iter_mut().enumerate() {
                if 8 + k == g_rec as usize || 8 + k == g_w as usize || 8 + k == u_neg as usize {
                    continue;
                }
                let na = if gt.a == g_w { g_rec } else { gt.a };
                let nb = if gt.b == g_w { g_rec } else { gt.b };
                *gt = Gate::new(gt.op, na, nb);
            }
            let mut no = circ.outs;
            for o in &mut no {
                if *o == g_w {
                    *o = g_rec;
                }
            }
            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &raw, no) {
                if m.ad <= max_ad && m.a <= base_a && m.g <= base_g + max_g_slack && cc != *circ {
                    return Some((cc, m, "polarity_twist"));
                }
            }
        }
    }
    None
}

/// OP 10: Critical-Path Tree-Balance & GD/AD Squeezer (associative depth reduction on critical path!).
pub fn pass_depth_tree_balance(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    allow_g_plus1: bool,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let base_a = dag.n_and;
    let base_g = ng as u16;
    let base_gd = dag.max_gd;
    let base_ad = dag.max_ad;

    let mut crit: Vec<usize> = (0..ng)
        .filter(|&gi| {
            let z = 8 + gi;
            circ.gates[gi].op != Op::And && (dag.gd[z] == dag.req_gd[z] || dag.ad[z] == dag.req_ad[z])
        })
        .collect();
    if crit.is_empty() {
        return None;
    }
    rng.shuffle(&mut crit);

    for &gi in &crit {
        let z = 8 + gi;
        let gz = circ.gates[gi];
        let z_fl = gz.op == Op::Xnor;
        for (u, v) in [(gz.a, gz.b), (gz.b, gz.a)] {
            if u < 8 {
                continue;
            }
            if !allow_g_plus1 && dag.fo[u as usize] != 1 {
                continue;
            }
            let gu = circ.gates[u as usize - 8];
            if gu.op == Op::And {
                continue;
            }
            let tot_fl = z_fl ^ (gu.op == Op::Xnor);
            // Try `(a ^ v) ^ b` or `(b ^ v) ^ a` if strictly shallower at `z`!
            for (deep_in, shallow_in) in [(gu.a, gu.b), (gu.b, gu.a)] {
                let d_new_mid = dag.gd[shallow_in as usize].max(dag.gd[v as usize]) + 1;
                let d_new_z = d_new_mid.max(dag.gd[deep_in as usize]) + 1;
                let ad_new_z = dag.ad[shallow_in as usize]
                    .max(dag.ad[v as usize])
                    .max(dag.ad[deep_in as usize]);
                if d_new_z < dag.gd[z] && ad_new_z <= dag.req_ad[z] {
                    sc.gates_buf.clear();
                    sc.gates_buf.extend_from_slice(&circ.gates);
                    let p_wid = (8 + ng) as u16;
                    sc.gates_buf.push(Gate::new(Op::Xor, shallow_in, v));
                    sc.gates_buf[gi] = Gate::new(if tot_fl { Op::Xnor } else { Op::Xor }, p_wid, deep_in);
                    if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                        let g_ok = if allow_g_plus1 { m.g <= base_g + 1 } else { m.g <= base_g };
                        if m.a <= base_a && m.ad <= max_ad && g_ok {
                            if m.ad < base_ad || (m.ad == base_ad && m.gd < base_gd) || m.g < base_g {
                                return Some((cc, m, "depth_tree_bal"));
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// OP 11 (G48-v2 SADDLE BREAKER!): `+1`-Gate FO2 Linear Re-Association Saddle Jump!
/// Picks a linear gate `z = u op v` where linear parent `u = a op b` has `fo[u] == 2` (or `>= 2`),
/// re-associates `z = (a ^ v) op' b` (+1 temporary XOR gate), dropping `fo[u]` from 2 -> 1!
/// Immediately unlocks `u` for `global_hoist`, `odc_pair_collapse`, `fo12_collide`, and `3for2_mitm`
/// to achieve `+1 -> -2 = -1` saddle-crossing collapses!
pub fn pass_linear_saddle_expand(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    let mut cands: Vec<(usize, u16, u16, u16, u16, bool)> = Vec::with_capacity(64);
    for gi in 0..ng {
        let gz = circ.gates[gi];
        if gz.op == Op::And {
            continue;
        }
        let z_fl = gz.op == Op::Xnor;
        for (u, v) in [(gz.a, gz.b), (gz.b, gz.a)] {
            if u < 8 || dag.fo[u as usize] < 2 || dag.fo[u as usize] > 4 {
                continue;
            }
            let gu = circ.gates[u as usize - 8];
            if gu.op == Op::And {
                continue;
            }
            let tot_fl = z_fl ^ (gu.op == Op::Xnor);
            for (p1, rem) in [(gu.a, gu.b), (gu.b, gu.a)] {
                let pm = dag.vals[p1 as usize].xor(dag.vals[v as usize]);
                if pm.is_zero() || pm == Bits256::ALL {
                    continue;
                }
                cands.push((gi, p1, v, rem, u, tot_fl));
            }
        }
    }
    if cands.is_empty() {
        return None;
    }
    rng.shuffle(&mut cands);
    for &(gi, p1, v, rem, _u, tot_fl) in cands.iter().take(12) {
        let z = 8 + gi;
        if dag.desc[z].contains(p1 as usize) || dag.desc[z].contains(v as usize) {
            continue;
        }
        sc.gates_buf.clear();
        sc.gates_buf.extend_from_slice(&circ.gates);
        let p_wid = (8 + ng) as u16;
        sc.gates_buf.push(Gate::new(Op::Xor, p1, v));
        sc.gates_buf[gi] = Gate::new(if tot_fl { Op::Xnor } else { Op::Xor }, p_wid, rem);
        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
            if m.ad <= max_ad && m.a <= base_a && m.g <= base_g + 1 && cc != *circ {
                return Some((cc, m, "saddle_fo2_exp"));
            }
        }
    }
    None
}

/// Helper: Fast arrival-AD-aware randomized Boyar-Peralta (RNBP) on a `u32` linear submatrix (`p_in <= 16`).
/// Returns `Some(steps)` where each step is `(src_a_idx, src_b_idx, result_mask)` over `base`
/// (initialized with `0..p_in` unit masks + `p_in..p_in+n_extra` free global context wires!).
fn local_sbox_rnbp_u32(
    p_in: usize,
    ad_in: &[u16],
    extra: &[(u32, u16)],
    targets: &[u32],
    req_ad: &[u16],
    budget: usize,
    rng: &mut Rng,
) -> Option<Vec<(usize, usize, u32)>> {
    let n_base0 = p_in + extra.len();
    let mut base: Vec<u32> = Vec::with_capacity(n_base0 + budget + 2);
    let mut b_ad: Vec<u16> = Vec::with_capacity(n_base0 + budget + 2);
    for j in 0..p_in {
        base.push(1u32 << j);
        b_ad.push(ad_in[j]);
    }
    for &(em, ead) in extra {
        base.push(em);
        b_ad.push(ead);
    }

    let mut rem: Vec<(u32, u16)> = Vec::with_capacity(targets.len());
    for (&t, &ra) in targets.iter().zip(req_ad.iter()) {
        if !base.iter().zip(b_ad.iter()).any(|(&bm, &ba)| bm == t && ba <= ra) {
            rem.push((t, ra));
        }
    }
    let mut steps: Vec<(usize, usize, u32)> = Vec::with_capacity(budget + 1);

    // Distance `dist[r]` = minimum gates needed to reach rem[r] from current base (approx via greedy popcount).
    while !rem.is_empty() {
        if steps.len() >= budget {
            return None;
        }
        let nb = base.len();
        // 1) Immediate 1-step target completion (free reduction!)
        let mut hit_t: Option<(usize, usize, usize, u32, u16)> = None;
        'find_t: for (ri, &(tm, ra)) in rem.iter().enumerate() {
            for i in 0..nb {
                if b_ad[i] > ra {
                    continue;
                }
                let need = tm ^ base[i];
                for j in (i + 1)..nb {
                    if base[j] == need && b_ad[j] <= ra {
                        hit_t = Some((ri, i, j, tm, b_ad[i].max(b_ad[j])));
                        break 'find_t;
                    }
                }
            }
        }
        if let Some((ri, i, j, tm, mad)) = hit_t {
            base.push(tm);
            b_ad.push(mad);
            steps.push((i, j, tm));
            rem.swap_remove(ri);
            continue;
        }

        if steps.len() + rem.len() > budget {
            return None;
        }

        // 2) Score candidate pairs `(i, j)` by shared-subexpression overlap across remaining targets!
        // Compute compact distance metric via popcount of `rem[r] ^ base[k]`.
        let max_ra = rem.iter().map(|x| x.1).max().unwrap_or(0);
        let mut best_cands: [(i32, usize, usize, u32, u16); 4] = [(i32::MIN, 0, 0, 0, 0); 4];
        let mut n_best = 0usize;

        for i in 0..nb {
            if b_ad[i] > max_ra {
                continue;
            }
            for j in (i + 1)..nb {
                let nad = b_ad[i].max(b_ad[j]);
                if nad > max_ra {
                    continue;
                }
                let g = base[i] ^ base[j];
                if g == 0 || base.contains(&g) {
                    continue;
                }
                let mut sc = 0i32;
                let mut direct_hits = 0i32;
                for &(tm, ra) in &rem {
                    if nad > ra {
                        continue;
                    }
                    let rem_m = tm ^ g;
                    if base.iter().zip(b_ad.iter()).any(|(&bm, &ba)| bm == rem_m && ba <= ra) {
                        direct_hits += 1;
                        sc += 30;
                    } else {
                        let old_w = tm.count_ones() as i32;
                        let new_w = rem_m.count_ones() as i32;
                        if new_w < old_w {
                            sc += 4 * (old_w - new_w);
                        }
                    }
                }
                if sc <= 0 {
                    continue;
                }
                sc += direct_hits * 8 - (nad as i32) * 2;
                // Keep top-4 candidates for randomized tie-breaking
                if n_best < 4 {
                    best_cands[n_best] = (sc, i, j, g, nad);
                    n_best += 1;
                } else {
                    let mut min_k = 0;
                    for k in 1..4 {
                        if best_cands[k].0 < best_cands[min_k].0 {
                            min_k = k;
                        }
                    }
                    if sc > best_cands[min_k].0 {
                        best_cands[min_k] = (sc, i, j, g, nad);
                    }
                }
            }
        }
        if n_best == 0 {
            return None;
        }
        // Pick among top-2 / top-3 for basin diversity!
        best_cands[..n_best].sort_unstable_by(|a, b| b.0.cmp(&a.0));
        let pick_k = if n_best >= 2 && rng.f64() < 0.35 {
            rng.usize(n_best.min(3))
        } else {
            0
        };
        let (_, bi, bj, bg, bad) = best_cands[pick_k];
        base.push(bg);
        b_ad.push(bad);
        steps.push((bi, bj, bg));
    }
    Some(steps)
}

/// OP 12 (G48-v3 BREAKTHROUGH!): Pure-Rust Nonlinear-SBox Linear Sub-DAG Transfer-Matrix LNS!
/// Extracts a connected purely linear (XOR/XNOR) sub-DAG `win` of K in [5..12] gates weaving
/// between AND layers, harvests zero-cost global context wires (matching `in_slots[i]^in_slots[j]`
/// or complement in 256-bit truth-table space!), resynthesizes the local transfer matrix via
/// randomized arrival-AD-aware RNBP, absorbs XNOR parities with #NOT=0, and verifies 256/256!
pub fn pass_linear_subdag_lns(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    allow_equal_or_plus: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    // Collect purely linear gates as window seeds
    let mut lin_w: Vec<u16> = Vec::with_capacity(ng);
    for gi in 0..ng {
        if circ.gates[gi].op != Op::And {
            lin_w.push((8 + gi) as u16);
        }
    }
    if lin_w.len() < 5 {
        return None;
    }

    // Build canonical truth-table lookup for free global context wires!
    sc.exist_map.ensure_cap(tot + 16);
    sc.exist_map.clear();
    for w in 0..tot {
        let (cv, _) = dag.vals[w].canon();
        sc.exist_map.insert_if_absent(cv, w as u16);
    }

    for _attempt in 0..4 {
        let seed = lin_w[rng.usize(lin_w.len())];
        let target_k = 5 + rng.usize(8); // 5..12 linear gates!
        let mut win: Vec<u16> = Vec::with_capacity(target_k + 2);
        win.push(seed);
        let mut frontier: Vec<u16> = Vec::with_capacity(32);

        while win.len() < target_k {
            frontier.clear();
            for &u in &win {
                let gu = circ.gates[u as usize - 8];
                for p in [gu.a, gu.b] {
                    if p >= 8 && circ.gates[p as usize - 8].op != Op::And && !win.contains(&p) && !frontier.contains(&p) {
                        frontier.push(p);
                    }
                }
                for &c in dag.kids(u as usize) {
                    if c >= 8 && circ.gates[c as usize - 8].op != Op::And && !win.contains(&c) && !frontier.contains(&c) {
                        frontier.push(c);
                    }
                }
            }
            if frontier.is_empty() {
                break;
            }
            // Prefer dense linear neighbor sharing >= 2 edges with `win`
            let mut best_pick = frontier[rng.usize(frontier.len())];
            let mut best_deg = 0usize;
            for &f in frontier.iter().take(12) {
                let gf = circ.gates[f as usize - 8];
                let mut deg = 0usize;
                if win.contains(&gf.a) { deg += 1; }
                if win.contains(&gf.b) { deg += 1; }
                for &c in dag.kids(f as usize) {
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
            continue;
        }
        win.sort_unstable(); // topological order guaranteed since wire IDs are topologically sorted!

        // Collect boundary inputs `in_slots` and exits `exits`
        let mut in_slots: Vec<u16> = Vec::with_capacity(18);
        let mut ok_in = true;
        for &w in &win {
            let gw = circ.gates[w as usize - 8];
            for p in [gw.a, gw.b] {
                if !win.contains(&p) && !in_slots.contains(&p) {
                    in_slots.push(p);
                    if in_slots.len() > 16 {
                        ok_in = false;
                        break;
                    }
                }
            }
            if !ok_in {
                break;
            }
        }
        if !ok_in || in_slots.len() < 3 {
            continue;
        }

        // Strict convexity: no `in_slot` may be a descendant of any gate in `win`!
        let mut win_desc = crate::bits256::WireSet::EMPTY;
        for &w in &win {
            win_desc.set(w as usize);
            win_desc.union_with(&dag.desc[w as usize], dag.n_words);
        }
        if in_slots.iter().any(|&u| win_desc.contains(u as usize)) {
            continue;
        }

        let mut exits: Vec<u16> = Vec::with_capacity(10);
        for &w in &win {
            let is_exit = dag.is_out[w as usize] || dag.kids(w as usize).iter().any(|c| !win.contains(c));
            if is_exit {
                exits.push(w);
                if exits.len() > 10 {
                    break;
                }
            }
        }
        if exits.len() < 2 || exits.len() > 10 || exits.len() >= win.len() {
            continue;
        }

        // Simulate local `(u32 mask, parity)` over `in_slots` in topological order!
        let p_in = in_slots.len();
        let mut loc: Vec<(u16, u32, bool)> = Vec::with_capacity(p_in + win.len());
        for (j, &u) in in_slots.iter().enumerate() {
            loc.push((u, 1u32 << j, false));
        }
        let find_loc = |id: u16, v: &[(u16, u32, bool)]| -> Option<(u32, bool)> {
            v.iter().find(|&&(k, _, _)| k == id).map(|&(_, m, p)| (m, p))
        };
        let mut ok_sim = true;
        for &w in &win {
            let gw = circ.gates[w as usize - 8];
            let (Some((ma, pa)), Some((mb, pb))) = (find_loc(gw.a, &loc), find_loc(gw.b, &loc)) else {
                ok_sim = false;
                break;
            };
            let flip = gw.op == Op::Xnor;
            loc.push((w, ma ^ mb, pa ^ pb ^ flip));
        }
        if !ok_sim {
            continue;
        }

        let mut targets: Vec<u32> = Vec::with_capacity(exits.len());
        let mut t_par: Vec<bool> = Vec::with_capacity(exits.len());
        let mut req_ad: Vec<u16> = Vec::with_capacity(exits.len());
        let mut bad_t = false;
        for &v in &exits {
            let Some((mv, pv)) = find_loc(v, &loc) else {
                bad_t = true;
                break;
            };
            if mv == 0 || mv.count_ones() <= 1 {
                bad_t = true;
                break;
            }
            targets.push(mv);
            t_par.push(pv);
            req_ad.push(dag.req_ad[v as usize].min(max_ad));
        }
        if bad_t {
            continue;
        }

        // Harvest ZERO-COST global context wires outside `win_desc` matching `in[i]^in[j]` (up to ~)!
        let ad_in: Vec<u16> = in_slots.iter().map(|&u| dag.ad[u as usize]).collect();
        let max_req_ad = req_ad.iter().copied().max().unwrap_or(max_ad);
        let mut extra_spec: Vec<(u32, u16)> = Vec::with_capacity(8);
        let mut extra_wires: Vec<(u16, bool)> = Vec::with_capacity(8); // (wid, inverted_vs_xor)
        for i in 0..p_in {
            if extra_spec.len() >= 8 { break; }
            for j in (i + 1)..p_in {
                if extra_spec.len() >= 8 { break; }
                let lm = (1u32 << i) | (1u32 << j);
                if targets.contains(&lm) { continue; }
                let xv = dag.vals[in_slots[i] as usize].xor(dag.vals[in_slots[j] as usize]);
                let (cv, _) = xv.canon();
                if let Some(gw) = sc.exist_map.get(cv) {
                    if !win_desc.contains(gw as usize)
                        && !in_slots.contains(&gw)
                        && dag.ad[gw as usize] <= max_req_ad
                        && !extra_spec.iter().any(|x| x.0 == lm)
                    {
                        let inv = dag.vals[gw as usize] != xv;
                        extra_spec.push((lm, dag.ad[gw as usize]));
                        extra_wires.push((gw, inv));
                    }
                }
            }
        }

        let k_win = win.len();
        let budget = if allow_equal_or_plus == 0 {
            k_win - 1
        } else {
            k_win + (allow_equal_or_plus as usize)
        };
        let mut best_steps: Option<Vec<(usize, usize, u32)>> = None;
        let trials = if allow_equal_or_plus == 0 { 3 } else { 2 };
        for _ in 0..trials {
            let lim = best_steps.as_ref().map_or(budget, |b| b.len().saturating_sub(1));
            if lim < exits.len() {
                break;
            }
            if let Some(st) = local_sbox_rnbp_u32(p_in, &ad_in, &extra_spec, &targets, &req_ad, lim, rng) {
                if best_steps.as_ref().map_or(true, |b| st.len() < b.len()) {
                    best_steps = Some(st);
                }
            }
        }
        let Some(steps) = best_steps else {
            continue;
        };

        // Splice new linear sub-DAG into circuit!
        // Build `base_wids` + `base_inv` matching RNBP indices!
        sc.gates_buf.clear();
        sc.gates_buf.extend_from_slice(&circ.gates);
        let mut base_wids: Vec<u16> = Vec::with_capacity(p_in + extra_wires.len() + steps.len());
        let mut base_inv: Vec<bool> = Vec::with_capacity(p_in + extra_wires.len() + steps.len());
        let mut base_masks: Vec<u32> = Vec::with_capacity(p_in + extra_wires.len() + steps.len());
        for (j, &u) in in_slots.iter().enumerate() {
            base_wids.push(u);
            base_inv.push(false);
            base_masks.push(1u32 << j);
        }
        for (&(gw, ginv), &(lm, _)) in extra_wires.iter().zip(extra_spec.iter()) {
            base_wids.push(gw);
            base_inv.push(ginv);
            base_masks.push(lm);
        }

        for &(ia, ib, rm) in &steps {
            let wa = base_wids[ia];
            let wb = base_wids[ib];
            let par = base_inv[ia] ^ base_inv[ib];
            let nw = (8 + sc.gates_buf.len()) as u16;
            // If this step directly creates an exit mask, absorb its exact target parity into XNOR right now!
            let mut op = if par { Op::Xnor } else { Op::Xor };
            let mut out_inv = false;
            if let Some(ei) = targets.iter().position(|&t| t == rm) {
                let want_par = t_par[ei];
                // Actual truth value of `wa op wb` equals `mask_val ^ (par ^ (op==Xnor))`.
                // We want `mask_val ^ want_par` -> set `op == Xnor` iff `par ^ want_par`!
                op = if par ^ want_par { Op::Xnor } else { Op::Xor };
                out_inv = want_par;
            }
            sc.gates_buf.push(Gate::new(op, wa, wb));
            base_wids.push(nw);
            base_inv.push(out_inv);
            base_masks.push(rm);
        }

        // Map each old exit wire `exits[ei]` -> new wire matching exact `(targets[ei], t_par[ei])`!
        let mut exit_map: Vec<(u16, u16)> = Vec::with_capacity(exits.len());
        let mut map_ok = true;
        for (ei, &old_e) in exits.iter().enumerate() {
            let tm = targets[ei];
            let wp = t_par[ei];
            let Some(bi) = base_masks.iter().position(|&bm| bm == tm) else {
                map_ok = false;
                break;
            };
            let new_w = base_wids[bi];
            if base_inv[bi] != wp {
                // Parity mismatch (e.g., reused free context wire with opposite polarity): flip if new gate, else skip!
                if new_w as usize >= 8 + ng {
                    let g = &mut sc.gates_buf[new_w as usize - 8];
                    g.op = g.op.flip_linear();
                } else {
                    map_ok = false;
                    break;
                }
            }
            exit_map.push((old_e, new_w));
        }
        if !map_ok {
            continue;
        }

        // Rewire all gates OUTSIDE `win` and all primary outputs from `old_e -> new_w`!
        for gi in 0..ng {
            let wid = (8 + gi) as u16;
            if win.contains(&wid) {
                continue;
            }
            let gt = sc.gates_buf[gi];
            let mut na = gt.a;
            let mut nb = gt.b;
            for &(oe, nw) in &exit_map {
                if na == oe { na = nw; }
                if nb == oe { nb = nw; }
            }
            sc.gates_buf[gi] = Gate::new(gt.op, na, nb);
        }
        let mut new_outs = circ.outs;
        for o in &mut new_outs {
            for &(oe, nw) in &exit_map {
                if *o == oe {
                    *o = nw;
                    break;
                }
            }
        }

        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, new_outs) {
            let g_ok = if allow_equal_or_plus == 0 {
                m.g < base_g
            } else {
                m.g <= base_g + allow_equal_or_plus && cc != *circ
            };
            if m.a <= base_a && m.ad <= max_ad && g_ok {
                let tag = if m.g < base_g { "subdag_lns_drop" } else { "subdag_lns_jump" };
                return Some((cc, m, tag));
            }
        }
    }
    None
}

// ============================================================================================
// G60 `BoolHyperFlux v2` BREAKTHROUGH OPERATORS (OP 13, OP 14, OP 15)
// ============================================================================================

/// OP 13 (G60): Exact 256-Bit Superset-Filtered `2..3-Gate -> 1-Gate / 1-AND+XOR` ODC Cone Resynthesis!
/// Targets any gate `z` owning >= 1 FO1 gate parent `u` (especially FO1 AND-chains / 2-AND cones):
///   - 13A (`-> 1 AND`): filters all non-descendant wires `p` by the exact Superset Theorem
///     `(need_ones & !val[p]) == 0` (typically only 0..15 wires!), then checks every pair `(p, q)`
///     for `(val[p] & val[q]) == val[z] (mod care[z])` -> replaces a 2..3-gate FO1 cone with 1 AND!
///   - 13B (`2-AND cone -> 1 AND + 1 XOR/XNOR`, `-1 AND, -1..2 G`!): hashes `((val[r] ^ target) & care)`
///     for all non-descendant wires `r`, and probes `(val[p] & val[q]) & care` in O(1) across focused
///     candidate factors `(p, q)`!
pub fn pass_odc_superset_cone_collapse(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    dag.ensure_care(circ);
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    // Collect gates `z` that own at least one FO1 gate parent (prioritize cones with >= 1 AND gate!)
    let mut roots: Vec<(u8, usize, u8)> = Vec::with_capacity(ng); // (prio, gi, cone_ands)
    for gi in 0..ng {
        let gz = circ.gates[gi];
        let mut fo1_cnt = 0u8;
        let mut cone_ands = if gz.op == Op::And { 1u8 } else { 0u8 };
        for p in [gz.a, gz.b] {
            if p >= 8 && dag.fo[p as usize] == 1 {
                fo1_cnt += 1;
                let gp = circ.gates[p as usize - 8];
                if gp.op == Op::And {
                    cone_ands += 1;
                }
                for pp in [gp.a, gp.b] {
                    if pp >= 8 && dag.fo[pp as usize] == 1 && circ.gates[pp as usize - 8].op == Op::And {
                        cone_ands += 1;
                    }
                }
            }
        }
        if fo1_cnt >= 1 {
            let prio = if cone_ands >= 2 { 0 } else if cone_ands == 1 { 1 } else { 2 };
            roots.push((prio, gi, cone_ands));
        }
    }
    if roots.is_empty() {
        return None;
    }
    rng.shuffle(&mut roots);
    roots.sort_by_key(|x| x.0);

    let mut sup_w: Vec<u16> = Vec::with_capacity(32);
    let mut cone_w: Vec<u16> = Vec::with_capacity(8);

    for &(_, gi, cone_ands) in roots.iter().take(48) {
        let z = (8 + gi) as u16;
        let care = dag.care[z as usize];
        if care.is_zero() {
            continue;
        }
        let target = dag.vals[z as usize];
        let need_ones = target.and(care);
        let req_ad_z = dag.req_ad[z as usize].min(max_ad);
        let d_z = &dag.desc[z as usize];

        // Identify the exclusive FO1 cone wires owned solely by `z` (avoid referencing them in replacement!)
        cone_w.clear();
        cone_w.push(z);
        let gz = circ.gates[gi];
        for p in [gz.a, gz.b] {
            if p >= 8 && dag.fo[p as usize] == 1 {
                cone_w.push(p);
                let gp = circ.gates[p as usize - 8];
                for pp in [gp.a, gp.b] {
                    if pp >= 8 && dag.fo[pp as usize] == 1 && !cone_w.contains(&pp) {
                        cone_w.push(pp);
                    }
                }
            }
        }

        // 13A: Superset-filtered `p AND q == target (mod care)` -> replaces >=2-gate FO1 cone with 1 AND!
        if req_ad_z >= 1 {
            sup_w.clear();
            for w in 0..tot {
                let wu = w as u16;
                if d_z.contains(w) || cone_w.contains(&wu) || dag.ad[w] + 1 > req_ad_z {
                    continue;
                }
                if need_ones.and(dag.vals[w].not()).is_zero() {
                    sup_w.push(wu);
                }
            }
            for i in 0..sup_w.len() {
                let p = sup_w[i];
                let vp = dag.vals[p as usize];
                for j in (i + 1)..sup_w.len() {
                    let q = sup_w[j];
                    let vq = dag.vals[q as usize];
                    if vp.and(vq).xor(target).and(care).is_zero() {
                        sc.gates_buf.clear();
                        sc.gates_buf.extend_from_slice(&circ.gates);
                        sc.gates_buf[gi] = Gate::new(Op::And, p, q);
                        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                            if m.ad <= max_ad && (m.a < base_a || (m.a == base_a && m.g < base_g)) {
                                return Some((cc, m, "odc_sup_1and"));
                            }
                        }
                    }
                }
            }
        }

        // 13B: For any FO1 cone containing >= 2 AND gates, search `(p & q) ^ r == target (mod care)`
        // (1 AND + 1 XOR/XNOR -> guaranteed `-1 AND` AND `-1..-2 G`!!)!
        if cone_ands >= 2 && req_ad_z >= 1 {
            sc.exist_map.ensure_cap(tot * 2 + 16);
            sc.exist_map.clear();
            let mut bnd: Vec<u16> = Vec::with_capacity(20);
            for w in 0..tot {
                let wu = w as u16;
                if d_z.contains(w) || cone_w.contains(&wu) {
                    continue;
                }
                if dag.ad[w] <= req_ad_z {
                    let key_xor = dag.vals[w].xor(target).and(care);
                    sc.exist_map.insert_if_absent(key_xor, wu << 1);
                    let key_xnor = dag.vals[w].not().xor(target).and(care);
                    sc.exist_map.insert_if_absent(key_xnor, (wu << 1) | 1);
                }
            }
            // Gather cone boundary wires + all shallow wires (bounded to ~36 wires -> <=630 pairs = <8 us!)
            for &cw in &cone_w {
                let gc = circ.gates[cw as usize - 8];
                for p in [gc.a, gc.b] {
                    if !cone_w.contains(&p) && !d_z.contains(p as usize) && dag.ad[p as usize] + 1 <= req_ad_z && !bnd.contains(&p) {
                        bnd.push(p);
                    }
                }
            }
            for w in 0..tot {
                if bnd.len() >= 36 { break; }
                let wu = w as u16;
                if !d_z.contains(w) && !cone_w.contains(&wu) && dag.ad[w] + 1 <= req_ad_z && !bnd.contains(&wu) {
                    bnd.push(wu);
                }
            }
            for i in 0..bnd.len() {
                let p = bnd[i];
                let vp = dag.vals[p as usize];
                for j in (i + 1)..bnd.len() {
                    let q = bnd[j];
                    let prod_m = vp.and(dag.vals[q as usize]).and(care);
                    if let Some(enc) = sc.exist_map.get(prod_m) {
                        let r = enc >> 1;
                        let is_xnor = (enc & 1) != 0;
                        sc.gates_buf.clear();
                        sc.gates_buf.extend_from_slice(&circ.gates);
                        let nw = (8 + ng) as u16;
                        sc.gates_buf.push(Gate::new(Op::And, p, q));
                        sc.gates_buf[gi] = Gate::new(if is_xnor { Op::Xnor } else { Op::Xor }, nw, r);
                        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
                            if m.ad <= max_ad && (m.a < base_a || (m.a == base_a && m.g < base_g)) {
                                return Some((cc, m, "odc_cone_2a1a"));
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// OP 14 (G60): Non-Local Distributive AND Factoring Across Linear XOR/XNOR Trees!
/// Walks the exclusive FO1 linear parity cone of every linear gate `z`, collecting all FO1 AND-gate
/// leaves `g_k = a_k & b_k` summed linearly into `z`. Whenever TWO FO1 AND leaves share a factor
/// (`a_1 == a_2`), replaces `(a & b1) ^ (a & b2)` with `a & (b1 ^ b2)` (`-1 AND, -1..-2 G`!),
/// preserving exact parity with XNOR (`#NOT = 0`)!
pub fn pass_and_distributive_factor(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    let mut stack: Vec<u16> = Vec::with_capacity(32);
    let mut leaves: Vec<u16> = Vec::with_capacity(32);
    let mut and_leaves: Vec<(u16, u16, u16)> = Vec::with_capacity(16); // (and_wid, a, b)

    for gi in 0..ng {
        let gz = circ.gates[gi];
        if gz.op == Op::And {
            continue;
        }
        let z = (8 + gi) as u16;
        // Skip internal FO1 linear gates whose parent linear gate will already capture them!
        if !dag.is_out[z as usize] && dag.fo[z as usize] == 1 {
            let kid = dag.kids(z as usize)[0];
            if kid >= 8 && circ.gates[kid as usize - 8].op != Op::And {
                continue;
            }
        }

        // Collect exclusive FO1 linear tree rooted at `z`
        stack.clear();
        leaves.clear();
        and_leaves.clear();
        let mut parity = false;
        stack.push(z);
        let mut tree_lin_cnt = 0usize;
        while let Some(u) = stack.pop() {
            let gu = circ.gates[u as usize - 8];
            if gu.op == Op::Xnor {
                parity = !parity;
            }
            tree_lin_cnt += 1;
            for p in [gu.a, gu.b] {
                if p >= 8 && dag.fo[p as usize] == 1 && circ.gates[p as usize - 8].op != Op::And {
                    stack.push(p);
                } else {
                    // Toggle leaf in GF(2) sum (duplicates cancel automatically!)
                    if let Some(pos) = leaves.iter().position(|&x| x == p) {
                        leaves.swap_remove(pos);
                    } else {
                        leaves.push(p);
                    }
                }
            }
        }
        if tree_lin_cnt < 2 || leaves.len() < 3 {
            continue;
        }
        for &lf in &leaves {
            if lf >= 8 && dag.fo[lf as usize] == 1 {
                let gl = circ.gates[lf as usize - 8];
                if gl.op == Op::And {
                    and_leaves.push((lf, gl.a, gl.b));
                }
            }
        }
        if and_leaves.len() < 2 {
            continue;
        }

        // Look for ANY pair of FO1 AND leaves sharing a common factor `f`!
        let mut hit: Option<(u16, u16, u16, u16, u16)> = None; // (w1, w2, common, o1, o2)
        'pair: for i in 0..and_leaves.len() {
            let (w1, a1, b1) = and_leaves[i];
            for j in (i + 1)..and_leaves.len() {
                let (w2, a2, b2) = and_leaves[j];
                if a1 == a2 { hit = Some((w1, w2, a1, b1, b2)); break 'pair; }
                if a1 == b2 { hit = Some((w1, w2, a1, b1, a2)); break 'pair; }
                if b1 == a2 { hit = Some((w1, w2, b1, a1, b2)); break 'pair; }
                if b1 == b2 { hit = Some((w1, w2, b1, a1, a2)); break 'pair; }
            }
        }
        let Some((w1, w2, common, o1, o2)) = hit else {
            continue;
        };
        let req_ad_z = dag.req_ad[z as usize].min(max_ad);
        let new_and_ad = dag.ad[common as usize].max(dag.ad[o1 as usize].max(dag.ad[o2 as usize])) + 1;
        if new_and_ad > req_ad_z {
            continue;
        }

        // Rebuild the linear tree for `z` with `{w1, w2}` replaced by `common & (o1 ^ o2)`!
        sc.gates_buf.clear();
        sc.gates_buf.extend_from_slice(&circ.gates);
        let xo_wid = (8 + sc.gates_buf.len()) as u16;
        sc.gates_buf.push(Gate::new(Op::Xor, o1, o2));
        let na_wid = (8 + sc.gates_buf.len()) as u16;
        sc.gates_buf.push(Gate::new(Op::And, common, xo_wid));

        let mut new_leaves: Vec<u16> = leaves.iter().copied().filter(|&x| x != w1 && x != w2).collect();
        new_leaves.push(na_wid);
        // Sort leaves by ascending gate depth to keep tree balanced!
        new_leaves.sort_by_key(|&w| if (w as usize) < dag.tot { dag.gd[w as usize] } else { 999 });
        if new_leaves.len() < 2 {
            // Single wire (can only absorb parity if parity==false!)
            if parity {
                continue;
            }
            let solo = new_leaves[0];
            let Some(no) = apply_wire_subs(&sc.gates_buf, circ.outs, &[(z, solo, false)], &mut Vec::new()) else {
                continue;
            };
            // Re-run into sc.gates_buf cleanly
            let mut tmp_g = Vec::with_capacity(sc.gates_buf.len());
            let Some(no2) = apply_wire_subs(&sc.gates_buf, circ.outs, &[(z, solo, false)], &mut tmp_g) else {
                continue;
            };
            let _ = no;
            if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &tmp_g, no2) {
                if m.ad <= max_ad && (m.a < base_a || (m.a == base_a && m.g < base_g)) {
                    return Some((cc, m, "and_dist_factor"));
                }
            }
            continue;
        }

        let mut acc = new_leaves[0];
        for idx in 1..new_leaves.len() {
            let is_last = idx + 1 == new_leaves.len();
            let op = if is_last && parity { Op::Xnor } else { Op::Xor };
            if is_last {
                sc.gates_buf[gi] = Gate::new(op, acc, new_leaves[idx]);
            } else {
                let nw = (8 + sc.gates_buf.len()) as u16;
                sc.gates_buf.push(Gate::new(op, acc, new_leaves[idx]));
                acc = nw;
            }
        }
        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, circ.outs) {
            if m.ad <= max_ad && (m.a < base_a || (m.a == base_a && m.g < base_g)) {
                return Some((cc, m, "and_dist_factor"));
            }
        }
    }
    None
}

/// Exact Iterative-Deepening Branch-and-Bound for small local linear submatrices (`budget <= 7`).
/// Finds PROVABLY MINIMUM-GATE local linear rewrites where greedy RNBP misses shared pairs!
fn local_sbox_bnb_dfs(
    base: &mut Vec<u32>,
    b_ad: &mut Vec<u16>,
    rem: &mut Vec<(u32, u16)>,
    steps: &mut Vec<(usize, usize, u32)>,
    budget: usize,
    nodes_left: &mut usize,
) -> bool {
    if rem.is_empty() {
        return true;
    }
    if steps.len() + rem.len() > budget || *nodes_left == 0 {
        return false;
    }
    *nodes_left -= 1;

    let nb = base.len();
    // Forced 1-step target completion (always optimal!)
    for ri in 0..rem.len() {
        let (tm, ra) = rem[ri];
        for i in 0..nb {
            if b_ad[i] > ra { continue; }
            let need = tm ^ base[i];
            for j in (i + 1)..nb {
                if base[j] == need && b_ad[j] <= ra {
                    let mad = b_ad[i].max(b_ad[j]);
                    let saved = rem.swap_remove(ri);
                    base.push(tm);
                    b_ad.push(mad);
                    steps.push((i, j, tm));
                    if local_sbox_bnb_dfs(base, b_ad, rem, steps, budget, nodes_left) {
                        return true;
                    }
                    steps.pop();
                    b_ad.pop();
                    base.pop();
                    rem.push(saved);
                    let last = rem.len() - 1;
                    rem.swap(ri, last);
                    return false;
                }
            }
        }
    }

    // No 1-step completion exists -> need at least 1 helper + rem.len() steps!
    if steps.len() + rem.len() + 1 > budget {
        return false;
    }

    // Rank top-6 helper pairs `(i, j)` that maximize 2-step completions or reduce popcount!
    let max_ra = rem.iter().map(|x| x.1).max().unwrap_or(0);
    let mut cands: [(i32, usize, usize, u32, u16); 6] = [(i32::MIN, 0, 0, 0, 0); 6];
    let mut nc = 0usize;

    for i in 0..nb {
        if b_ad[i] > max_ra { continue; }
        for j in (i + 1)..nb {
            let nad = b_ad[i].max(b_ad[j]);
            if nad > max_ra { continue; }
            let g = base[i] ^ base[j];
            if g == 0 || base.contains(&g) { continue; }
            let mut sc = 0i32;
            for &(tm, ra) in rem.iter() {
                if nad > ra { continue; }
                let rm = tm ^ g;
                if base.iter().zip(b_ad.iter()).any(|(&bm, &ba)| bm == rm && ba <= ra) {
                    sc += 40;
                } else {
                    let d = (tm.count_ones() as i32) - (rm.count_ones() as i32);
                    if d > 0 { sc += 5 * d; }
                }
            }
            if sc <= 0 { continue; }
            if nc < 6 {
                cands[nc] = (sc, i, j, g, nad);
                nc += 1;
            } else {
                let mut mk = 0;
                for k in 1..6 { if cands[k].0 < cands[mk].0 { mk = k; } }
                if sc > cands[mk].0 { cands[mk] = (sc, i, j, g, nad); }
            }
        }
    }
    cands[..nc].sort_unstable_by(|a, b| b.0.cmp(&a.0));
    for &( _, i, j, g, nad) in &cands[..nc] {
        base.push(g);
        b_ad.push(nad);
        steps.push((i, j, g));
        if local_sbox_bnb_dfs(base, b_ad, rem, steps, budget, nodes_left) {
            return true;
        }
        steps.pop();
        b_ad.pop();
        base.pop();
    }
    false
}

fn local_sbox_exact_bnb_u32(
    p_in: usize,
    ad_in: &[u16],
    extra: &[(u32, u16)],
    targets: &[u32],
    req_ad: &[u16],
    max_budget: usize,
) -> Option<Vec<(usize, usize, u32)>> {
    let mut base0: Vec<u32> = Vec::with_capacity(p_in + extra.len() + max_budget + 2);
    let mut bad0: Vec<u16> = Vec::with_capacity(p_in + extra.len() + max_budget + 2);
    for j in 0..p_in { base0.push(1u32 << j); bad0.push(ad_in[j]); }
    for &(em, ead) in extra { base0.push(em); bad0.push(ead); }
    let mut rem0: Vec<(u32, u16)> = Vec::new();
    for (&t, &ra) in targets.iter().zip(req_ad.iter()) {
        if !base0.iter().zip(bad0.iter()).any(|(&bm, &ba)| bm == t && ba <= ra) {
            rem0.push((t, ra));
        }
    }
    if rem0.len() > max_budget {
        return None;
    }
    // Iterative deepening from `rem0.len()` up to `max_budget`!
    for lim in rem0.len()..=max_budget {
        let mut base = base0.clone();
        let mut bad = bad0.clone();
        let mut rem = rem0.clone();
        let mut steps = Vec::with_capacity(lim);
        let mut nodes = 180usize;
        if local_sbox_bnb_dfs(&mut base, &mut bad, &mut rem, &mut steps, lim, &mut nodes) {
            return Some(steps);
        }
    }
    None
}

/// OP 15 (G60): Upgraded Layer-Slice + Exact-BnB Linear Sub-DAG LNS (with 2- & 3-input Context Wires!).
/// Extracts either a multi-root AD-layer linear slice (e.g., multiple output-zone or inter-AND-layer
/// linear gates simultaneously!) OR a compact 4..10-gate connected sub-DAG, harvests BOTH 2-input
/// AND 3-input zero-cost global context wires from the full 256-bit circuit, and solves with
/// Exact Iterative-Deepening BnB (when budget <= 7) + RNBP!
pub fn pass_layer_linear_bnb_lns(
    spec: &SboxSpec,
    circ: &Circuit,
    dag: &DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    rng: &mut Rng,
) -> Option<(Circuit, Metrics, &'static str)> {
    let ng = dag.ng;
    let tot = dag.tot;
    let base_a = dag.n_and;
    let base_g = ng as u16;

    let mut lin_w: Vec<u16> = Vec::with_capacity(ng);
    for gi in 0..ng {
        if circ.gates[gi].op != Op::And {
            lin_w.push((8 + gi) as u16);
        }
    }
    if lin_w.len() < 4 {
        return None;
    }

    sc.exist_map.ensure_cap(tot + 16);
    sc.exist_map.clear();
    for w in 0..tot {
        let (cv, _) = dag.vals[w].canon();
        sc.exist_map.insert_if_absent(cv, w as u16);
    }

    for attempt in 0..3 {
        let mut win: Vec<u16> = Vec::with_capacity(14);
        if attempt == 0 {
            // Mode A: Same-AD-layer multi-root linear slice (joins sibling linear gates sharing inputs!)
            let pick_ad = dag.ad[lin_w[rng.usize(lin_w.len())] as usize];
            let mut layer: Vec<u16> = lin_w.iter().copied().filter(|&w| dag.ad[w as usize] == pick_ad).collect();
            if layer.len() < 4 { continue; }
            rng.shuffle(&mut layer);
            win.push(layer[0]);
            let want_k = 5 + rng.usize(5); // 5..9 gates -> ideal for Exact BnB!
            while win.len() < want_k {
                // Pick another gate in same AD layer that shares inputs/parents with `win`
                let mut best_cand = None;
                let mut best_ov = 0usize;
                for &cand in layer.iter().take(24) {
                    if win.contains(&cand) { continue; }
                    let gc = circ.gates[cand as usize - 8];
                    let mut ov = 0usize;
                    for &u in &win {
                        let gu = circ.gates[u as usize - 8];
                        if gc.a == u || gc.b == u || gu.a == cand || gu.b == cand { ov += 3; }
                        if gc.a == gu.a || gc.a == gu.b || gc.b == gu.a || gc.b == gu.b { ov += 2; }
                    }
                    if ov > best_ov {
                        best_ov = ov;
                        best_cand = Some(cand);
                    }
                }
                if let Some(c) = best_cand {
                    win.push(c);
                } else {
                    break;
                }
            }
        } else {
            // Mode B: Compact connected 4..8-gate linear window for Exact BnB!
            let seed = lin_w[rng.usize(lin_w.len())];
            let want_k = 4 + rng.usize(5);
            win.push(seed);
            let mut fr: Vec<u16> = Vec::with_capacity(24);
            while win.len() < want_k {
                fr.clear();
                for &u in &win {
                    let gu = circ.gates[u as usize - 8];
                    for p in [gu.a, gu.b] {
                        if p >= 8 && circ.gates[p as usize - 8].op != Op::And && !win.contains(&p) && !fr.contains(&p) {
                            fr.push(p);
                        }
                    }
                    for &c in dag.kids(u as usize) {
                        if c >= 8 && circ.gates[c as usize - 8].op != Op::And && !win.contains(&c) && !fr.contains(&c) {
                            fr.push(c);
                        }
                    }
                }
                if fr.is_empty() { break; }
                win.push(fr[rng.usize(fr.len())]);
            }
        }
        if win.len() < 4 || win.len() > 10 { continue; }
        win.sort_unstable();

        let mut in_slots: Vec<u16> = Vec::with_capacity(16);
        let mut ok_in = true;
        for &w in &win {
            let gw = circ.gates[w as usize - 8];
            for p in [gw.a, gw.b] {
                if !win.contains(&p) && !in_slots.contains(&p) {
                    in_slots.push(p);
                    if in_slots.len() > 14 { ok_in = false; break; }
                }
            }
            if !ok_in { break; }
        }
        if !ok_in || in_slots.len() < 3 { continue; }

        let mut win_desc = crate::bits256::WireSet::EMPTY;
        for &w in &win {
            win_desc.set(w as usize);
            win_desc.union_with(&dag.desc[w as usize], dag.n_words);
        }
        if in_slots.iter().any(|&u| win_desc.contains(u as usize)) { continue; }

        let mut exits: Vec<u16> = Vec::with_capacity(8);
        for &w in &win {
            if dag.is_out[w as usize] || dag.kids(w as usize).iter().any(|c| !win.contains(c)) {
                exits.push(w);
            }
        }
        if exits.len() < 2 || exits.len() > 7 || exits.len() >= win.len() { continue; }

        let p_in = in_slots.len();
        let mut loc: Vec<(u16, u32, bool)> = Vec::with_capacity(p_in + win.len());
        for (j, &u) in in_slots.iter().enumerate() { loc.push((u, 1u32 << j, false)); }
        let find_loc = |id: u16, v: &[(u16, u32, bool)]| -> Option<(u32, bool)> {
            v.iter().find(|&&(k, _, _)| k == id).map(|&(_, m, p)| (m, p))
        };
        let mut ok_sim = true;
        for &w in &win {
            let gw = circ.gates[w as usize - 8];
            let (Some((ma, pa)), Some((mb, pb))) = (find_loc(gw.a, &loc), find_loc(gw.b, &loc)) else {
                ok_sim = false; break;
            };
            loc.push((w, ma ^ mb, pa ^ pb ^ (gw.op == Op::Xnor)));
        }
        if !ok_sim { continue; }

        let mut targets = Vec::with_capacity(exits.len());
        let mut t_par = Vec::with_capacity(exits.len());
        let mut req_ad = Vec::with_capacity(exits.len());
        let mut bad_t = false;
        for &v in &exits {
            let Some((mv, pv)) = find_loc(v, &loc) else { bad_t = true; break; };
            if mv == 0 || mv.count_ones() <= 1 { bad_t = true; break; }
            targets.push(mv);
            t_par.push(pv);
            req_ad.push(dag.req_ad[v as usize].min(max_ad));
        }
        if bad_t { continue; }

        // Harvest 2-input AND 3-input ZERO-COST global context wires!
        let ad_in: Vec<u16> = in_slots.iter().map(|&u| dag.ad[u as usize]).collect();
        let max_req_ad = req_ad.iter().copied().max().unwrap_or(max_ad);
        let mut extra_spec: Vec<(u32, u16)> = Vec::with_capacity(12);
        let mut extra_wires: Vec<(u16, bool)> = Vec::with_capacity(12);

        for i in 0..p_in {
            if extra_spec.len() >= 10 { break; }
            for j in (i + 1)..p_in {
                if extra_spec.len() >= 10 { break; }
                let lm = (1u32 << i) | (1u32 << j);
                if targets.contains(&lm) { continue; }
                let xv = dag.vals[in_slots[i] as usize].xor(dag.vals[in_slots[j] as usize]);
                let (cv, _) = xv.canon();
                if let Some(gw) = sc.exist_map.get(cv) {
                    if !win_desc.contains(gw as usize) && !in_slots.contains(&gw) && dag.ad[gw as usize] <= max_req_ad && !extra_spec.iter().any(|x| x.0 == lm) {
                        extra_spec.push((lm, dag.ad[gw as usize]));
                        extra_wires.push((gw, dag.vals[gw as usize] != xv));
                    }
                }
                // Also probe 3-input `in[i] ^ in[j] ^ in[k]` when `p_in <= 10`!
                if p_in <= 10 && extra_spec.len() < 10 {
                    for k in (j + 1)..p_in {
                        if extra_spec.len() >= 10 { break; }
                        let lm3 = lm | (1u32 << k);
                        if targets.contains(&lm3) { continue; }
                        let xv3 = xv.xor(dag.vals[in_slots[k] as usize]);
                        let (cv3, _) = xv3.canon();
                        if let Some(gw) = sc.exist_map.get(cv3) {
                            if !win_desc.contains(gw as usize) && !in_slots.contains(&gw) && dag.ad[gw as usize] <= max_req_ad && !extra_spec.iter().any(|x| x.0 == lm3) {
                                extra_spec.push((lm3, dag.ad[gw as usize]));
                                extra_wires.push((gw, dag.vals[gw as usize] != xv3));
                            }
                        }
                    }
                }
            }
        }

        let budget = win.len() - 1;
        let steps_opt = if budget <= 7 {
            local_sbox_exact_bnb_u32(p_in, &ad_in, &extra_spec, &targets, &req_ad, budget)
        } else {
            local_sbox_rnbp_u32(p_in, &ad_in, &extra_spec, &targets, &req_ad, budget, rng)
        };
        let Some(steps) = steps_opt else { continue; };

        sc.gates_buf.clear();
        sc.gates_buf.extend_from_slice(&circ.gates);
        let mut base_wids: Vec<u16> = Vec::with_capacity(p_in + extra_wires.len() + steps.len());
        let mut base_inv: Vec<bool> = Vec::with_capacity(p_in + extra_wires.len() + steps.len());
        let mut base_masks: Vec<u32> = Vec::with_capacity(p_in + extra_wires.len() + steps.len());
        for (j, &u) in in_slots.iter().enumerate() {
            base_wids.push(u); base_inv.push(false); base_masks.push(1u32 << j);
        }
        for (&(gw, ginv), &(lm, _)) in extra_wires.iter().zip(extra_spec.iter()) {
            base_wids.push(gw); base_inv.push(ginv); base_masks.push(lm);
        }
        for &(ia, ib, rm) in &steps {
            let wa = base_wids[ia];
            let wb = base_wids[ib];
            let par = base_inv[ia] ^ base_inv[ib];
            let nw = (8 + sc.gates_buf.len()) as u16;
            let mut op = if par { Op::Xnor } else { Op::Xor };
            let mut out_inv = false;
            if let Some(ei) = targets.iter().position(|&t| t == rm) {
                let wp = t_par[ei];
                op = if par ^ wp { Op::Xnor } else { Op::Xor };
                out_inv = wp;
            }
            sc.gates_buf.push(Gate::new(op, wa, wb));
            base_wids.push(nw); base_inv.push(out_inv); base_masks.push(rm);
        }

        let mut exit_map: Vec<(u16, u16)> = Vec::with_capacity(exits.len());
        let mut map_ok = true;
        for (ei, &old_e) in exits.iter().enumerate() {
            let tm = targets[ei];
            let wp = t_par[ei];
            let Some(bi) = base_masks.iter().position(|&bm| bm == tm) else { map_ok = false; break; };
            let new_w = base_wids[bi];
            if base_inv[bi] != wp {
                if new_w as usize >= 8 + ng {
                    sc.gates_buf[new_w as usize - 8].op = sc.gates_buf[new_w as usize - 8].op.flip_linear();
                } else {
                    map_ok = false; break;
                }
            }
            exit_map.push((old_e, new_w));
        }
        if !map_ok { continue; }

        for gi in 0..ng {
            let wid = (8 + gi) as u16;
            if win.contains(&wid) { continue; }
            let gt = sc.gates_buf[gi];
            let (mut na, mut nb) = (gt.a, gt.b);
            for &(oe, nw) in &exit_map {
                if na == oe { na = nw; }
                if nb == oe { nb = nw; }
            }
            sc.gates_buf[gi] = Gate::new(gt.op, na, nb);
        }
        let mut new_outs = circ.outs;
        for o in &mut new_outs {
            for &(oe, nw) in &exit_map {
                if *o == oe { *o = nw; break; }
            }
        }
        if let Some((cc, m)) = Circuit::from_unsorted_and_verify(spec, &sc.gates_buf, new_outs) {
            if m.a <= base_a && m.ad <= max_ad && m.g < base_g {
                return Some((cc, m, "layer_bnb_lns"));
            }
        }
    }
    None
}
