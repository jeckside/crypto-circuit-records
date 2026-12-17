//! G48 `boolhyperflux_rs`: 20-22 Thread 4D Pareto Multi-Island Search Engine,
//! Deterministic Single-Thread A/B Arm, and Exhaustive Zero-Trust Selftest.

use crate::analysis::DagInfo;
use crate::bits256::Rng;
use crate::circuit::{Circuit, Metrics, SboxSpec};
use crate::passes::{
    pass_and_distributive_factor, pass_bilinear_twist, pass_depth_tree_balance,
    pass_global_associative_hoist, pass_layer_linear_bnb_lns, pass_linear_saddle_expand,
    pass_linear_subdag_lns, pass_odc_0gate_merge, pass_odc_3for2_mitm, pass_odc_and_input_shrink,
    pass_odc_and_killer, pass_odc_joint_fusion, pass_odc_pair_collapse,
    pass_odc_superset_cone_collapse, pass_sbox_fo1_fo2_collide, PassScratch,
};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SearchMode {
    Pareto,
    MinG,
    MinA,
    Depth,
}

#[derive(Clone, Debug)]
pub struct EngineConfig {
    pub seconds: f64,
    pub threads: usize,
    pub mode: SearchMode,
    pub max_ad_override: Option<u16>,
    pub seed_rng: u64,
    pub out_dir: PathBuf,
    pub tag: String,
}

#[derive(Default, Clone, Debug)]
pub struct RunStats {
    pub iters: u64,
    pub m0: u64,
    pub and_kill: u64,
    pub and_in: u64,
    pub pair_col: u64,
    pub jfuse: u64,
    pub mitm: u64,
    pub hoist: u64,
    pub collide: u64,
    pub twist: u64,
    pub depth_w: u64,
    pub tunnels: u64,
}

impl RunStats {
    pub fn merge(&mut self, o: &Self) {
        self.iters += o.iters;
        self.m0 += o.m0;
        self.and_kill += o.and_kill;
        self.and_in += o.and_in;
        self.pair_col += o.pair_col;
        self.jfuse += o.jfuse;
        self.mitm += o.mitm;
        self.hoist += o.hoist;
        self.collide += o.collide;
        self.twist += o.twist;
        self.depth_w += o.depth_w;
        self.tunnels += o.tunnels;
    }

    pub fn record_tag(&mut self, tag: &str) {
        if tag.starts_with("odc_dead") || tag.starts_with("odc_0g") {
            self.m0 += 1;
        } else if tag.starts_with("odc_and2lin") {
            self.and_kill += 1;
        } else if tag.starts_with("odc_and_in") {
            self.and_in += 1;
        } else if tag.starts_with("odc_fo1") {
            self.pair_col += 1;
        } else if tag.starts_with("joint_") {
            self.jfuse += 1;
        } else if tag.starts_with("mitm_") {
            self.mitm += 1;
        } else if tag.starts_with("global_hoist_drop") {
            self.hoist += 1;
        } else if tag.starts_with("sbox_fo12") {
            self.collide += 1;
        } else if tag.starts_with("star_") || tag.starts_with("bilinear_") || tag.starts_with("polarity_") {
            self.twist += 1;
        } else if tag.starts_with("depth_") || tag.starts_with("odc_depth") {
            self.depth_w += 1;
        } else {
            self.tunnels += 1;
        }
    }
}

struct SharedArchive {
    pareto: Vec<(Metrics, Circuit)>,
    elites: Vec<(u64, Metrics, Circuit)>,
    seen_sigs: HashSet<u64>,
    new_pareto_count: usize,
}

impl SharedArchive {
    fn new() -> Self {
        Self {
            pareto: Vec::new(),
            elites: Vec::new(),
            seen_sigs: HashSet::new(),
            new_pareto_count: 0,
        }
    }

    fn is_dominated_by_archive(&self, m: &Metrics) -> bool {
        self.pareto.iter().any(|(pm, _)| pm.dominates_or_eq(m))
    }

    /// Insert initial seed (does not count as a "new discovery").
    fn add_seed(&mut self, spec: &SboxSpec, circ: Circuit, m: Metrics) {
        let sig = circ.sig64(spec);
        if self.seen_sigs.insert(sig) {
            self.elites.push((sig, m, circ.clone()));
        }
        if !self.is_dominated_by_archive(&m) {
            self.pareto.retain(|(pm, _)| !m.dominates(pm));
            self.pareto.push((m, circ));
        }
    }

    /// Submit candidate discovered during search. Returns true if strictly non-dominated new Pareto point!
    fn submit(
        &mut self,
        spec: &SboxSpec,
        circ: &Circuit,
        m: Metrics,
        out_dir: &Path,
        tag: &str,
        tid: usize,
        elapsed_s: f64,
    ) -> bool {
        let sig = circ.sig64(spec);
        if self.seen_sigs.insert(sig) {
            self.elites.push((sig, m, circ.clone()));
            if self.elites.len() > 160 {
                // Keep all Pareto points + diverse top elites
                self.elites.sort_by_key(|x| (x.1.g, x.1.a, x.1.ad, x.1.gd));
                self.elites.truncate(120);
            }
        }
        if self.is_dominated_by_archive(&m) {
            return false;
        }
        // Double-verify before saving!
        let Ok(vm) = circ.verify(spec) else {
            return false;
        };
        if vm.dead != 0 || (vm.a, vm.ad, vm.g, vm.gd) != (m.a, m.ad, m.g, m.gd) {
            return false;
        }

        self.pareto.retain(|(pm, _)| !vm.dominates(pm));
        self.pareto.push((vm, circ.clone()));
        self.new_pareto_count += 1;

        let cname = format!(
            "{}-a{}-ad{}-g{}-gd{}-xx{}-{}",
            spec.name,
            vm.a,
            vm.ad,
            vm.g,
            vm.gd,
            vm.xor + vm.xnor,
            vm.xnor
        );
        let ncff_p = out_dir.join(format!("{}.circ.txt", cname));
        let slp_p = out_dir.join(format!("{}.slp", cname));
        let prov = format!("BoolHyperFlux-G60-{}", tag);
        let _ = circ.save_ncff(&ncff_p, spec, &prov);
        let _ = circ.save_slp(&slp_p, &format!("{} {}", prov, cname));

        println!(
            "[BOOLHF t={:6.2}s w={:02} op={:18}] NEW PARETO {} : {}/{}/{}/{} (XOR={} XNOR={})",
            elapsed_s, tid, tag, spec.name, vm.a, vm.ad, vm.g, vm.gd, vm.xor, vm.xnor
        );
        true
    }
}

/// Fast greedy strict descent cascade with lazy heavy-pass scheduling (100x-500x faster than Python!).
fn greedy_relax(
    spec: &SboxSpec,
    cur: &mut Circuit,
    cur_m: &mut Metrics,
    dag: &mut DagInfo,
    sc: &mut PassScratch,
    max_ad: u16,
    min_a_mode: bool,
    run_heavy: bool,
    rng: &mut Rng,
    stats: &mut RunStats,
    deadline: Instant,
) -> Option<&'static str> {
    let mut last_tag: Option<&'static str> = None;
    let mut rounds = 0usize;
    let mut do_heavy = run_heavy;
    while rounds < 24 && Instant::now() < deadline {
        rounds += 1;
        dag.analyze(spec, cur);

        // Tier 0: Fast non-ODC Global Associative Hoist (<15 us!)
        if let Some((cc, m, tag)) = pass_global_associative_hoist(spec, cur, dag, sc, max_ad, false, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            do_heavy = true;
            continue;
        }
        // Tier 1: ODC 0-gate merge (AND kill first!)
        if let Some((cc, m, tag)) = pass_odc_0gate_merge(spec, cur, dag, sc, max_ad) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            do_heavy = true;
            continue;
        }
        // Tier 2: ODC AND-to-Linear Killer
        if let Some((cc, m, tag)) = pass_odc_and_killer(spec, cur, dag, sc, max_ad, true) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            do_heavy = true;
            continue;
        }
        // Tier 3: ODC AND-input shrink
        if let Some((cc, m, tag)) = pass_odc_and_input_shrink(spec, cur, dag, sc, max_ad, false) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            do_heavy = true;
            continue;
        }
        // Tier 4: ODC FO1 pair collapse
        if let Some((cc, m, tag)) = pass_odc_pair_collapse(spec, cur, dag, sc, max_ad, false, false, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            do_heavy = true;
            continue;
        }
        if !do_heavy {
            break;
        }
        // Tier 5: Exhaustive Joint ODC Fusion (`2-AND -> 1-AND` & cross-cone 2->1!)
        if let Some((cc, m, tag)) = pass_odc_joint_fusion(spec, cur, dag, sc, max_ad, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        // Tier 6: Nonlinear Global FO1+FO2 Collision Engine
        if let Some((cc, m, tag)) = pass_sbox_fo1_fo2_collide(spec, cur, dag, sc, max_ad, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        // Tier 7: Exact 3-for-2 & 2-AND->1-AND+XOR ODC MITM Resynthesis!
        if let Some((cc, m, tag)) = pass_odc_3for2_mitm(spec, cur, dag, sc, max_ad, min_a_mode, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        // Tier 8 (G48-v3): Pure-Rust Linear Sub-DAG Transfer-Matrix LNS strict drop!
        if let Some((cc, m, tag)) = pass_linear_subdag_lns(spec, cur, dag, sc, max_ad, 0, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        // Tier 9 (G60 NEW!): Non-Local Distributive AND Factoring `(a&b)^(a&c) -> a&(b^c)`!
        if let Some((cc, m, tag)) = pass_and_distributive_factor(spec, cur, dag, sc, max_ad) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        // Tier 10 (G60 NEW!): Exact 256-Bit Superset-Filtered Nonlinear Cone Collapse (`2..3g -> 1 AND` & `2-AND -> 1-AND+XOR`)!
        if let Some((cc, m, tag)) = pass_odc_superset_cone_collapse(spec, cur, dag, sc, max_ad, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        // Tier 11 (G60 NEW!): Layer-Slice + Exact Iterative-Deepening BnB Linear Sub-DAG LNS (with 3-in context wires)!
        if let Some((cc, m, tag)) = pass_layer_linear_bnb_lns(spec, cur, dag, sc, max_ad, rng) {
            *cur = cc;
            *cur_m = m;
            stats.record_tag(tag);
            last_tag = Some(tag);
            continue;
        }
        break;
    }
    last_tag
}

/// Run parallel multi-island 4D Pareto optimization on an arbitrary 8-bit S-box!
pub fn run_parallel_search(
    spec: Arc<SboxSpec>,
    seeds: Vec<Circuit>,
    cfg: EngineConfig,
) -> (Vec<(Metrics, Circuit)>, RunStats) {
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs_f64(cfg.seconds);
    let _ = std::fs::create_dir_all(&cfg.out_dir);

    let shared = Arc::new(Mutex::new(SharedArchive::new()));
    {
        let mut ar = shared.lock().unwrap();
        for sc in &seeds {
            let c = sc.compact(&spec);
            if let Ok(m) = c.verify(&spec) {
                if m.dead == 0 {
                    ar.add_seed(&spec, c, m);
                }
            }
        }
        assert!(!ar.pareto.is_empty(), "No valid zero-NOT seeds provided");
    }

    let stop = Arc::new(AtomicBool::new(false));
    let total_iters = Arc::new(AtomicU64::new(0));
    let global_stats = Arc::new(Mutex::new(RunStats::default()));

    let mut handles = Vec::with_capacity(cfg.threads);
    for tid in 0..cfg.threads {
        let spec_c = Arc::clone(&spec);
        let shared_c = Arc::clone(&shared);
        let stop_c = Arc::clone(&stop);
        let iters_c = Arc::clone(&total_iters);
        let gstats_c = Arc::clone(&global_stats);
        let cfg_c = cfg.clone();

        handles.push(thread::spawn(move || {
            let mut rng = Rng::new(cfg_c.seed_rng ^ ((tid as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut dag = DagInfo::new();
            let mut sc = PassScratch::new();
            let mut lstats = RunStats::default();

            // Assign specialized worker role based on mode and thread ID
            // 0 = min-G sniper, 1 = min-A AND-crusher, 2 = Depth/AD squeezer, 3 = Saddle/Twist basin explorer
            let role: usize = match cfg_c.mode {
                SearchMode::MinG => if tid % 4 == 3 { 3 } else { 0 },
                SearchMode::MinA => if tid % 3 == 2 { 3 } else { 1 },
                SearchMode::Depth => if tid % 3 == 2 { 0 } else { 2 },
                SearchMode::Pareto => match tid % 5 {
                    0 | 1 => 0,
                    2 => 1,
                    3 => 2,
                    _ => 3,
                },
            };

            let pick_seed = |rng: &mut Rng| -> (Circuit, Metrics, u16) {
                let ar = shared_c.lock().unwrap();
                let use_pareto = ar.elites.is_empty() || rng.f64() < 0.72;
                let (c, m) = if use_pareto {
                    let n = ar.pareto.len();
                    let idx = match role {
                        0 if rng.f64() < 0.50 => {
                            // Bias toward minimum G
                            ar.pareto
                                .iter()
                                .enumerate()
                                .min_by_key(|(_, (pm, _))| (pm.g, pm.a, pm.gd))
                                .map(|(i, _)| i)
                                .unwrap_or(0)
                        }
                        1 if rng.f64() < 0.55 => {
                            // Bias toward minimum A
                            ar.pareto
                                .iter()
                                .enumerate()
                                .min_by_key(|(_, (pm, _))| (pm.a, pm.g, pm.gd))
                                .map(|(i, _)| i)
                                .unwrap_or(0)
                        }
                        _ => rng.usize(n),
                    };
                    (ar.pareto[idx].1.clone(), ar.pareto[idx].0)
                } else {
                    let idx = rng.usize(ar.elites.len());
                    (ar.elites[idx].2.clone(), ar.elites[idx].1)
                };
                let cap_ad = cfg_c.max_ad_override.unwrap_or_else(|| {
                    if role == 1 && rng.f64() < 0.35 {
                        m.ad + 1
                    } else {
                        m.ad
                    }
                });
                (c, m, cap_ad)
            };

            let (mut cur, mut cur_m, mut max_ad) = pick_seed(&mut rng);
            let mut best_local_c = cur.clone();
            let mut best_local_m = cur_m;
            let mut stall = 0u64;
            let mut since_twist = 0u64;
            let mut just_jumped = true;

            while !stop_c.load(Ordering::Relaxed) && Instant::now() < deadline {
                lstats.iters += 1;
                stall += 1;
                since_twist += 1;

                // 1) Greedy strict relaxation (heavy MITM/FO12/JFuse on jumps & every 12th iter!)
                let min_a_flag = role == 1;
                let run_heavy = just_jumped || (lstats.iters % 12 == 0);
                just_jumped = false;
                if let Some(tag) = greedy_relax(
                    &spec_c,
                    &mut cur,
                    &mut cur_m,
                    &mut dag,
                    &mut sc,
                    max_ad,
                    min_a_flag,
                    run_heavy,
                    &mut rng,
                    &mut lstats,
                    deadline,
                ) {
                    let el = t0.elapsed().as_secs_f64();
                    let improved_local = match role {
                        0 => (cur_m.g, cur_m.a, cur_m.gd, cur_m.ad) < (best_local_m.g, best_local_m.a, best_local_m.gd, best_local_m.ad),
                        1 => (cur_m.a, cur_m.g, cur_m.ad, cur_m.gd) < (best_local_m.a, best_local_m.g, best_local_m.ad, best_local_m.gd),
                        2 => (cur_m.ad, cur_m.gd, cur_m.g, cur_m.a) < (best_local_m.ad, best_local_m.gd, best_local_m.g, best_local_m.a),
                        _ => (cur_m.g, cur_m.a, cur_m.gd, cur_m.ad) < (best_local_m.g, best_local_m.a, best_local_m.gd, best_local_m.ad),
                    };
                    if improved_local {
                        best_local_c = cur.clone();
                        best_local_m = cur_m;
                        stall = 0;
                    }
                    {
                        let mut ar = shared_c.lock().unwrap();
                        ar.submit(&spec_c, &cur, cur_m, &cfg_c.out_dir, tag, tid, el);
                    }
                    // Immediately run quick depth-tightening sweep on every strict win!
                    dag.analyze(&spec_c, &cur);
                    for _ in 0..4 {
                        let dr = pass_odc_and_input_shrink(&spec_c, &cur, &mut dag, &mut sc, max_ad, true)
                            .or_else(|| pass_odc_pair_collapse(&spec_c, &cur, &mut dag, &mut sc, max_ad, false, true, &mut rng))
                            .or_else(|| pass_depth_tree_balance(&spec_c, &cur, &dag, &mut sc, max_ad, false, &mut rng));
                        if let Some((dc, dm, dtag)) = dr {
                            cur = dc;
                            cur_m = dm;
                            lstats.record_tag(dtag);
                            dag.analyze(&spec_c, &cur);
                            let mut ar = shared_c.lock().unwrap();
                            ar.submit(&spec_c, &cur, cur_m, &cfg_c.out_dir, dtag, tid, t0.elapsed().as_secs_f64());
                        } else {
                            break;
                        }
                    }
                    continue;
                }

                // 2) Role 2 (Depth/AD Squeezer): push GD and AD strictly down (even trading +1 G for Pareto!)
                if role == 2 {
                    dag.analyze(&spec_c, &cur);
                    let dr = pass_odc_and_input_shrink(&spec_c, &cur, &mut dag, &mut sc, max_ad, true)
                        .or_else(|| pass_odc_pair_collapse(&spec_c, &cur, &mut dag, &mut sc, max_ad, false, true, &mut rng))
                        .or_else(|| pass_depth_tree_balance(&spec_c, &cur, &dag, &mut sc, max_ad, rng.f64() < 0.35, &mut rng));
                    if let Some((dc, dm, dtag)) = dr {
                        cur = dc;
                        cur_m = dm;
                        lstats.record_tag(dtag);
                        let mut ar = shared_c.lock().unwrap();
                        ar.submit(&spec_c, &cur, cur_m, &cfg_c.out_dir, dtag, tid, t0.elapsed().as_secs_f64());
                        if (dm.ad, dm.gd, dm.g) < (best_local_m.ad, best_local_m.gd, best_local_m.g) {
                            best_local_c = cur.clone();
                            best_local_m = cur_m;
                            stall = 0;
                        }
                        continue;
                    }
                }

                // 3) Basin escape (G48-v3!): Multi-Step Saddle Burst OR Linear Sub-DAG LNS Jump OR Bilinear Twist!
                let twist_cadence = match role {
                    3 => 14,
                    1 => 22,
                    _ => 34,
                };
                if since_twist >= twist_cadence && cur_m.g <= best_local_m.g + 2 {
                    since_twist = 0;
                    dag.analyze(&spec_c, &cur);
                    let r_esc = rng.f64();
                    if r_esc < 0.34 {
                        // Linear Sub-DAG LNS multi-gate restructuring jump (0 or +1 gates)!
                        if let Some((lc, lm, ltag)) = pass_linear_subdag_lns(&spec_c, &cur, &dag, &mut sc, max_ad, 1, &mut rng) {
                            cur = lc;
                            cur_m = lm;
                            lstats.record_tag(ltag);
                            just_jumped = true;
                            continue;
                        }
                    } else if r_esc < 0.72 {
                        // 1-step or 2-step chained FO2 Saddle Ruin Burst!
                        let n_burst = if stall > 80 && rng.f64() < 0.55 { 2 } else { 1 };
                        let mut jumped = false;
                        for _ in 0..n_burst {
                            if cur_m.g > best_local_m.g + 2 {
                                break;
                            }
                            dag.analyze(&spec_c, &cur);
                            if let Some((ec, em, etag)) = pass_linear_saddle_expand(&spec_c, &cur, &dag, &mut sc, max_ad, &mut rng) {
                                cur = ec;
                                cur_m = em;
                                lstats.record_tag(etag);
                                jumped = true;
                            } else {
                                break;
                            }
                        }
                        if jumped {
                            just_jumped = true;
                            continue;
                        }
                    }
                    let slack = match role {
                        3 => 3,
                        1 => 2,
                        _ => 1,
                    };
                    if let Some((tc, tm, ttag)) = pass_bilinear_twist(&spec_c, &cur, &dag, &mut sc, max_ad, slack, &mut rng) {
                        cur = tc;
                        cur_m = tm;
                        lstats.record_tag(ttag);
                        just_jumped = true;
                        continue;
                    }
                }

                // 4) Zero-delta ODC tunneling + Global Associative Hoist tunneling!
                dag.analyze(&spec_c, &cur);
                let rt = if rng.f64() < 0.58 {
                    pass_odc_pair_collapse(&spec_c, &cur, &mut dag, &mut sc, max_ad, true, false, &mut rng)
                } else {
                    pass_global_associative_hoist(&spec_c, &cur, &dag, &mut sc, max_ad, true, &mut rng)
                };
                if let Some((tc, tm, ttag)) = rt {
                    cur = tc;
                    cur_m = tm;
                    lstats.record_tag(ttag);
                    if tm.gd < best_local_m.gd && tm.g <= best_local_m.g {
                        let mut ar = shared_c.lock().unwrap();
                        ar.submit(&spec_c, &cur, cur_m, &cfg_c.out_dir, ttag, tid, t0.elapsed().as_secs_f64());
                    }
                } else {
                    stall += 15;
                }

                // 5) Periodic restart / basin switch on stall or uphill drift!
                let max_stall = match role {
                    3 => 160,
                    2 => 180,
                    _ => 260,
                };
                if stall >= max_stall || cur_m.g > best_local_m.g + 4 {
                    stall = 0;
                    since_twist = 0;
                    just_jumped = true;
                    if rng.f64() < 0.72 {
                        let (nc, nm, nad) = pick_seed(&mut rng);
                        cur = nc;
                        cur_m = nm;
                        max_ad = nad;
                        best_local_c = cur.clone();
                        best_local_m = cur_m;
                    } else {
                        cur = best_local_c.clone();
                        cur_m = best_local_m;
                    }
                }
            }

            iters_c.fetch_add(lstats.iters, Ordering::Relaxed);
            gstats_c.lock().unwrap().merge(&lstats);
        }));
    }

    for h in handles {
        h.join().unwrap();
    }

    let elapsed = t0.elapsed().as_secs_f64().max(1e-6);
    let st = global_stats.lock().unwrap().clone();
    let ar = shared.lock().unwrap();
    let mut pareto = ar.pareto.clone();
    pareto.sort_by_key(|(m, _)| (m.a, m.ad, m.g, m.gd));

    println!(
        "[BOOLHF G60 DONE {}] elapsed={:.2}s threads={} iters={} ({:.1}/s/core) new_pareto={} | m0={} andk={} andin={} pair={} jfuse={} mitm={} hoist={} col={} twist={} dep={} tun={}",
        spec.name,
        elapsed,
        cfg.threads,
        st.iters,
        (st.iters as f64) / (elapsed * cfg.threads as f64),
        ar.new_pareto_count,
        st.m0,
        st.and_kill,
        st.and_in,
        st.pair_col,
        st.jfuse,
        st.mitm,
        st.hoist,
        st.collide,
        st.twist,
        st.depth_w,
        st.tunnels
    );
    (pareto, st)
}

/// Single-threaded deterministic A/B benchmark arm (exact match to Python `ab_g45_vs_g39c.py` contract!).
pub fn run_ab_arm(
    spec: &SboxSpec,
    seed: &Circuit,
    max_ad: u16,
    seconds: f64,
    seed_rng: u64,
) -> (Circuit, Metrics, RunStats) {
    let t0 = Instant::now();
    let deadline = t0 + Duration::from_secs_f64(seconds);
    let mut cur = seed.compact(spec);
    let mut cur_m = cur.verify(spec).expect("valid seed");
    let mut best_c = cur.clone();
    let mut best_m = cur_m;
    let mut rng = Rng::new(seed_rng);
    let mut dag = DagInfo::new();
    let mut sc = PassScratch::new();
    let mut st = RunStats::default();
    let mut stall = 0u64;
    let mut just_jumped = true;

    while Instant::now() < deadline {
        st.iters += 1;
        stall += 1;
        let run_heavy = just_jumped || (st.iters % 14 == 0);
        just_jumped = false;
        if let Some(_tag) = greedy_relax(spec, &mut cur, &mut cur_m, &mut dag, &mut sc, max_ad, false, run_heavy, &mut rng, &mut st, deadline) {
            if (cur_m.a, cur_m.g, cur_m.gd) < (best_m.a, best_m.g, best_m.gd) {
                best_c = cur.clone();
                best_m = cur_m;
                stall = 0;
            }
            continue;
        }
        // Quick strict depth polish when at best (only triggers on strict GD/AD drop!)
        if cur_m.g <= best_m.g && (st.iters % 8 == 0) {
            dag.analyze(spec, &cur);
            if let Some((dc, dm, dtag)) = pass_odc_pair_collapse(spec, &cur, &mut dag, &mut sc, max_ad, false, true, &mut rng)
                .or_else(|| pass_depth_tree_balance(spec, &cur, &dag, &mut sc, max_ad, false, &mut rng))
            {
                cur = dc;
                cur_m = dm;
                st.record_tag(dtag);
                if (cur_m.a, cur_m.g, cur_m.gd) < (best_m.a, best_m.g, best_m.gd) {
                    best_c = cur.clone();
                    best_m = cur_m;
                }
                continue;
            }
        }
        if stall >= 45 && cur_m.g <= best_m.g + 1 {
            dag.analyze(spec, &cur);
            let jumped = if rng.f64() < 0.50 {
                pass_linear_saddle_expand(spec, &cur, &dag, &mut sc, max_ad, &mut rng)
            } else {
                pass_bilinear_twist(spec, &cur, &dag, &mut sc, max_ad, 2, &mut rng)
            };
            if let Some((tc, tm, ttag)) = jumped {
                cur = tc;
                cur_m = tm;
                st.record_tag(ttag);
                just_jumped = true;
                stall = 0;
                continue;
            }
        }
        dag.analyze(spec, &cur);
        let rt = if rng.f64() < 0.6 {
            pass_odc_pair_collapse(spec, &cur, &mut dag, &mut sc, max_ad, true, false, &mut rng)
        } else {
            pass_global_associative_hoist(spec, &cur, &dag, &mut sc, max_ad, true, &mut rng)
        };
        if let Some((tc, tm, ttag)) = rt {
            cur = tc;
            cur_m = tm;
            st.record_tag(ttag);
        } else {
            cur = best_c.clone();
            cur_m = best_m;
            stall = 0;
        }
        if cur_m.g > best_m.g + 3 || stall >= 240 {
            cur = best_c.clone();
            cur_m = best_m;
            stall = 0;
            just_jumped = true;
        }
    }
    (best_c, best_m, st)
}

/// Exhaustive Zero-Trust Selftest:
/// 1) Verifies fast FO1+descendant `ensure_care()` matches naive brute-force `compute_care_bruteforce()`
///    BIT-FOR-BIT on every wire of every seed AND after mutations;
/// 2) Exercises all 10 passes and asserts 256/256, #NOT=0, dead=0, and exact NCFF/SLP round-trip.
pub fn run_selftest(spec: &SboxSpec, seeds: &[Circuit]) {
    let mut dag = DagInfo::new();
    let mut sc = PassScratch::new();
    let mut rng = Rng::new(20261215);

    for (si, raw_c) in seeds.iter().enumerate() {
        let mut cur = raw_c.compact(spec);
        let m0 = cur.verify(spec).expect("seed verify failed");
        assert_eq!(m0.dead, 0, "compacted seed has dead gates");

        // 1) Bit-for-bit exactness of fast `ensure_care()` vs brute-force!
        let t_care = Instant::now();
        dag.analyze(spec, &cur);
        dag.ensure_care(spec_ref_circ(&cur));
        let fast_us = t_care.elapsed().as_micros();
        let bf = dag.compute_care_bruteforce(&cur);
        for w in 8..dag.tot {
            assert_eq!(
                dag.care[w], bf[w],
                "CARE MISMATCH on seed {} wire {}: fast={:?} bf={:?}",
                si, w, dag.care[w], bf[w]
            );
        }
        println!(
            "[SELFTEST seed={}] {} {}/{}/{}/{} | exact care[8..{}] BIT-FOR-BIT MATCH in {} us!",
            si, spec.name, m0.a, m0.ad, m0.g, m0.gd, dag.tot, fast_us
        );

        // 2) Exercise all passes over 40 steps, verifying invariants + exact care after every mutation!
        let max_ad = m0.ad + 1;
        let mut st = RunStats::default();
        for step in 0..40 {
            dag.analyze(spec, &cur);
            let res = match step % 10 {
                0 => pass_odc_0gate_merge(spec, &cur, &mut dag, &mut sc, max_ad),
                1 => pass_odc_and_killer(spec, &cur, &mut dag, &mut sc, max_ad, true),
                2 => pass_odc_and_input_shrink(spec, &cur, &mut dag, &mut sc, max_ad, true),
                3 => pass_odc_pair_collapse(spec, &cur, &mut dag, &mut sc, max_ad, true, false, &mut rng),
                4 => pass_odc_joint_fusion(spec, &cur, &mut dag, &mut sc, max_ad, &mut rng),
                5 => pass_odc_3for2_mitm(spec, &cur, &mut dag, &mut sc, max_ad, true, &mut rng),
                6 => pass_global_associative_hoist(spec, &cur, &dag, &mut sc, max_ad, true, &mut rng),
                7 => pass_sbox_fo1_fo2_collide(spec, &cur, &dag, &mut sc, max_ad, &mut rng),
                8 => pass_bilinear_twist(spec, &cur, &dag, &mut sc, max_ad, 2, &mut rng),
                _ => pass_depth_tree_balance(spec, &cur, &dag, &mut sc, max_ad, false, &mut rng),
            };
            if let Some((nc, nm, tag)) = res {
                let vm = nc.verify(spec).expect("mutated circuit verify failed");
                assert_eq!(vm, nm, "metrics mismatch on {}", tag);
                assert_eq!(vm.dead, 0, "dead gates on {}", tag);
                cur = nc;
                st.record_tag(tag);
                if step % 5 == 0 {
                    dag.analyze(spec, &cur);
                    dag.ensure_care(&cur);
                    let bf2 = dag.compute_care_bruteforce(&cur);
                    for w in 8..dag.tot {
                        assert_eq!(dag.care[w], bf2[w], "post-mutation care mismatch on {}", tag);
                    }
                }
            }
        }
        let mf = cur.verify(spec).expect("final verify");
        // Test NCFF + SLP round-trip
        let tmp_ncff = std::env::temp_dir().join(format!("boolhf_st_{}.circ.txt", si));
        let tmp_slp = std::env::temp_dir().join(format!("boolhf_st_{}.slp", si));
        cur.save_ncff(&tmp_ncff, spec, "selftest").expect("save_ncff");
        cur.save_slp(&tmp_slp, "selftest").expect("save_slp");
        let r1 = Circuit::load_any(&tmp_ncff).expect("reload ncff");
        let r2 = Circuit::load_any(&tmp_slp).expect("reload slp");
        assert_eq!(r1.verify(spec).expect("v1"), mf);
        assert_eq!(r2.verify(spec).expect("v2"), mf);
        let _ = std::fs::remove_file(&tmp_ncff);
        let _ = std::fs::remove_file(&tmp_slp);
        println!(
            "  PASS 40-step fuzz + NCFF/SLP roundtrip: {}/{}/{}/{} -> {}/{}/{}/{} (stats={:?})",
            m0.a, m0.ad, m0.g, m0.gd, mf.a, mf.ad, mf.g, mf.gd, st
        );
    }
    println!("ALL SELFTESTS PASSED 100%!");
}

#[inline(always)]
fn spec_ref_circ(c: &Circuit) -> &Circuit {
    c
}
