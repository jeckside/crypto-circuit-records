mod analysis;
mod bits256;
mod circuit;
mod engine;
mod passes;

use circuit::{Circuit, SboxSpec};
use engine::{run_ab_arm, run_parallel_search, run_selftest, EngineConfig, SearchMode};
use std::env;
use std::path::PathBuf;
use std::sync::Arc;

fn usage() {
    eprintln!(
        "BoolHyperFlux G48 (Pure Rust AVX2 256-bit Zero-NOT S-Box Optimizer)
Usage:
  boolhyperflux verify   <spec.json> <circuit>
  boolhyperflux selftest <spec.json> <seed1> [seed2...]
  boolhyperflux ab-bench <spec.json> <seed> --seconds S --max-ad D --seed-rng R --out <out.slp>
  boolhyperflux search   <spec.json> <out_dir> --seconds S --threads T [--mode pareto|minG|minA|depth] [--max-ad D] [--seed-rng R] [--tag T] --seed <f1> [--seed <f2>...]
"
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        usage();
        std::process::exit(1);
    }

    match args[1].as_str() {
        "verify" => {
            let spec = SboxSpec::load_json(&PathBuf::from(&args[2])).expect("load spec");
            let c = Circuit::load_any(&PathBuf::from(&args[3])).expect("load circuit");
            match c.verify(&spec) {
                Ok(m) => println!(
                    "PASS {} A={} AD={} G={} GD={} XOR={} XNOR={} NOT=0 dead={}",
                    spec.name, m.a, m.ad, m.g, m.gd, m.xor, m.xnor, m.dead
                ),
                Err(e) => {
                    eprintln!("FAIL: {}", e);
                    std::process::exit(1);
                }
            }
        }
        "selftest" => {
            let spec = SboxSpec::load_json(&PathBuf::from(&args[2])).expect("load spec");
            let mut seeds = Vec::new();
            for p in &args[3..] {
                seeds.push(Circuit::load_any(&PathBuf::from(p)).expect("load seed"));
            }
            assert!(!seeds.is_empty(), "Provide at least 1 seed");
            run_selftest(&spec, &seeds);
        }
        "ab-bench" => {
            let spec = SboxSpec::load_json(&PathBuf::from(&args[2])).expect("load spec");
            let seed = Circuit::load_any(&PathBuf::from(&args[3])).expect("load seed");
            let mut seconds = 25.0f64;
            let mut max_ad = 99u16;
            let mut seed_rng = 4501u64;
            let mut out_p = PathBuf::from("out.slp");
            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-ad" => { max_ad = args[i + 1].parse().unwrap(); i += 2; }
                    "--seed-rng" => { seed_rng = args[i + 1].parse().unwrap(); i += 2; }
                    "--out" => { out_p = PathBuf::from(&args[i + 1]); i += 2; }
                    other => panic!("Unknown arg: {}", other),
                }
            }
            let (best_c, best_m, st) = run_ab_arm(&spec, &seed, max_ad, seconds, seed_rng);
            best_c
                .save_slp(&out_p, &format!("BoolHyperFlux G48 AB {}/{}/{}/{}", best_m.a, best_m.ad, best_m.g, best_m.gd))
                .expect("save slp");
            println!(
                "AB_RESULT A={} AD={} G={} GD={} iters={} m0={} andk={} andin={} pair={} jfuse={} mitm={} hoist={} col={} twist={} dep={} tun={}",
                best_m.a, best_m.ad, best_m.g, best_m.gd,
                st.iters, st.m0, st.and_kill, st.and_in, st.pair_col, st.jfuse,
                st.mitm, st.hoist, st.collide, st.twist, st.depth_w, st.tunnels
            );
        }
        "search" => {
            let spec = Arc::new(SboxSpec::load_json(&PathBuf::from(&args[2])).expect("load spec"));
            let out_dir = PathBuf::from(&args[3]);
            let mut cfg = EngineConfig {
                seconds: 60.0,
                threads: 20,
                mode: SearchMode::Pareto,
                max_ad_override: None,
                seed_rng: 20261215,
                out_dir,
                tag: "v4".to_string(),
            };
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seconds" => { cfg.seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { cfg.threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-ad" => { cfg.max_ad_override = Some(args[i + 1].parse().unwrap()); i += 2; }
                    "--seed-rng" => { cfg.seed_rng = args[i + 1].parse().unwrap(); i += 2; }
                    "--tag" => { cfg.tag = args[i + 1].clone(); i += 2; }
                    "--mode" => {
                        cfg.mode = match args[i + 1].to_ascii_lowercase().as_str() {
                            "pareto" => SearchMode::Pareto,
                            "ming" => SearchMode::MinG,
                            "mina" => SearchMode::MinA,
                            "depth" => SearchMode::Depth,
                            other => panic!("Unknown mode: {}", other),
                        };
                        i += 2;
                    }
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    other => panic!("Unknown arg: {}", other),
                }
            }
            let mut seeds = Vec::new();
            for sp in &seed_paths {
                if let Ok(c) = Circuit::load_any(sp) {
                    if c.verify(&spec).is_ok() {
                        seeds.push(c);
                    }
                }
            }
            assert!(!seeds.is_empty(), "No valid seeds loaded");
            run_parallel_search(spec, seeds, cfg);
        }
        _ => {
            usage();
            std::process::exit(1);
        }
    }
}
