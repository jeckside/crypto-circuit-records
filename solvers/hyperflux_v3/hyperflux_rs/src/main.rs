mod deadline;
mod engine;
mod flat_vset;
mod mask;
mod quotient;
mod slice_dual;

use engine::{run_parallel_hyperflux, run_selftest, SearchConfig};
use mask::{Circuit, Mask, Matrix};
use quotient::{run_quotient_search, AutGroup};
use std::env;
use std::path::PathBuf;
use std::sync::Arc;

fn usage() {
    eprintln!(
        "Usage:
  hyperflux search   <matrix.mat.txt> <out.slp> --cap D [--seed <in>]... [--seconds S] [--threads T] [--slack K] [--seed-rng R] [--no-r2] [--no-slack-peel] [--no-lns] [--no-deadline] [--no-slice-dual] [--no-expand] [--dual] [--dump-elites DIR]
  hyperflux quotient <matrix.mat.txt> <group.txt> <out.slp> --cap D [--seed <in>]... [--seconds S] [--threads T] [--seed-rng R]
  hyperflux selftest <matrix.mat.txt> <seed.slp> --cap D [--steps N]
  hyperflux verify   <matrix.mat.txt> <in.slp>
"
    );
}

fn dispatch_search<M: Mask>(
    mat_path: &PathBuf,
    out_path: &PathBuf,
    seed_paths: &[PathBuf],
    cfg: SearchConfig,
) {
    let mat = Arc::new(Matrix::<M>::load(mat_path).expect("load matrix"));
    let mut seeds: Vec<Circuit> = Vec::new();
    for sp in seed_paths {
        let c = Circuit::load_any(sp, mat.cols, mat.rows)
            .expect("load seed")
            .compact::<M>();
        let (g, d) = c.verify(&mat).expect("seed verify");
        println!("[SEED] {} -> {}@{}", sp.display(), g, d);
        seeds.push(c);
    }
    assert!(!seeds.is_empty(), "Provide at least one --seed");
    let (winner, _) = run_parallel_hyperflux(mat.clone(), seeds, out_path, cfg);
    let (g, d) = winner.verify(&mat).expect("final verify");
    winner
        .save_slp(out_path, &format!("HyperFlux v5 {}@{}", g, d))
        .expect("save");
    println!("FINAL VERIFIED: {}@{} -> {}", g, d, out_path.display());
}

fn dispatch_quotient<M: Mask>(
    mat_path: &PathBuf,
    grp_path: &PathBuf,
    out_path: &PathBuf,
    seed_paths: &[PathBuf],
    cap: u16,
    seconds: f64,
    threads: usize,
    seed_rng: u64,
) {
    let mat = Arc::new(Matrix::<M>::load(mat_path).expect("load matrix"));
    let grp = Arc::new(AutGroup::<M>::load(grp_path, mat.cols).expect("load group"));
    let mut seeds: Vec<Circuit> = Vec::new();
    for sp in seed_paths {
        let c = Circuit::load_any(sp, mat.cols, mat.rows)
            .expect("load seed")
            .compact::<M>();
        if c.verify(&mat).is_ok() {
            seeds.push(c);
        }
    }
    let winner = run_quotient_search(mat.clone(), grp, seeds, out_path, cap, seconds, threads, seed_rng);
    let (g, d) = winner.verify(&mat).expect("final quotient verify");
    winner
        .save_slp(out_path, &format!("Quotient-RS {}@{}", g, d))
        .expect("save");
    println!("FINAL QUOTIENT VERIFIED: {}@{} -> {}", g, d, out_path.display());
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        usage();
        std::process::exit(1);
    }

    match args[1].as_str() {
        "verify" => {
            let mat = Matrix::<u128>::load(&PathBuf::from(&args[2])).expect("load mat");
            let c = Circuit::load_any(&PathBuf::from(&args[3]), mat.cols, mat.rows).expect("load circ");
            match c.verify(&mat) {
                Ok((g, d)) => println!("PASS gates={} depth={}", g, d),
                Err(e) => {
                    eprintln!("FAIL: {}", e);
                    std::process::exit(1);
                }
            }
        }
        "selftest" => {
            let mat_path = PathBuf::from(&args[2]);
            let seed_path = PathBuf::from(&args[3]);
            let mut cap = 10u16;
            let mut steps = 600usize;
            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
                    "--steps" => { steps = args[i + 1].parse().unwrap(); i += 2; }
                    other => panic!("Unknown arg: {}", other),
                }
            }
            let probe = Matrix::<u128>::load(&mat_path).expect("probe mat");
            if probe.cols <= 64 {
                let mat = Matrix::<u64>::load(&mat_path).expect("load mat");
                let c = Circuit::load_any(&seed_path, mat.cols, mat.rows).expect("load seed").compact::<u64>();
                run_selftest(&mat, &c, cap, steps);
            } else {
                let c = Circuit::load_any(&seed_path, probe.cols, probe.rows).expect("load seed").compact::<u128>();
                run_selftest(&probe, &c, cap, steps);
            }
        }
        "search" => {
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths = Vec::new();
            let mut cfg = SearchConfig {
                depth_cap: 99,
                soft_slack: 0,
                seconds: 60.0,
                threads: 4,
                seed: 20261214,
                enable_remove2: true,
                enable_slack_peel: true,
                enable_lns: true,
                enable_deadline: true,
                enable_slice_dual: true,
                enable_expand: true,
                enable_dual_workers: false,
                dump_elites_dir: None,
            };
            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--cap" => { cfg.depth_cap = args[i + 1].parse().unwrap(); i += 2; }
                    "--slack" => { cfg.soft_slack = args[i + 1].parse().unwrap(); i += 2; }
                    "--seconds" => { cfg.seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { cfg.threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seed-rng" => { cfg.seed = args[i + 1].parse().unwrap(); i += 2; }
                    "--no-r2" => { cfg.enable_remove2 = false; i += 1; }
                    "--no-slack-peel" => { cfg.enable_slack_peel = false; i += 1; }
                    "--no-lns" => { cfg.enable_lns = false; i += 1; }
                    "--no-deadline" => { cfg.enable_deadline = false; i += 1; }
                    "--no-slice-dual" => { cfg.enable_slice_dual = false; i += 1; }
                    "--no-expand" => { cfg.enable_expand = false; i += 1; }
                    "--dual" => { cfg.enable_dual_workers = true; i += 1; }
                    "--dump-elites" => { cfg.dump_elites_dir = Some(args[i + 1].clone()); i += 2; }
                    other => panic!("Unknown arg: {}", other),
                }
            }
            let probe = Matrix::<u128>::load(&mat_path).expect("probe matrix");
            if probe.cols <= 64 && (!cfg.enable_dual_workers || probe.rows <= 64) {
                dispatch_search::<u64>(&mat_path, &out_path, &seed_paths, cfg);
            } else {
                dispatch_search::<u128>(&mat_path, &out_path, &seed_paths, cfg);
            }
        }
        "quotient" => {
            let mat_path = PathBuf::from(&args[2]);
            let grp_path = PathBuf::from(&args[3]);
            let out_path = PathBuf::from(&args[4]);
            let mut seed_paths = Vec::new();
            let mut cap = 10u16;
            let mut seconds = 30.0f64;
            let mut threads = 4usize;
            let mut seed_rng = 20261214u64;
            let mut i = 5;
            while i < args.len() {
                match args[i].as_str() {
                    "--cap" => { cap = args[i + 1].parse().unwrap(); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seed-rng" => { seed_rng = args[i + 1].parse().unwrap(); i += 2; }
                    other => panic!("Unknown arg: {}", other),
                }
            }
            let probe = Matrix::<u128>::load(&mat_path).expect("probe matrix");
            if probe.cols <= 64 {
                dispatch_quotient::<u64>(&mat_path, &grp_path, &out_path, &seed_paths, cap, seconds, threads, seed_rng);
            } else {
                dispatch_quotient::<u128>(&mat_path, &grp_path, &out_path, &seed_paths, cap, seconds, threads, seed_rng);
            }
        }
        _ => {
            usage();
            std::process::exit(1);
        }
    }
}
