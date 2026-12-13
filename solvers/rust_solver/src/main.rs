// High-performance 24-thread zero-dependency Rust engine for optimal XOR circuits over F_2^n (n <= 128).
// Implements:
//   - Exact u128 bitset Circuit representation with internal zero-trust verifier
//   - Exact Bellman-Ford Minimum-Depth Re-Parenting over fixed value sets
//   - Exact Algebraic Circuit Dualization (Transposition Principle M <-> M^T)
//   - Engine 1: Value-Set Plateau / Hub / Single-Gate-Drop / Associative-Rotation Local Search
//   - Engine 2: Large-Neighborhood Destroy-and-Repair (LNS) with Exact Common-Pivot MITM + Randomized Depth-Aware BP Repair
//   - Engine 3: Exact Pincer Attack (Gate Squeeze under hard depth cap + Depth Pull at fixed gate count + Cap Oscillation)
//   - Engine 4: From-Scratch Multi-Heuristic Constructive Solver (RNBP / A1 / A2 / Depth-Aware BP)
//   - Engine 5: Dedicated In-Place s-XOR Optimizer over GL(n, F_2) (M, M^-1, M^T, (M^-1)^T)

mod circuit;
mod constructive;
mod dual_lns;
mod hyper_opt;
mod lns;
mod pincer_opt;
mod rr_vset;
mod sbox_opt;
mod sxor;
mod vset;

use circuit::{load_matrix, load_slp, save_slp, transpose_matrix, Circuit};
use std::env;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

fn usage() {
    eprintln!(
        "Usage:
  crypto_circuit_hunter verify <matrix.mat.txt> <circuit.slp>
  crypto_circuit_hunter build  <matrix.mat.txt> <out.slp> [--trials N] [--threads T] [--max-depth D] [--dual]
  crypto_circuit_hunter optimize <matrix.mat.txt> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--max-depth D] [--mode squeeze|pull|pareto] [--kmax K] [--dual]
  crypto_circuit_hunter vset     <matrix.mat.txt> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--min-depth D1] [--max-depth D2] [--dual]
  crypto_circuit_hunter rr       <matrix.mat.txt> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--min-depth D1] [--max-depth D2] [--ruin K] [--dual]
  crypto_circuit_hunter hyper    <matrix.mat.txt> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--min-depth D1] [--max-depth D2] [--kmax K] [--dual]
  crypto_circuit_hunter pincer   <matrix.mat.txt> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--target-depth D] [--hard-cap H] [--kmax K] [--dual]
  crypto_circuit_hunter dual-lns <matrix.mat.txt> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--rmin R1] [--rmax R2] [--max-depth D] [--dual]
  crypto_circuit_hunter sbox     <sbox.json> <out.slp> [--seed <in.slp>] [--seconds S] [--threads T] [--cap-a A] [--cap-ad AD] [--cap-gd GD] [--target-gd TGD] [--kmax K] [--pull|--squeeze]
  crypto_circuit_hunter sxor <matrix.mat.txt> <out.slp> [--seconds S] [--threads T]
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
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat = load_matrix(&PathBuf::from(&args[2])).expect("load matrix");
            let circ = load_slp(&PathBuf::from(&args[3]), mat.cols).expect("load slp");
            match circ.verify(&mat) {
                Ok((g, d)) => println!("PASS gates={} depth={}", g, d),
                Err(e) => {
                    eprintln!("FAIL: {}", e);
                    std::process::exit(1);
                }
            }
        }
        "build" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut trials: usize = 64;
            let mut threads: usize = 24;
            let mut max_depth: usize = 999;
            let mut use_dual = false;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--trials" => { trials = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-depth" => { max_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { use_dual = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mat_t = if use_dual && mat.rows == mat.cols {
                Some(Arc::new(transpose_matrix(&mat)))
            } else {
                None
            };
            let best: Arc<Mutex<Option<Circuit>>> = Arc::new(Mutex::new(None));
            let next_trial = Arc::new(AtomicUsize::new(0));
            let t0 = Instant::now();

            let mut handles = Vec::new();
            for tid in 0..threads {
                let mat_c = Arc::clone(&mat);
                let mat_tc = mat_t.clone();
                let best_c = Arc::clone(&best);
                let next_c = Arc::clone(&next_trial);
                handles.push(thread::spawn(move || {
                    loop {
                        let k = next_c.fetch_add(1, Ordering::Relaxed);
                        if k >= trials {
                            break;
                        }
                        let seed = ((k as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15)) ^ (tid as u64 * 0xBF58476D1CE4E5B9);
                        let try_dual = mat_tc.is_some() && (k % 2 == 1);
                        let cand = if try_dual {
                            let mt = mat_tc.as_ref().unwrap();
                            let c_t = constructive::build_bp(mt, max_depth, seed, (k / 2) % 4);
                            let mut c = c_t.dualize_square(mt).compact(&mat_c);
                            c = c.reparent_min_depth(&mat_c);
                            c
                        } else {
                            let mut c = constructive::build_bp(&mat_c, max_depth, seed, k % 4);
                            c = c.compact(&mat_c).reparent_min_depth(&mat_c);
                            c
                        };
                        if let Ok((g, d)) = cand.verify(&mat_c) {
                            if d <= max_depth {
                                let mut guard = best_c.lock().unwrap();
                                let better = match &*guard {
                                    None => true,
                                    Some(cur) => (g, d) < (cur.gates.len(), cur.max_output_depth()),
                                };
                                if better {
                                    println!("[BUILD t={:.2}s trial={} dual={}] NEW BEST {}@{}", t0.elapsed().as_secs_f64(), k, try_dual, g, d);
                                    *guard = Some(cand);
                                }
                            }
                        }
                    }
                }));
            }
            for h in handles {
                h.join().unwrap();
            }
            let guard = best.lock().unwrap();
            let winner = guard.as_ref().expect("No valid circuit built");
            let (g, d) = winner.verify(&mat).expect("final verify");
            save_slp(winner, &out_path, &format!("Built {}@{}", g, d)).expect("save");
            println!("DONE build: {}@{} -> {}", g, d, out_path.display());
        }
        "optimize" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut max_depth: usize = 999;
            let mut mode = String::from("squeeze");
            let mut kmax: usize = 12;
            let mut allow_dual = false;
            let mut target_gates: usize = 0;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-depth" => { max_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--mode" => { mode = args[i + 1].clone(); i += 2; }
                    "--kmax" => { kmax = args[i + 1].parse().unwrap(); i += 2; }
                    "--target-gates" => { target_gates = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { allow_dual = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mut initial_pool: Vec<Circuit> = Vec::new();
            for sp in &seed_paths {
                let mut c = load_slp(sp, mat.cols).expect("load seed").compact(&mat);
                let (g0, d0) = c.verify(&mat).expect("seed verify failed");
                c = c.reparent_min_depth(&mat);
                let (g1, d1) = c.verify(&mat).expect("reparent verify");
                println!("[SEED] {} -> {}@{} (after min-depth reparent: {}@{})", sp.display(), g0, d0, g1, d1);
                initial_pool.push(c.clone());
                if allow_dual && mat.rows == mat.cols {
                    // Add dualized-and-reparented variant if M == M^T or just keep ready for dual workers
                    let mt = transpose_matrix(&mat);
                    if mt.rows_bits == mat.rows_bits {
                        let cd = c.dualize_square(&mat).compact(&mat).reparent_min_depth(&mat);
                        if let Ok((gd, dd)) = cd.verify(&mat) {
                            println!("[SEED-DUAL] symmetric self-dual variant: {}@{}", gd, dd);
                            initial_pool.push(cd);
                        }
                    }
                }
            }
            if initial_pool.is_empty() {
                println!("[INIT] Building constructive starting pool...");
                for k in 0..8 {
                    let c = constructive::build_bp(&mat, max_depth, 12345 + (k as u64) * 7919, k % 4)
                        .compact(&mat)
                        .reparent_min_depth(&mat);
                    if let Ok((g, d)) = c.verify(&mat) {
                        println!("  init #{}: {}@{}", k, g, d);
                        initial_pool.push(c);
                    }
                }
            }

            lns::run_parallel_optimize(
                mat,
                initial_pool,
                &out_path,
                Duration::from_secs(seconds),
                threads,
                max_depth,
                &mode,
                kmax,
                allow_dual,
                target_gates,
            );
        }
        "vset" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut min_depth: usize = 3;
            let mut max_depth: usize = 999;
            let mut allow_dual = false;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--min-depth" => { min_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-depth" => { max_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { allow_dual = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mut initial_pool: Vec<Circuit> = Vec::new();
            for sp in &seed_paths {
                let c = load_slp(sp, mat.cols).expect("load seed").compact(&mat).reparent_min_depth(&mat);
                let (g, d) = c.verify(&mat).expect("seed verify");
                println!("[SEED] {} -> {}@{}", sp.display(), g, d);
                initial_pool.push(c);
            }
            if initial_pool.is_empty() {
                for k in 0..8 {
                    let c = constructive::build_bp(&mat, max_depth, 98765 + (k as u64) * 7919, k % 4)
                        .compact(&mat)
                        .reparent_min_depth(&mat);
                    if let Ok((g, d)) = c.verify(&mat) {
                        println!("[INIT] #{} -> {}@{}", k, g, d);
                        initial_pool.push(c);
                    }
                }
            }
            vset::run_parallel_vset(mat, initial_pool, &out_path, Duration::from_secs(seconds), threads, max_depth, min_depth, allow_dual);
        }
        "rr" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut min_depth: usize = 3;
            let mut max_depth: usize = 999;
            let mut ruin_max: usize = 8;
            let mut allow_dual = false;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--min-depth" => { min_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-depth" => { max_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--ruin" => { ruin_max = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { allow_dual = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mut initial_pool: Vec<Circuit> = Vec::new();
            for sp in &seed_paths {
                let c = load_slp(sp, mat.cols).expect("load seed").compact(&mat).reparent_min_depth(&mat);
                let (g, d) = c.verify(&mat).expect("seed verify");
                println!("[SEED] {} -> {}@{}", sp.display(), g, d);
                initial_pool.push(c);
            }
            if initial_pool.is_empty() {
                for k in 0..8 {
                    let c = constructive::build_bp(&mat, max_depth, 98765 + (k as u64) * 7919, k % 4)
                        .compact(&mat)
                        .reparent_min_depth(&mat);
                    if let Ok((g, d)) = c.verify(&mat) {
                        println!("[INIT] #{} -> {}@{}", k, g, d);
                        initial_pool.push(c);
                    }
                }
            }
            rr_vset::run_parallel_rr(mat, initial_pool, &out_path, Duration::from_secs(seconds), threads, min_depth, max_depth, ruin_max, allow_dual);
        }
        "hyper" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut min_depth: usize = 3;
            let mut max_depth: usize = 999;
            let mut kmax: usize = 7;
            let mut allow_dual = false;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--min-depth" => { min_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-depth" => { max_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--kmax" => { kmax = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { allow_dual = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mut initial_pool: Vec<Circuit> = Vec::new();
            for sp in &seed_paths {
                let c = load_slp(sp, mat.cols).expect("load seed").compact(&mat).reparent_min_depth(&mat);
                let (g, d) = c.verify(&mat).expect("seed verify");
                println!("[SEED] {} -> {}@{}", sp.display(), g, d);
                initial_pool.push(c);
            }
            if initial_pool.is_empty() {
                for k in 0..8 {
                    let c = constructive::build_bp(&mat, max_depth, 98765 + (k as u64) * 7919, k % 4)
                        .compact(&mat)
                        .reparent_min_depth(&mat);
                    if let Ok((g, d)) = c.verify(&mat) {
                        println!("[INIT] #{} -> {}@{}", k, g, d);
                        initial_pool.push(c);
                    }
                }
            }
            hyper_opt::run_parallel_hyper(mat, initial_pool, &out_path, Duration::from_secs(seconds), threads, min_depth, max_depth, kmax, allow_dual);
        }
        "pincer" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut target_d: usize = 10;
            let mut hard_cap: usize = 16;
            let mut kmax: usize = 8;
            let mut allow_dual = false;
            let mut pull_mode = true;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--target-depth" => { target_d = args[i + 1].parse().unwrap(); i += 2; }
                    "--hard-cap" => { hard_cap = args[i + 1].parse().unwrap(); i += 2; }
                    "--kmax" => { kmax = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { allow_dual = true; i += 1; }
                    "--squeeze" => { pull_mode = false; i += 1; }
                    "--pull" => { pull_mode = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mut initial_pool: Vec<Circuit> = Vec::new();
            for sp in &seed_paths {
                let c = load_slp(sp, mat.cols).expect("load seed").compact(&mat).reparent_min_depth(&mat);
                let (g, d) = c.verify(&mat).expect("seed verify");
                println!("[SEED] {} -> {}@{}", sp.display(), g, d);
                initial_pool.push(c);
            }
            pincer_opt::run_parallel_pincer(mat, initial_pool, &out_path, Duration::from_secs(seconds), threads, target_d, hard_cap, kmax, allow_dual, pull_mode);
        }
        "dual-lns" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut r_min: usize = 12;
            let mut r_max: usize = 55;
            let mut max_depth: usize = 999;
            let mut allow_dual = false;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--rmin" => { r_min = args[i + 1].parse().unwrap(); i += 2; }
                    "--rmax" => { r_max = args[i + 1].parse().unwrap(); i += 2; }
                    "--max-depth" => { max_depth = args[i + 1].parse().unwrap(); i += 2; }
                    "--dual" => { allow_dual = true; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            let mut initial_pool: Vec<Circuit> = Vec::new();
            for sp in &seed_paths {
                let c = load_slp(sp, mat.cols).expect("load seed").compact(&mat).reparent_min_depth(&mat);
                let (g, d) = c.verify(&mat).expect("seed verify");
                println!("[SEED] {} -> {}@{}", sp.display(), g, d);
                initial_pool.push(c);
            }
            dual_lns::run_parallel_dual_lns(
                mat,
                initial_pool,
                &out_path,
                Duration::from_secs(seconds),
                threads,
                r_min,
                r_max,
                max_depth,
                allow_dual,
            );
        }
        "sbox" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let spec_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seed_paths: Vec<PathBuf> = Vec::new();
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut cap_a: usize = 999;
            let mut cap_ad: usize = 99;
            let mut cap_g: usize = 999;
            let mut cap_gd: usize = 99;
            let mut target_gd: usize = 15;
            let mut kmax: usize = 9;
            let mut pull_mode = false;

            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seed" => { seed_paths.push(PathBuf::from(&args[i + 1])); i += 2; }
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    "--cap-a" => { cap_a = args[i + 1].parse().unwrap(); i += 2; }
                    "--cap-ad" => { cap_ad = args[i + 1].parse().unwrap(); i += 2; }
                    "--cap-g" => { cap_g = args[i + 1].parse().unwrap(); i += 2; }
                    "--cap-gd" => { cap_gd = args[i + 1].parse().unwrap(); i += 2; }
                    "--target-gd" => { target_gd = args[i + 1].parse().unwrap(); i += 2; }
                    "--kmax" => { kmax = args[i + 1].parse().unwrap(); i += 2; }
                    "--pull" => { pull_mode = true; i += 1; }
                    "--squeeze" => { pull_mode = false; i += 1; }
                    other => panic!("Unknown arg: {}", other),
                }
            }

            let spec = Arc::new(sbox_opt::SBoxSpec::load_json(&spec_path).expect("load sbox spec"));
            let mut initial_pool: Vec<sbox_opt::SBoxCircuit> = Vec::new();
            for sp in &seed_paths {
                let c0 = sbox_opt::SBoxCircuit::load_slp(sp).expect("load sbox seed");
                let m0 = c0.verify(&spec).expect("seed verify failed");
                let c = c0.compact(&spec).reparent_min_depth(&spec, cap_ad.min(m0.and_depth));
                let m1 = c.verify(&spec).expect("reparent verify failed");
                println!(
                    "[SBOX-SEED] {} -> A={} AD={} G={} GD={} (reparented: A={} AD={} G={} GD={})",
                    sp.display(),
                    m0.ands,
                    m0.and_depth,
                    m0.gates,
                    m0.gate_depth,
                    m1.ands,
                    m1.and_depth,
                    m1.gates,
                    m1.gate_depth
                );
                initial_pool.push(c);
            }
            sbox_opt::run_parallel_sbox(
                spec,
                initial_pool,
                &out_path,
                Duration::from_secs(seconds),
                threads,
                cap_a,
                cap_ad,
                cap_g,
                cap_gd,
                target_gd,
                kmax,
                pull_mode,
            );
        }
        "sxor" => {
            if args.len() < 4 {
                usage();
                std::process::exit(1);
            }
            let mat_path = PathBuf::from(&args[2]);
            let out_path = PathBuf::from(&args[3]);
            let mut seconds: u64 = 60;
            let mut threads: usize = 24;
            let mut i = 4;
            while i < args.len() {
                match args[i].as_str() {
                    "--seconds" => { seconds = args[i + 1].parse().unwrap(); i += 2; }
                    "--threads" => { threads = args[i + 1].parse().unwrap(); i += 2; }
                    other => panic!("Unknown arg: {}", other),
                }
            }
            let mat = Arc::new(load_matrix(&mat_path).expect("load matrix"));
            sxor::run_parallel_sxor(mat, &out_path, Duration::from_secs(seconds), threads);
        }
        _ => {
            usage();
            std::process::exit(1);
        }
    }
}
