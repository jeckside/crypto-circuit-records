mod bits;
mod circuit;
mod gxor_construct;
mod gxor_lns;
mod gxor_valueset;
mod matrix;
mod sxor_construct;
mod sxor_lns;

use circuit::{GxorCircuit, SxorCircuit};
use gxor_construct::parallel_construct_gxor;
use gxor_lns::{parallel_lns_gxor, parallel_tighten_depth};
use gxor_valueset::parallel_valueset_gxor;
use matrix::Matrix;
use std::env;
use std::path::Path;
use sxor_construct::{parallel_construct_sxor, parallel_convert_gxor_to_sxor, SxorObjective};
use sxor_lns::{cnot_depth_compact, cnot_peephole, parallel_lns_sxor};

fn get_arg(args: &[String], flag: &str) -> Option<String> {
    args.iter()
        .position(|a| a == flag)
        .and_then(|i| args.get(i + 1).cloned())
}

fn has_flag(args: &[String], flag: &str) -> bool {
    args.iter().any(|a| a == flag)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: crypto_slp_engine <construct-gxor|lns-gxor|construct-sxor|lns-sxor|transpose|verify> [options]");
        std::process::exit(1);
    }
    let cmd = args[1].as_str();
    let mat_path = get_arg(&args, "--matrix").expect("--matrix required");
    let mat = Matrix::load_nist(&mat_path).expect("failed to load matrix");
    let mat_name = Path::new(&mat_path)
        .file_stem()
        .unwrap()
        .to_string_lossy()
        .to_string();
    let threads: usize = get_arg(&args, "--threads")
        .and_then(|s| s.parse().ok())
        .unwrap_or(24);
    let seconds: u64 = get_arg(&args, "--seconds")
        .and_then(|s| s.parse().ok())
        .unwrap_or(15);
    let seed: u64 = get_arg(&args, "--seed")
        .and_then(|s| s.parse().ok())
        .unwrap_or(20261212);

    match cmd {
        "construct-gxor" => {
            let max_depth: Option<usize> = get_arg(&args, "--max-depth").and_then(|s| s.parse().ok());
            let out_path = get_arg(&args, "--out").expect("--out required");
            let best = parallel_construct_gxor(&mat, max_depth, threads, seconds, seed);
            let d = best.verify(&mat).expect("constructed circuit failed verify!");
            best.save_slp(&out_path, &mat_name).expect("save failed");
            println!(
                "[construct-gxor] {} | gates={} | depth={} | direct_xor={} | out={}",
                mat_name,
                best.gates.len(),
                d,
                mat.direct_xor(),
                out_path
            );
        }
        "lns-gxor" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let out_path = get_arg(&args, "--out").expect("--out required");
            let max_depth: Option<usize> = get_arg(&args, "--max-depth").and_then(|s| s.parse().ok());
            let min_w: usize = get_arg(&args, "--min-w").and_then(|s| s.parse().ok()).unwrap_or(6);
            let max_w: usize = get_arg(&args, "--max-w").and_then(|s| s.parse().ok()).unwrap_or(24);
            let seed_c = GxorCircuit::load_any(&in_path, mat.cols, mat.rows).expect("failed to load seed g-XOR");
            let init_d = seed_c.verify(&mat).expect("seed g-XOR invalid for target matrix");
            let init_g = seed_c.gates.len();
            let (best, imps) = parallel_lns_gxor(&seed_c, &mat, max_depth, min_w, max_w, threads, seconds, seed);
            let d = best.verify(&mat).expect("LNS g-XOR invalid!");
            best.save_slp(&out_path, &mat_name).expect("save failed");
            println!(
                "[lns-gxor] {} | {}@{} -> {}@{} (delta={}) | imps={} | out={}",
                mat_name,
                init_g,
                init_d,
                best.gates.len(),
                d,
                (best.gates.len() as isize) - (init_g as isize),
                imps,
                out_path
            );
        }
        "valueset-gxor" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let out_path = get_arg(&args, "--out").expect("--out required");
            let max_depth: Option<usize> = get_arg(&args, "--max-depth").and_then(|s| s.parse().ok());
            let seed_c = GxorCircuit::load_any(&in_path, mat.cols, mat.rows).expect("failed to load seed g-XOR");
            let init_d = seed_c.verify(&mat).expect("seed g-XOR invalid for target matrix");
            let init_g = seed_c.gates.len();
            let (best, imps) = parallel_valueset_gxor(&seed_c, &mat, max_depth, threads, seconds, seed);
            let d = best.verify(&mat).expect("ValueSet g-XOR invalid!");
            best.save_slp(&out_path, &mat_name).expect("save failed");
            println!(
                "[valueset-gxor] {} | {}@{} -> {}@{} (delta={}) | imps={} | out={}",
                mat_name,
                init_g,
                init_d,
                best.gates.len(),
                d,
                (best.gates.len() as isize) - (init_g as isize),
                imps,
                out_path
            );
        }
        "tighten-depth" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let out_path = get_arg(&args, "--out").expect("--out required");
            let target_depth: usize = get_arg(&args, "--target-depth")
                .and_then(|s| s.parse().ok())
                .expect("--target-depth required");
            let seed_c = GxorCircuit::load_any(&in_path, mat.cols, mat.rows).expect("failed to load seed g-XOR");
            let init_d = seed_c.verify(&mat).expect("seed g-XOR invalid for target matrix");
            let init_g = seed_c.gates.len();
            match parallel_tighten_depth(&seed_c, &mat, target_depth, threads, seconds, seed) {
                Some(best) => {
                    let d = best.verify(&mat).expect("tightened g-XOR invalid!");
                    best.save_slp(&out_path, &mat_name).expect("save failed");
                    println!(
                        "[tighten-depth] {} | {}@{} -> {}@{} (target_d={}) | out={}",
                        mat_name,
                        init_g,
                        init_d,
                        best.gates.len(),
                        d,
                        target_depth,
                        out_path
                    );
                }
                None => {
                    eprintln!("[tighten-depth] {} | FAILED to reach depth <= {} within {}s", mat_name, target_depth, seconds);
                    std::process::exit(2);
                }
            }
        }
        "convert-gxor-to-sxor" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let out_path = get_arg(&args, "--out").expect("--out required");
            let allow_perm = has_flag(&args, "--allow-perm");
            let seed_c = GxorCircuit::load_any(&in_path, mat.cols, mat.rows).expect("failed to load seed g-XOR");
            let init_d = seed_c.verify(&mat).expect("seed g-XOR invalid for target matrix");
            let init_g = seed_c.gates.len();
            let mut best = parallel_convert_gxor_to_sxor(&seed_c, &mat, allow_perm, threads, seconds, seed);
            let (qd, perm) = best.verify(&mat, allow_perm).expect("converted s-XOR invalid!");
            best.perm = perm;
            best.save_slp(&out_path, &mat_name).expect("save failed");
            println!(
                "[convert-gxor-to-sxor] {} | gXOR {}@{} -> sXOR {} (qd={}) | perm={} | out={}",
                mat_name,
                init_g,
                init_d,
                best.cnots.len(),
                qd,
                if allow_perm { "P*M" } else { "exact" },
                out_path
            );
        }
        "construct-sxor" => {
            let allow_perm = has_flag(&args, "--allow-perm");
            let obj = if has_flag(&args, "--min-qdepth") {
                SxorObjective::MinQdepth
            } else {
                SxorObjective::MinCnot
            };
            let out_path = get_arg(&args, "--out").expect("--out required");
            let mut best = parallel_construct_sxor(&mat, allow_perm, obj, threads, seconds, seed);
            best.cnots = cnot_peephole(&best.cnots);
            if obj == SxorObjective::MinQdepth {
                best.cnots = cnot_depth_compact(&best.cnots, best.n_wires);
            }
            let (qd, perm) = best.verify(&mat, allow_perm).expect("constructed s-XOR invalid!");
            best.perm = perm;
            best.save_slp(&out_path, &mat_name).expect("save failed");
            println!(
                "[construct-sxor] {} | CNOT={} | qdepth={} | perm={} | out={}",
                mat_name,
                best.cnots.len(),
                qd,
                if allow_perm { "P*M" } else { "exact" },
                out_path
            );
        }
        "lns-sxor" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let out_path = get_arg(&args, "--out").expect("--out required");
            let allow_perm = has_flag(&args, "--allow-perm");
            let obj = if has_flag(&args, "--min-qdepth") {
                SxorObjective::MinQdepth
            } else {
                SxorObjective::MinCnot
            };
            let min_w: usize = get_arg(&args, "--min-w").and_then(|s| s.parse().ok()).unwrap_or(6);
            let max_w: usize = get_arg(&args, "--max-w").and_then(|s| s.parse().ok()).unwrap_or(24);
            let mut seed_c = SxorCircuit::load_any(&in_path, mat.rows).expect("failed to load seed s-XOR");
            let (init_qd, p0) = seed_c.verify(&mat, allow_perm).expect("seed s-XOR invalid!");
            seed_c.perm = p0;
            let init_g = seed_c.cnots.len();
            let (best, imps) = parallel_lns_sxor(&seed_c, &mat, allow_perm, obj, min_w, max_w, threads, seconds, seed);
            let (qd, _) = best.verify(&mat, allow_perm).expect("LNS s-XOR invalid!");
            best.save_slp(&out_path, &mat_name).expect("save failed");
            println!(
                "[lns-sxor] {} | CNOT {}@{} -> {}@{} (dG={}, dD={}) | imps={} | out={}",
                mat_name,
                init_g,
                init_qd,
                best.cnots.len(),
                qd,
                (best.cnots.len() as isize) - (init_g as isize),
                (qd as isize) - (init_qd as isize),
                imps,
                out_path
            );
        }
        "transpose" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let out_path = get_arg(&args, "--out").expect("--out required");
            let seed_c = GxorCircuit::load_any(&in_path, mat.cols, mat.rows).expect("load failed");
            seed_c.verify(&mat).expect("seed invalid");
            let tr = seed_c.constructive_transpose();
            let mt = mat.transpose();
            let td = tr.verify(&mt).expect("transpose verification failed!");
            tr.save_slp(&out_path, &format!("{}_T", mat_name)).expect("save failed");
            println!("[transpose] {} -> {}_T | gates={} | depth={}", mat_name, mat_name, tr.gates.len(), td);
        }
        "verify" => {
            let in_path = get_arg(&args, "--in").expect("--in required");
            let mode = get_arg(&args, "--mode").unwrap_or_else(|| "gxor".into());
            if mode == "gxor" {
                let c = GxorCircuit::load_any(&in_path, mat.cols, mat.rows).expect("load failed");
                let d = c.verify(&mat).expect("verify failed");
                println!("[VERIFY OK] gxor | gates={} | depth={}", c.gates.len(), d);
            } else {
                let allow_perm = has_flag(&args, "--allow-perm");
                let c = SxorCircuit::load_any(&in_path, mat.rows).expect("load failed");
                let (qd, _) = c.verify(&mat, allow_perm).expect("verify failed");
                println!("[VERIFY OK] sxor | CNOT={} | qdepth={}", c.cnots.len(), qd);
            }
        }
        _ => {
            eprintln!("Unknown command: {}", cmd);
            std::process::exit(1);
        }
    }
}
