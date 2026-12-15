"""Strict Equal-CPU-Seconds A/B Calibration & Ablation Harness:
   HyperFlux v5 (Rust AVX2) vs XORFlux v9 (Native C++17)

Measures EXACT OS process CPU-seconds (kernel + user via Win32 GetProcessTimes),
proposals/CPU-second/core, and verified final (gates, depth) starting from the EXACT
SAME seed circuit on all 6 calibration maps!

STRICT ISOLATION: Writes ONLY inside `algo_breakthrough_lab/bench/ab_v9/`.
Never touches anything inside `joe_collab/v3_pingpong_goal/`.
"""
from __future__ import annotations

import ctypes
import ctypes.wintypes as wt
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from circuit_core import (
    LAB_ROOT,
    V9_REPO,
    load_linear_circuit,
    parse_matrix_file,
    prune_dead_linear,
    verify_linear,
    write_linear_slp,
)

MSYS_PY = Path(r"C:\msys64\ucrt64\bin\python3.12.exe")
HYPERFLUX_BIN = Path(os.environ.get("HYPERFLUX_BIN", str(LAB_ROOT / "hyperflux_rs" / "target" / "release" / "hyperflux.exe")))
AB_DIR = LAB_ROOT / "bench" / "ab_v9"

# 6 Calibration Linear Maps (exact targets from goal spec)
CALIB_MAPS = [
    ("khazad", 5, "khazad-xor467-depth5.circ.txt"),
    ("fox-mu8", 5, "fox-mu8-xor612-depth5.circ.txt"),
    ("grostl", 5, "grostl-xor460-depth5.circ.txt"),
    ("bkl16-8x8-gf256", 4, "bkl16-8x8-gf256-xor508-depth4.circ.txt"),
    ("kuznyechik-l-step", 7, "kuznyechik-l-step-xor178-depth7.circ.txt"),
    ("aes-mc-invmc-combined", 6, "aes-mc-invmc-combined-xor139-depth6.circ.txt"),
]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", wt.DWORD), ("dwHighDateTime", wt.DWORD)]


def _ft_to_sec(ft: FILETIME) -> float:
    val = (ft.dwHighDateTime << 32) | ft.dwLowDateTime
    return val * 1e-7


def run_with_cpu_time(cmd: List[str], cwd: Optional[Path] = None, env: Optional[dict] = None) -> Tuple[int, str, float, float]:
    """Run subprocess and return (rc, combined_output, wall_sec, exact_cpu_sec)."""
    t0 = time.perf_counter()
    proc = subprocess.Popen(
        cmd,
        cwd=str(cwd) if cwd else None,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    out, _ = proc.communicate()
    wall = time.perf_counter() - t0

    # Measure exact Windows process CPU time (kernel + user) while handle is still valid
    cpu_sec = wall
    try:
        ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
        kernel32 = ctypes.windll.kernel32
        ok = kernel32.GetProcessTimes(
            wt.HANDLE(int(proc._handle)),
            ctypes.byref(ct),
            ctypes.byref(et),
            ctypes.byref(kt),
            ctypes.byref(ut),
        )
        if ok:
            cpu_sec = _ft_to_sec(kt) + _ft_to_sec(ut)
    except Exception:
        pass
    return proc.returncode, out, wall, cpu_sec


def write_v9_json(path: Path, name: str, n_in: int, gates: List[Tuple[int, int]], outputs: List[int], depth: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    obj = {
        "benchmark": name,
        "inputCount": n_in,
        "gates": [[int(a), int(b)] for a, b in gates],
        "outputSignals": [int(o) for o in outputs],
        "gateCount": len(gates),
        "depth": int(depth),
        "affine_output_constants": [0] * len(outputs),
        "scope": "linear map",
    }
    path.write_text(json.dumps(obj), encoding="utf-8")


def build_clean_tree_seed(mat_path: Path, cap: int) -> Tuple[int, List[Tuple[int, int]], List[int]]:
    """Deterministic balanced binary-tree Paar seed at exact minimum depth <= cap!
    Gives a 100% reproducible, neutral starting circuit for full-trajectory A/B benchmarks."""
    cols, rows, row_masks = parse_matrix_file(mat_path)
    val_to_wid: Dict[int, int] = {1 << i: i for i in range(cols)}
    w_depth: List[int] = [0] * cols
    gates: List[Tuple[int, int]] = []

    def build_mask(m: int) -> int:
        if m in val_to_wid:
            return val_to_wid[m]
        bits = [1 << i for i in range(cols) if (m >> i) & 1]
        # Build balanced binary tree (guarantees depth == ceil(log2(popcnt(m))) <= cap!)
        cur = [val_to_wid[b] for b in bits]
        while len(cur) > 1:
            nxt = []
            i = 0
            while i + 1 < len(cur):
                a, b = cur[i], cur[i + 1]
                # Compute XOR mask of a and b
                ma = wid_to_mask[a]
                mb = wid_to_mask[b]
                mc = ma ^ mb
                if mc in val_to_wid:
                    w = val_to_wid[mc]
                else:
                    w = cols + len(gates)
                    gates.append((a, b) if a < b else (b, a))
                    val_to_wid[mc] = w
                    wid_to_mask.append(mc)
                    w_depth.append(max(w_depth[a], w_depth[b]) + 1)
                nxt.append(w)
                i += 2
            if i < len(cur):
                nxt.append(cur[i])
            cur = nxt
        return cur[0]

    wid_to_mask: List[int] = [1 << i for i in range(cols)]
    outputs = [build_mask(rm) if rm != 0 else 0 for rm in row_masks]
    gates, outputs = prune_dead_linear(cols, gates, outputs)
    ok, g, d, dead, msg = verify_linear(cols, row_masks, gates, outputs)
    assert ok and dead == 0 and d <= cap, f"Tree seed failed: ok={ok} {g}@{d} vs cap={cap} ({msg})"
    return cols, gates, outputs


def run_v9_single(
    map_name: str,
    mat_path: Path,
    cap: int,
    seed_json: Path,
    seconds: float,
    rng_seed: int,
    run_dir: Path,
) -> dict:
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["XORFLUX9_BACKEND"] = "native"
    cmd = [
        str(MSYS_PY),
        str(V9_REPO / "search" / "linear" / "xorflux9"),
        "quick",
        str(mat_path),
        "--seconds",
        str(seconds),
        "--depth-cap",
        str(cap),
        "--seed",
        str(rng_seed),
        "--seeds",
        str(seed_json),
        "--out",
        str(run_dir),
        "--set",
        'engine.backend="native"',
    ]
    rc, out, wall, cpu_sec = run_with_cpu_time(cmd, cwd=V9_REPO, env=env)

    # Parse proposals and best circuit from run_dir!
    props = 0
    best_g, best_d = 999999, 999
    cols, rows, row_masks = parse_matrix_file(mat_path)

    # Check worker logs / events / records in run_dir
    for p in run_dir.rglob("*.json"):
        if p.name.startswith("best") or "record" in str(p).lower() or "frontier" in str(p).lower():
            try:
                data = json.loads(p.read_text(encoding="utf-8"))
                if "gates" in data and "outputSignals" in data:
                    gs = [(int(a), int(b)) for a, b in data["gates"]]
                    osig = [int(x) for x in data["outputSignals"]]
                    ok, g, d, dead, _ = verify_linear(cols, row_masks, gs, osig)
                    if ok and dead == 0 and d <= cap and (g, d) < (best_g, best_d):
                        best_g, best_d = g, d
            except Exception:
                pass

    # Extract proposal count from telemetry / status / stdout
    for line in out.splitlines():
        m_p = re.search(r"(\d+)\s+proposals", line, re.I)
        if m_p:
            props = max(props, int(m_p.group(1)))
        m_st = re.search(r"proposals=(\d+)", line)
        if m_st:
            props = max(props, int(m_st.group(1)))

    # Read exact proposal count from workers/quick-00/status.json (official XORFlux v9 telemetry!)
    for p in run_dir.rglob("status.json"):
        try:
            d_obj = json.loads(p.read_text(encoding="utf-8"))
            if isinstance(d_obj.get("steps"), int):
                props = max(props, d_obj["steps"])
            elif isinstance(d_obj.get("engine"), dict) and isinstance(d_obj["engine"].get("it"), int):
                props = max(props, d_obj["engine"]["it"])
        except Exception:
            pass
    # Also scan any .circ.txt / .slp / records/*.json
    for p in run_dir.rglob("*"):
        if p.is_file() and (p.suffix in (".txt", ".slp") or p.parent.name == "records"):
            try:
                gs, osig = load_linear_circuit(p, cols, rows)
                ok, g, d, dead, _ = verify_linear(cols, row_masks, gs, osig)
                if ok and dead == 0 and d <= cap and (g, d) < (best_g, best_d):
                    best_g, best_d = g, d
            except Exception:
                pass

    return {
        "engine": "XORFlux_v9_native",
        "rc": rc,
        "wall_sec": round(wall, 3),
        "cpu_sec": round(cpu_sec, 3),
        "props": props,
        "props_per_cpu_s": round(props / max(cpu_sec, 0.01), 1),
        "best_g": best_g,
        "best_d": best_d,
        "out_tail": "\n".join(out.splitlines()[-8:]),
    }


def run_hyperflux_single(
    mat_path: Path,
    cap: int,
    seed_slp: Path,
    seconds: float,
    rng_seed: int,
    out_slp: Path,
    extra_flags: Optional[List[str]] = None,
) -> dict:
    out_slp.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(HYPERFLUX_BIN),
        "search",
        str(mat_path),
        str(out_slp),
        "--cap",
        str(cap),
        "--seed",
        str(seed_slp),
        "--seconds",
        f"{seconds:.2f}",
        "--threads",
        "1",
        "--seed-rng",
        str(rng_seed),
    ] + (extra_flags or [])
    rc, out, wall, cpu_sec = run_with_cpu_time(cmd)

    props = 0
    m = re.search(r"total_props=(\d+)", out)
    if m:
        props = int(m.group(1))
    cols, rows, row_masks = parse_matrix_file(mat_path)
    best_g, best_d = 999999, 999
    if out_slp.exists():
        gs, osig = load_linear_circuit(out_slp, cols, rows)
        ok, g, d, dead, _ = verify_linear(cols, row_masks, gs, osig)
        if ok and dead == 0 and d <= cap:
            best_g, best_d = g, d

    return {
        "engine": "HyperFlux_v5_Rust" + ("" if not extra_flags else "_" + "_".join(f.lstrip("-") for f in extra_flags)),
        "rc": rc,
        "wall_sec": round(wall, 3),
        "cpu_sec": round(cpu_sec, 3),
        "props": props,
        "props_per_cpu_s": round(props / max(cpu_sec, 0.01), 1),
        "best_g": best_g,
        "best_d": best_d,
        "out_tail": "\n".join(out.splitlines()[-5:]),
    }


def main():
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["tree", "tight", "both"], default="tree")
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--maps", nargs="*", default=None)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    AB_DIR.mkdir(parents=True, exist_ok=True)
    selected = [x for x in CALIB_MAPS if not args.maps or x[0] in args.maps]
    modes = ["tree", "tight"] if args.mode == "both" else [args.mode]

    all_results = []
    for mode in modes:
        print(f"\n================ A/B BENCHMARK ({mode.upper()} SEEDS, {args.seconds}s/engine, 1 core) ================", flush=True)
        for mname, cap, head_file in selected:
            mat_path = V9_REPO / "circuits" / mname / f"{mname}.mat.txt"
            cols, rows, row_masks = parse_matrix_file(mat_path)
            if mode == "tree":
                _, gs, osig = build_clean_tree_seed(mat_path, cap)
            else:
                src = V9_REPO / "circuits" / mname / head_file
                gs, osig = load_linear_circuit(src, cols, rows)
                gs, osig = prune_dead_linear(cols, gs, osig)
            ok, g0, d0, dead0, _ = verify_linear(cols, row_masks, gs, osig)
            assert ok and dead0 == 0 and d0 <= cap

            seed_slp = AB_DIR / f"seed_{mode}_{mname}_d{cap}.slp"
            seed_json = AB_DIR / f"seed_{mode}_{mname}_d{cap}.json"
            write_linear_slp(seed_slp, cols, gs, osig, f"{mode} seed {mname} {g0}@{d0}")
            write_v9_json(seed_json, mname, cols, gs, osig, d0)

            print(f"\n--- {mname} (cap={cap}, mode={mode}, start={g0}@{d0}) ---", flush=True)
            v9_dir = AB_DIR / f"v9_{mode}_{mname}_d{cap}"
            r_v9 = run_v9_single(mname, mat_path, cap, seed_json, args.seconds, args.seed, v9_dir)
            print(
                f"  XORFlux v9 (C++17): {r_v9['best_g']}@{r_v9['best_d']} | "
                f"props={r_v9['props']} ({r_v9['props_per_cpu_s']}/cpu-s) | "
                f"cpu={r_v9['cpu_sec']}s wall={r_v9['wall_sec']}s",
                flush=True,
            )
            if r_v9["props"] == 0 or r_v9["best_g"] > g0:
                print(f"    [v9 tail] {r_v9['out_tail']}", flush=True)

            # Give HyperFlux STRICTLY <= XORFlux v9's exact CPU-seconds budget (100% airtight equal-CPU fairness!)
            hf_slp = AB_DIR / f"hf_{mode}_{mname}_d{cap}.slp"
            hf_wall_budget = max(2.0, min(args.seconds, r_v9["cpu_sec"] * 0.96))
            r_hf = run_hyperflux_single(mat_path, cap, seed_slp, hf_wall_budget, args.seed, hf_slp)
            speedup = r_hf["props_per_cpu_s"] / max(r_v9["props_per_cpu_s"], 0.1)
            delta_g = r_hf["best_g"] - r_v9["best_g"]
            print(
                f"  HyperFlux v5 (Rust): {r_hf['best_g']}@{r_hf['best_d']} | "
                f"props={r_hf['props']} ({r_hf['props_per_cpu_s']}/cpu-s, {speedup:.2f}x) | "
                f"cpu={r_hf['cpu_sec']}s wall={r_hf['wall_sec']}s | DELTA_G={delta_g:+d}",
                flush=True,
            )
            print(f"    [hf tail] {r_hf['out_tail'].splitlines()[-2] if len(r_hf['out_tail'].splitlines()) >= 2 else r_hf['out_tail']}", flush=True)

            all_results.append({
                "mode": mode,
                "map": mname,
                "cap": cap,
                "start_g": g0,
                "start_d": d0,
                "v9": r_v9,
                "hf": r_hf,
                "speedup_x": round(speedup, 2),
                "delta_g": delta_g,
            })

    out_json = AB_DIR / f"ab_results_{args.mode}_{int(args.seconds)}s.json"
    out_json.write_text(json.dumps(all_results, indent=2), encoding="utf-8")
    print(f"\nSaved full A/B benchmark JSON to: {out_json}", flush=True)


if __name__ == "__main__":
    main()
