"""Controlled Equal-CPU A/B Benchmark: HyperFlux v23 (G43 Global Exhaustive Exact R(u1)∩R(u2)
Slack-Aware Non-Local k-for-1 Collision Engine + Sibling-Fork r2) vs HyperFlux v21b (`target_v21`)
using exact Win32 GetProcessTimes CPU-seconds at Normal priority.

Tests 6 tough benchmarks (4 mature flagships + 1 mature g-XOR + 1 fresh) and automatically
triple-verifies and saves any new world records discovered!
"""
from __future__ import annotations

import ctypes
import json
import subprocess
import time
from ctypes import wintypes
from pathlib import Path
from typing import List, Tuple

from circuit_core import (
    LAB_ROOT,
    load_linear_circuit,
    matrix_path_for_map,
    parse_matrix_file,
    prune_dead_linear,
    verify_linear,
    write_linear_slp,
)
from g6_orchestrator import collect_seeds_for_map, save_verified_linear_record


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", wintypes.DWORD), ("dwHighDateTime", wintypes.DWORD)]


def _ft_sec(ft: FILETIME) -> float:
    return ((ft.dwHighDateTime << 32) | ft.dwLowDateTime) * 1e-7


def run_measured(cmd: List[str]) -> Tuple[int, str, float, float]:
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    out, _ = p.communicate()
    wall = time.perf_counter() - t0
    ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
    cpu_s = wall
    if ctypes.windll.kernel32.GetProcessTimes(
        int(p._handle), ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)
    ):
        cpu_s = _ft_sec(kt) + _ft_sec(ut)
    return p.returncode, out, wall, cpu_s


def main() -> None:
    v21 = LAB_ROOT / "hyperflux_rs" / "target_v21" / "release" / "hyperflux.exe"
    v23 = LAB_ROOT / "hyperflux_rs" / "target_v23" / "release" / "hyperflux.exe"
    xb = LAB_ROOT / "hyperflux_rs" / "target_v15b" / "release" / "xiang_bp.exe"
    assert v21.exists() and v23.exists(), f"Missing binary: {v21} / {v23}"

    out_dir = LAB_ROOT / "bench" / "ab_v23"
    out_dir.mkdir(parents=True, exist_ok=True)

    cases = [
        ("mat_whirlpool@5", "whirlpool-maelstrom", 5, "frontier", 12.0),
        ("mat_khazad@5", "khazad", 5, "frontier", 12.0),
        ("mat_bkl16@4", "bkl16-8x8-gf256", 4, "frontier", 12.0),
        ("mat_aes_invmc@16", "aes-invmixcolumns", 16, "frontier", 12.0),
        ("gxor_whirlpool@16", "whirlpool-maelstrom", 16, "frontier", 12.0),
        ("fresh_grostl@12", "grostl", 12, "g16_fresh", 12.0),
    ]

    results = []
    wins_23 = wins_21 = ties = 0

    for cid, mname, cap, kind, secs in cases:
        mat_p = matrix_path_for_map(mname)
        n_in, m_out, rows = parse_matrix_file(mat_p)
        seed_p = out_dir / f"seed_{cid}.slp"
        if kind == "frontier":
            sp = collect_seeds_for_map(mname, cap=cap, max_seeds=1)[0]
            gs, os_ = load_linear_circuit(sp, n_in, m_out)
            gs, os_ = prune_dead_linear(n_in, gs, os_)
            write_linear_slp(seed_p, n_in, gs, os_, f"ab_seed_{cid}")
        else:
            subprocess.run(
                [str(xb), str(mat_p), str(seed_p), "--mode", "rnbp", "--runs", "4", "--cap", str(cap), "--threads", "2", "--seed", "999"],
                capture_output=True, text=True, check=True,
            )
            gs, os_ = load_linear_circuit(seed_p, n_in, m_out)
        ok0, g0, d0, _, _ = verify_linear(n_in, rows, gs, os_)
        assert ok0 and d0 <= cap

        row = {"case": cid, "map": mname, "cap": cap, "start_g": g0, "start_d": d0}
        for label, exe in [("v21b", v21), ("v23", v23)]:
            out_slp = out_dir / f"{cid}_{label}.slp"
            cmd = [
                str(exe), "search", str(mat_p), str(out_slp),
                "--cap", str(cap), "--seconds", str(secs), "--threads", "2",
                "--dual", "--seed-rng", "20261215", "--seed", str(seed_p),
            ]
            rc, txt, wall, cpu_s = run_measured(cmd)
            assert rc == 0, f"{label} failed on {cid}: {txt[-300:]}"
            gf, of = load_linear_circuit(out_slp, n_in, m_out)
            gf, of = prune_dead_linear(n_in, gf, of)
            okf, fg, fd, deadf, _ = verify_linear(n_in, rows, gf, of)
            assert okf and deadf == 0 and fd <= cap
            stat_ln = [ln for ln in txt.splitlines() if "DONE]" in ln][-1]
            row[label] = {"g": fg, "d": fd, "wall_s": round(wall, 2), "cpu_s": round(cpu_s, 2), "stat": stat_ln}
            if fg < g0 or (fg == g0 and fd < d0):
                save_verified_linear_record(mname, mat_p, gf, of, f"AB-{label}-{cid}")

        g21, g23 = row["v21b"]["g"], row["v23"]["g"]
        d21, d23 = row["v21b"]["d"], row["v23"]["d"]
        if (g23, d23) < (g21, d21):
            wins_23 += 1; tag = "v23 WIN"
        elif (g21, d21) < (g23, d23):
            wins_21 += 1; tag = "v21b WIN"
        else:
            ties += 1; tag = "TIE"

        print(
            f"[{cid:18s}] start={g0}@{d0} | v21b={g21}@{d21} ({row['v21b']['cpu_s']:.2f}cpu) | "
            f"v23={g23}@{d23} ({row['v23']['cpu_s']:.2f}cpu) -> {tag}",
            flush=True,
        )
        print(f"    v23 stat: {row['v23']['stat']}", flush=True)
        results.append(row)

    summary = {"wins_v23": wins_23, "wins_v21b": wins_21, "ties": ties, "results": results}
    (out_dir / "ab_v23_vs_v21b.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n=== A/B SUMMARY (v23 Global-FO1/FO2-Collide vs v21b): {wins_23}W - {wins_21}L - {ties}T ===", flush=True)


if __name__ == "__main__":
    main()
