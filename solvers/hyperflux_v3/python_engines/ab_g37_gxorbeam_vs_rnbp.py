"""Controlled Equal-CPU A/B Benchmark: G37 Pure-Rust Two-Sided g-XOR Middle-Meet Beam
(`gxor_beam.exe`: Input Column-Pair Factor + Output Acyclic Row-Cancel + Primal/Tellegen-Dual)
vs G16 Full-Cancellation RNBP/Xiang (`xiang_bp.exe --mode both`) at EQUAL Win32 CPU-seconds.

Tests 9 diverse matrices (32x32, 64x32 rectangular, 64x64 MDS, 128x128 ARIA) cold from scratch!
"""
from __future__ import annotations

import ctypes
import ctypes.wintypes as wt
import json
import subprocess
import time
from pathlib import Path

from circuit_core import (
    LAB_ROOT,
    load_linear_circuit,
    matrix_path_for_map,
    parse_matrix_file,
    verify_linear,
)

kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
PROCESS_QUERY_LIMITED_INFORMATION = 0x1000


def run_timed_exact_cpu(cmd: list[str], cwd: Path) -> tuple[int, float, float, str]:
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    h = kernel32.OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, False, p.pid)
    out, _ = p.communicate()
    wall = time.perf_counter() - t0
    cpu_s = wall
    if h:
        ct, et, kt, ut = wt.FILETIME(), wt.FILETIME(), wt.FILETIME(), wt.FILETIME()
        if kernel32.GetProcessTimes(h, ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)):
            cpu_s = (((kt.dwHighDateTime << 32) | kt.dwLowDateTime) + ((ut.dwHighDateTime << 32) | ut.dwLowDateTime)) / 1e7
        kernel32.CloseHandle(h)
    return p.returncode, wall, cpu_s, out


def eval_slp(slp: Path, mat_p: Path) -> tuple[int | None, int | None, bool]:
    if not slp.exists():
        return None, None, False
    n_in, m_out, rows = parse_matrix_file(mat_p)
    gates, outs = load_linear_circuit(slp, n_in, m_out)
    ok, g, d, dd, _ = verify_linear(n_in, rows, gates, outs)
    if not ok:
        return None, None, False
    return g, d, True


def main() -> None:
    gx_bin = LAB_ROOT / "hyperflux_rs" / "target" / "release" / "gxor_beam.exe"
    xb_bin = LAB_ROOT / "hyperflux_rs" / "target_v15b" / "release" / "xiang_bp.exe"
    out_dir = LAB_ROOT / "bench" / "ab_g37"
    out_dir.mkdir(parents=True, exist_ok=True)

    maps = [
        ("aes-mixcolumns", 12, 8),
        ("aes-invmixcolumns", 12, 8),
        ("aes-mc-invmc-combined", 12, 8),
        ("khazad", 8, 8),
        ("grostl", 8, 8),
        ("whirlpool-maelstrom", 8, 8),
        ("fox-mu8", 8, 8),
        ("bkl16-8x8-gf256", 8, 8),
        ("aria", 6, 4),
    ]

    print(
        f"{'MAP':24s} | {'G37 2-Sided g-XOR Beam':26s} | {'G16 RNBP+Xiang (Both)':26s} | {'DELTA':7s}",
        flush=True,
    )
    print("-" * 94, flush=True)

    results = []
    wins = losses = ties = 0
    for mname, bw, runs in maps:
        mat_p = matrix_path_for_map(mname)
        g37_slp = out_dir / f"{mname}_g37.slp"
        xb_slp = out_dir / f"{mname}_xb.slp"
        for p in (g37_slp, xb_slp):
            if p.exists():
                p.unlink()

        rc1, _, c1, _ = run_timed_exact_cpu(
            [str(gx_bin), str(mat_p), str(g37_slp), "--beam", str(bw), "--runs", str(runs), "--threads", "1", "--seed", "20261215"],
            LAB_ROOT,
        )
        g1, d1, ok1 = eval_slp(g37_slp, mat_p)

        c2 = 0.0
        bg, bd, bok, rc2 = None, None, False, 0
        br = 12 if mname in ("aes-mixcolumns", "aes-invmixcolumns", "aes-mc-invmc-combined") else 6
        bi = 0
        while c2 < max(0.5, c1) and bi < 25:
            tmp_slp = out_dir / f"{mname}_xb_{bi}.slp"
            rc2, _, cb, _ = run_timed_exact_cpu(
                [str(xb_bin), str(mat_p), str(tmp_slp), "--mode", "both", "--cap", "32", "--runs", str(br), "--threads", "1", "--seed", str(20261215 + bi * 997)],
                LAB_ROOT,
            )
            c2 += cb
            gb, db, okb = eval_slp(tmp_slp, mat_p)
            if okb and gb is not None:
                bok = True
                if bg is None or (gb, db) < (bg, bd):
                    bg, bd = gb, db
                    xb_slp.write_text(tmp_slp.read_text(encoding="utf-8"), encoding="utf-8")
            if tmp_slp.exists():
                tmp_slp.unlink()
            bi += 1

        d_str = "ERR"
        if ok1 and bok and g1 is not None and bg is not None:
            diff = g1 - bg
            d_str = f"{diff:+d}"
            if diff < 0:
                wins += 1
            elif diff > 0:
                losses += 1
            else:
                ties += 1
        elif ok1 and not bok:
            d_str = "G37ONLY"
            wins += 1

        s1 = f"{g1}@{d1} ({c1:.2f}s)" if ok1 else f"FAIL({rc1})"
        s2 = f"{bg}@{bd} ({c2:.2f}s)" if bok else f"FAIL({rc2})"
        print(f"{mname:24s} | {s1:26s} | {s2:26s} | {d_str:7s}", flush=True)
        results.append(
            {
                "map": mname,
                "g37_g": g1, "g37_d": d1, "g37_cpu_s": round(c1, 3),
                "xb_g": bg, "xb_d": bd, "xb_cpu_s": round(c2, 3),
                "delta": (g1 - bg) if (ok1 and bok and g1 is not None and bg is not None) else None,
            }
        )

    print("-" * 94, flush=True)
    print(f"SCORE (G37 Two-Sided g-XOR Beam vs G16 RNBP+Xiang at EQUAL CPU-s): {wins}W - {losses}L - {ties}T", flush=True)
    (out_dir / "ab_g37_vs_rnbp.json").write_text(json.dumps(results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
