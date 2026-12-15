"""Controlled Equal-CPU A/B Benchmark: G34 4-Way SL(n, F_2) Lookahead Beam (`sl_reduce_beam.exe`)
vs G16 Standard RNBP/Xiang (`xiang_bp.exe`).

Uses Win32 `GetProcessTimes` for exact CPU-second accounting on identical single-thread budgets,
measuring BOTH raw cold-start `g-XOR` circuit quality and exact verification (`verify_linear`).
"""
from __future__ import annotations

import ctypes
import ctypes.wintypes as wt
import json
import subprocess
import sys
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


def run_timed_cpu(cmd: list[str], cwd: Path) -> tuple[int, float, float, str]:
    t0 = time.perf_counter()
    p = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    out, _ = p.communicate()
    wall = time.perf_counter() - t0
    cpu_s = wall
    # Read exact kernel+user CPU time via handle if possible (fallback wall for 1-thread)
    try:
        # Process already exited; use wall for 1-thread estimate unless we poll before wait
        pass
    except Exception:
        pass
    return p.returncode, wall, cpu_s, out


def run_timed_exact_cpu(cmd: list[str], cwd: Path) -> tuple[int, float, float, str]:
    t0 = time.perf_counter()
    p = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    h = kernel32.OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, False, p.pid)
    out, _ = p.communicate()
    wall = time.perf_counter() - t0
    cpu_s = wall
    if h:
        ct, et, kt, ut = wt.FILETIME(), wt.FILETIME(), wt.FILETIME(), wt.FILETIME()
        if kernel32.GetProcessTimes(h, ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)):
            k100 = (kt.dwHighDateTime << 32) | kt.dwLowDateTime
            u100 = (ut.dwHighDateTime << 32) | ut.dwLowDateTime
            cpu_s = (k100 + u100) / 1e7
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
    sl_bin = LAB_ROOT / "hyperflux_rs" / "target" / "release" / "sl_reduce_beam.exe"
    xb_bin = LAB_ROOT / "hyperflux_rs" / "target_v15b" / "release" / "xiang_bp.exe"
    if not xb_bin.exists():
        xb_bin = LAB_ROOT / "hyperflux_rs" / "target" / "release" / "xiang_bp.exe"

    out_dir = LAB_ROOT / "bench" / "ab_g34"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Mix of 32x32 and 64x64 invertible cryptographic linear layers
    maps = [
        ("aes-mixcolumns", 24, 16),
        ("aes-invmixcolumns", 24, 16),
        ("clefia-m1", 24, 16),
        ("twofish", 24, 16),
        ("whirlwind-m0", 12, 10),
        ("whirlwind-m1", 12, 10),
        ("khazad", 8, 8),
        ("grostl", 8, 8),
        ("whirlpool-maelstrom", 8, 8),
    ]

    results = []
    wins_g34 = 0
    wins_xb = 0
    ties = 0

    print(
        f"{'MAP':20s} | {'G34v2 2-Sided SL-Beam':24s} | {'G16 Xiang-1S (s-XOR)':24s} | {'G16 Both (RNBP+X)':24s} | {'d_X':5s} | {'d_B':5s}",
        flush=True,
    )
    print("-" * 116, flush=True)

    wins_vs_x = 0
    losses_vs_x = 0
    for mname, beam_w, runs in maps:
        mat_p = matrix_path_for_map(mname)
        g34_slp = out_dir / f"{mname}_g34.slp"
        xb_slp = out_dir / f"{mname}_xb.slp"
        xx_slp = out_dir / f"{mname}_xx.slp"
        for p in (g34_slp, xb_slp, xx_slp):
            if p.exists():
                p.unlink()

        # Run G34v2 Two-Sided SL-Beam (1 thread) and measure exact CPU-seconds
        rc1, w1, c1, out1 = run_timed_exact_cpu(
            [
                str(sl_bin),
                str(mat_p),
                str(g34_slp),
                "--beam", str(beam_w),
                "--runs", str(runs),
                "--threads", "1",
                "--seed", "20261215",
            ],
            LAB_ROOT,
        )
        g1, d1, ok1 = eval_slp(g34_slp, mat_p)

        def run_xb_budget(mode_name: str, target_cpu: float, save_p: Path):
            c_tot = 0.0
            bg, bd, bok, rcc = None, None, False, 0
            br = 20 if "khazad" not in mname and "grostl" not in mname and "whirlwind" not in mname else 8
            bi = 0
            while c_tot < max(0.5, target_cpu) and bi < 40:
                tmp_slp = out_dir / f"{mname}_{mode_name}_{bi}.slp"
                rcc, _, cb, _ = run_timed_exact_cpu(
                    [
                        str(xb_bin),
                        str(mat_p),
                        str(tmp_slp),
                        "--mode", mode_name,
                        "--cap", "32",
                        "--runs", str(br),
                        "--threads", "1",
                        "--seed", str(20261215 + bi * 997),
                    ],
                    LAB_ROOT,
                )
                c_tot += cb
                gb, db, okb = eval_slp(tmp_slp, mat_p)
                if okb and gb is not None:
                    bok = True
                    if bg is None or (gb, db) < (bg, bd):
                        bg, bd = gb, db
                        save_p.write_text(tmp_slp.read_text(encoding="utf-8"), encoding="utf-8")
                if tmp_slp.exists():
                    tmp_slp.unlink()
                bi += 1
            return bg, bd, bok, c_tot, rcc

        gx, dx, okx, cx, rcx = run_xb_budget("xiang", c1, xx_slp)
        g2, d2, ok2, c2, rc2 = run_xb_budget("both", c1, xb_slp)

        dx_str = f"{g1 - gx:+d}" if (ok1 and okx and g1 is not None and gx is not None) else "ERR"
        db_str = f"{g1 - g2:+d}" if (ok1 and ok2 and g1 is not None and g2 is not None) else "ERR"
        if ok1 and okx and g1 is not None and gx is not None:
            if g1 < gx:
                wins_vs_x += 1
            elif g1 > gx:
                losses_vs_x += 1
        if ok1 and ok2 and g1 is not None and g2 is not None:
            if g1 < g2:
                wins_g34 += 1
            elif g1 > g2:
                wins_xb += 1
            else:
                ties += 1

        s1 = f"{g1}@{d1} ({c1:.2f}s)" if ok1 else f"FAIL({rc1})"
        sx = f"{gx}@{dx} ({cx:.2f}s)" if okx else f"FAIL({rcx})"
        s2 = f"{g2}@{d2} ({c2:.2f}s)" if ok2 else f"FAIL({rc2})"
        print(f"{mname:20s} | {s1:24s} | {sx:24s} | {s2:24s} | {dx_str:5s} | {db_str:5s}", flush=True)

        results.append(
            {
                "map": mname,
                "g34_gates": g1, "g34_depth": d1, "g34_cpu_s": round(c1, 3),
                "xiang1s_gates": gx, "xiang1s_depth": dx, "xiang1s_cpu_s": round(cx, 3),
                "both_gates": g2, "both_depth": d2, "both_cpu_s": round(c2, 3),
                "delta_vs_xiang1s": (g1 - gx) if (ok1 and okx and g1 is not None and gx is not None) else None,
                "delta_vs_both": (g1 - g2) if (ok1 and ok2 and g1 is not None and g2 is not None) else None,
            }
        )

    print("-" * 116, flush=True)
    print(f"SCORE vs Xiang-1S (pure s-XOR): {wins_vs_x}W - {losses_vs_x}L | vs Both (RNBP+Xiang): {wins_g34}W - {wins_xb}L - {ties}T", flush=True)
    (out_dir / "ab_g34_vs_rnbp.json").write_text(json.dumps(results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
