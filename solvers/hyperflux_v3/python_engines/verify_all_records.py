"""Zero-Trust Triple Verification & Live-Frontier Audit Suite (`verify_all_records.py`):
Audits EVERY claimed linear and S-box circuit inside `algo_breakthrough_lab/records/`:
  1) Internal solver verification (exact GF(2) matrix match + 0 dead gates; 256/256 S-box + #NOT=0)
  2) Independent Zero-Trust verifier (`scripts/verify_circuit_independent.py --tamper-test`)
  3) Joe-b-20 official checker (`xor-circuit-research-v9/circuits/check.py`)
  4) Strict non-dominance against the LIVE updated external frontier (Joe-b-20 HEAD + v3_pingpong_goal/live_frontier/)
  5) Exact SHA-256 checksums for every `.circ.txt` and `.slp` file
  6) Optional `--prune-dominated` mode to remove any non-record / internally-dominated files!

STRICT ISOLATION: Read-only on external repos; writes ONLY inside `algo_breakthrough_lab/`.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

from circuit_core import (
    LAB_ROOT,
    V9_REPO,
    load_linear_circuit,
    parse_matrix_file,
    run_independent_verifier,
    verify_linear,
)
from live_frontier import collect_linear_frontier, collect_sbox_frontier
from sbox_core import ensure_sbox_json, load_sbox_circuit, load_sbox_table, verify_sbox

JOE_CHECK = V9_REPO / "circuits" / "check.py"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def ensure_linear_mat_sidecar(map_name: str, rec_dir: Path) -> Path:
    src_mat = V9_REPO / "circuits" / map_name / f"{map_name}.mat.txt"
    dst_mat = rec_dir / f"{map_name}.mat.txt"
    if not dst_mat.exists() and src_mat.exists():
        shutil.copy2(src_mat, dst_mat)
    return src_mat


def ensure_sbox_fn_sidecar(sbox_name: str, rec_dir: Path, tbl: List[int]) -> Path:
    fn_p = rec_dir / f"{sbox_name}.fn.json"
    joe_fn = V9_REPO / "circuits" / sbox_name / f"{sbox_name}.fn.json"
    if joe_fn.exists():
        fn_p.write_text(joe_fn.read_text(encoding="utf-8"), encoding="utf-8")
    else:
        fn_p.write_text(
            json.dumps({"name": sbox_name, "n_inputs": 8, "n_outputs": 8, "table": list(tbl)}),
            encoding="utf-8",
        )
    return fn_p


def run_joe_check(ncff_p: Path) -> Tuple[bool, str]:
    r = subprocess.run([sys.executable, str(JOE_CHECK), str(ncff_p)], capture_output=True, text=True)
    return (r.returncode == 0), (r.stdout + r.stderr).strip()


def audit_all(prune_dominated: bool = False) -> dict:
    ext_lin = collect_linear_frontier()
    ext_sbox = collect_sbox_frontier()

    # ---------- 1. LINEAR AUDIT ----------
    lin_records: List[dict] = []
    lin_by_map: Dict[str, List[dict]] = defaultdict(list)
    lin_root = LAB_ROOT / "records" / "linear"
    if lin_root.exists():
        for mdir in sorted(lin_root.iterdir()):
            if not mdir.is_dir():
                continue
            mname = mdir.name
            mat_p = ensure_linear_mat_sidecar(mname, mdir)
            if not mat_p.exists():
                continue
            n_in, m_out, rows = parse_matrix_file(mat_p)
            ext_pts = [(e["gates"], e["depth"]) for e in ext_lin.get(mname, [])]

            for ncff_p in sorted(mdir.glob("*.circ.txt")):
                slp_p = ncff_p.with_name(ncff_p.name.replace(".circ.txt", ".slp"))
                gs, outs = load_linear_circuit(ncff_p, n_in, m_out)
                ok_int, g, d, dead, msg = verify_linear(n_in, rows, gs, outs)
                if not ok_int or dead != 0:
                    print(f"  [LIN FAIL INTERNAL] {ncff_p.name}: ok={ok_int} dead={dead} {msg}", flush=True)
                    continue
                dom_ext = any(eg <= g and ed <= d for eg, ed in ext_pts)
                if dom_ext:
                    if prune_dominated:
                        ncff_p.unlink(missing_ok=True)
                        slp_p.unlink(missing_ok=True)
                        print(f"  [LIN PRUNED EXT-DOM] {mname} {g}@{d} ({ncff_p.name})", flush=True)
                    continue
                lin_by_map[mname].append({
                    "map": mname, "gates": g, "depth": d, "dead": dead,
                    "ncff": ncff_p, "slp": slp_p, "mat_p": mat_p,
                    "ext_pareto": ext_pts,
                })

    # Keep only mutually non-dominated linear records per map, then TRIPLE VERIFY every single one!
    for mname, items in sorted(lin_by_map.items()):
        # Sort by (gates, depth) and keep unique Pareto
        items.sort(key=lambda r: (r["gates"], r["depth"], r["ncff"].name))
        kept = []
        for it in items:
            if any(k["gates"] <= it["gates"] and k["depth"] <= it["depth"] for k in kept):
                if prune_dominated:
                    it["ncff"].unlink(missing_ok=True)
                    it["slp"].unlink(missing_ok=True)
                continue
            kept.append(it)
        for it in kept:
            g, d = it["gates"], it["depth"]
            ncff_p, slp_p, mat_p = it["ncff"], it["slp"], it["mat_p"]
            ok_indep, _ = run_independent_verifier("d-XOR", mat_p, slp_p if slp_p.exists() else ncff_p, g, d, tamper=True)
            ok_joe, joe_out = run_joe_check(ncff_p)
            # Compute delta vs external frontier at depth <= d (and vs external global min)
            ext_at_d = [eg for eg, ed in it["ext_pareto"] if ed <= d]
            ext_best_d = min(ext_at_d) if ext_at_d else None
            ext_global = min((eg for eg, _ in it["ext_pareto"]), default=None)
            rec = {
                "map": mname,
                "gates": g,
                "depth": d,
                "dead": 0,
                "ext_best_at_d": ext_best_d,
                "delta_at_d": (g - ext_best_d) if ext_best_d is not None else None,
                "ext_global_min": ext_global,
                "beats_global_min": (ext_global is not None and g < ext_global),
                "indep_tamper_pass": ok_indep,
                "joe_check_pass": ok_joe,
                "ncff": str(ncff_p),
                "slp": str(slp_p) if slp_p.exists() else None,
                "ncff_sha256": sha256_file(ncff_p),
                "slp_sha256": sha256_file(slp_p) if slp_p.exists() else None,
            }
            lin_records.append(rec)
            print(
                f"  [LIN RECORD] {mname:26s} {g:4d}@{d:<2d} | ext@d={str(ext_best_d):>4s} "
                f"(delta={str(rec['delta_at_d']):>4s}) glob={rec['beats_global_min']} | "
                f"indep={ok_indep} joe={ok_joe}",
                flush=True,
            )

    # ---------- 2. S-BOX AUDIT ----------
    sbox_records: List[dict] = []
    sbox_by_name: Dict[str, List[dict]] = defaultdict(list)
    sbox_root = LAB_ROOT / "records" / "sbox"
    if sbox_root.exists():
        for sdir in sorted(sbox_root.iterdir()):
            if not sdir.is_dir():
                continue
            sname = sdir.name
            try:
                tbl = load_sbox_table(sname)
            except Exception:
                continue
            ensure_sbox_fn_sidecar(sname, sdir, tbl)
            spec_p = ensure_sbox_json(sname)
            ext_pts = [(e["A"], e["AD"], e["G"], e["GD"]) for e in ext_sbox.get(sname, [])]

            for ncff_p in sorted(sdir.glob("*.circ.txt")):
                slp_p = ncff_p.with_name(ncff_p.name.replace(".circ.txt", ".slp"))
                gs, os_ = load_sbox_circuit(ncff_p)
                ok_int, m = verify_sbox(tbl, gs, os_)
                if not ok_int or m["NOT"] != 0 or m["dead"] != 0:
                    print(f"  [SBOX FAIL INTERNAL] {ncff_p.name}: ok={ok_int} m={m}", flush=True)
                    continue
                pt = (m["A"], m["AD"], m["G"], m["GD"])
                dom_ext = any(ea <= pt[0] and ead <= pt[1] and eg <= pt[2] and egd <= pt[3] for ea, ead, eg, egd in ext_pts)
                if dom_ext:
                    if prune_dominated:
                        ncff_p.unlink(missing_ok=True)
                        slp_p.unlink(missing_ok=True)
                        print(f"  [SBOX PRUNED EXT-DOM] {sname} {pt} ({ncff_p.name})", flush=True)
                    continue
                sbox_by_name[sname].append({
                    "sbox": sname, "m": m, "pt": pt,
                    "ncff": ncff_p, "slp": slp_p, "spec_p": spec_p,
                    "ext_pareto": ext_pts,
                })

    for sname, items in sorted(sbox_by_name.items()):
        items.sort(key=lambda r: (r["pt"][0], r["pt"][1], r["pt"][2], r["pt"][3], r["ncff"].name))
        kept = []
        for it in items:
            a, ad, g, gd = it["pt"]
            if any(k["pt"][0] <= a and k["pt"][1] <= ad and k["pt"][2] <= g and k["pt"][3] <= gd for k in kept):
                if prune_dominated:
                    it["ncff"].unlink(missing_ok=True)
                    it["slp"].unlink(missing_ok=True)
                continue
            kept.append(it)
        for it in kept:
            m = it["m"]
            ncff_p, slp_p, spec_p = it["ncff"], it["slp"], it["spec_p"]
            ok_indep, _ = run_independent_verifier(
                "sbox", spec_p, slp_p if slp_p.exists() else ncff_p, m["G"], m["GD"], m["A"], tamper=True
            )
            ok_joe, joe_out = run_joe_check(ncff_p)
            rec = {
                "sbox": sname,
                "A": m["A"], "AD": m["AD"], "G": m["G"], "GD": m["GD"],
                "XOR": m["XOR"], "XNOR": m["XNOR"], "NOT": m["NOT"],
                "indep_tamper_pass": ok_indep,
                "joe_check_pass": ok_joe,
                "ncff": str(ncff_p),
                "slp": str(slp_p) if slp_p.exists() else None,
                "ncff_sha256": sha256_file(ncff_p),
                "slp_sha256": sha256_file(slp_p) if slp_p.exists() else None,
            }
            sbox_records.append(rec)
            print(
                f"  [SBOX RECORD] {sname:15s} {m['A']:3d}/{m['AD']:<2d}/{m['G']:3d}/{m['GD']:<2d} "
                f"(XOR={m['XOR']:3d} XNOR={m['XNOR']:2d} NOT=0) | indep={ok_indep} joe={ok_joe}",
                flush=True,
            )

    summary = {
        "linear_count": len(lin_records),
        "linear_all_triple_pass": all(r["indep_tamper_pass"] and r["joe_check_pass"] for r in lin_records),
        "sbox_count": len(sbox_records),
        "sbox_all_triple_pass": all(r["indep_tamper_pass"] and r["joe_check_pass"] for r in sbox_records),
        "linear_records": lin_records,
        "sbox_records": sbox_records,
    }
    out_p = LAB_ROOT / "records" / "VERIFIED_AUDIT_SUMMARY.json"
    out_p.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(
        f"\n=== AUDIT COMPLETE: LINEAR={len(lin_records)} (100% pass={summary['linear_all_triple_pass']}) | "
        f"SBOX={len(sbox_records)} (100% pass={summary['sbox_all_triple_pass']}) -> {out_p} ===",
        flush=True,
    )
    return summary


if __name__ == "__main__":
    prune = "--prune-dominated" in sys.argv
    audit_all(prune_dominated=prune)
