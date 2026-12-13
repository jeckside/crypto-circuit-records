#!/usr/bin/env python3
"""Step 4: Deep polish of 7 flagship SM4 & 28-AND ISO S-boxes via:
  Stage A: 24-thread Rust crypto_circuit_hunter.exe sbox --squeeze (90s)
  Stage B: 16-worker CaDiCaL SAT-LNS (sat_lns_sbox.py, 60s, conflicts=60000)
  Stage C: 24-thread Rust crypto_circuit_hunter.exe sbox --pull (30s)

Accepts ONLY strictly improved or strictly new non-dominated Pareto circuits (#NOT=0, 256/256 PASS)
verified by verify_circuit_independent.py and (for SM4 / Camellia S1) Joe's boolflux/cli.py verify!
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys
import time
from typing import Dict, List, Tuple

ROOT = pathlib.Path(r"C:\SCIENCE\crypto_circuit_record")
SCRIPTS = ROOT / "scripts"
BENCH = ROOT / "data" / "benchmarks"
RUST_BIN = ROOT / "rust_solver" / "target" / "release" / "crypto_circuit_hunter.exe"
VENV_PY = ROOT / ".venv" / "Scripts" / "python.exe"
SAT_SBOX = SCRIPTS / "sat_lns_sbox.py"
VER_PY = ROOT / "github_repo" / "verify_circuit_independent.py"
PARETO_JSON = ROOT / "github_repo" / "circuits" / "iso_sboxes_full" / "iso_sbox_pareto_summary.json"
STAGE1_JSON = ROOT / "joe_collab" / "sbox_28and_audit" / "bfe51b5_transfer_summary.json"

JC = ROOT / "joe_collab"
OUT_DIR = JC / "sbox_deep_polish"
OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(JC / "sbox_28and_audit"))
import sat_lns_sbox as S  # noqa: E402
import transfer_bfe51b5_to_iso as TR  # noqa: E402

FLAGSHIPS = [
    ("sm4_a32_ad7_g108_gd27",    "sm4_sbox",    "sm4-sbox",    "SM4 S-Box (ISO/IEC 18033-3, GB/T 32907-2016, RFC 8998)", JC / "sm4_for_boolflux" / "sm4-sbox-a32-ad7-g108-gd27-xx76-23.slp"),
    ("sm4_a28_ad4_g132_gd22",    "sm4_sbox",    "sm4-sbox",    "SM4 S-Box (ISO/IEC 18033-3, GB/T 32907-2016, RFC 8998)", JC / "sbox_28and_audit" / "new_pareto" / "sm4_sbox" / "sm4_sbox_a28_ad4_g132_gd22.slp"),
    ("sm4_a28_ad5_g130_gd26",    "sm4_sbox",    "sm4-sbox",    "SM4 S-Box (ISO/IEC 18033-3, GB/T 32907-2016, RFC 8998)", JC / "sm4_for_boolflux" / "sm4-sbox-a28-ad5-g130-gd26-xx102-28.slp"),
    ("camellia_a28_ad5_g128_gd25", "camellia_s1", "camellia-s1", "Camellia S1 S-Box (ISO/IEC 18033-3, RFC 3713)",         JC / "sbox_28and_audit" / "new_pareto" / "camellia_s1" / "camellia_s1_a28_ad5_g128_gd25.slp"),
    ("clefia_a28_ad5_g130_gd20", "clefia_s1",   "clefia-s1",   "CLEFIA S1 S-Box (ISO/IEC 29192-2, RFC 6114)",              JC / "sbox_28and_audit" / "new_pareto" / "clefia_s1" / "clefia_s1_a28_ad5_g130_gd20.slp"),
    ("aria_s2_a28_ad5_g131_gd21", "aria_s2",    "aria-s2",     "ARIA S2 / SB2 S-Box (ISO/IEC 18033-3, RFC 5794)",          JC / "sbox_28and_audit" / "new_pareto" / "aria_s2" / "aria_s2_a28_ad5_g131_gd21.slp"),
    ("aria_s2_inv_a28_ad4_g131_gd23", "aria_s2_inv", "aria-s2-inv", "ARIA S2^-1 / SB4 S-Box (ISO/IEC 18033-3, RFC 5794)",  JC / "sbox_28and_audit" / "new_pareto" / "aria_s2_inv" / "aria_s2_inv_a28_ad4_g131_gd23.slp"),
]


def dominates(k1, k2):
    return k1 != k2 and all(a <= b for a, b in zip(k1, k2))


def win_to_wsl(p: pathlib.Path) -> str:
    s = str(p.resolve())
    return f"/mnt/{s[0].lower()}{s[2:].replace(chr(92), '/')}"


def main():
    t0 = time.perf_counter()
    orig_pareto = json.loads(PARETO_JSON.read_text(encoding="utf-8"))
    s1_data = json.loads(STAGE1_JSON.read_text(encoding="utf-8"))

    # Build current merged Pareto sets (orig + Stage 1 bfe51b5) per ISO target
    cur_frontiers: Dict[str, set] = {}
    for iso_name, pts in orig_pareto.items():
        s = {(x["A"], x["AD"], x["G"], x["GD"]) for x in pts}
        if iso_name in s1_data.get("iso_results", {}):
            for x in s1_data["iso_results"][iso_name].get("new_non_dominated_points", []):
                s.add((x["A"], x["AD"], x["G"], x["GD"]))
        # keep only non-dominated
        nd = {k1 for k1 in s if not any(dominates(k2, k1) for k2 in s)}
        cur_frontiers[iso_name] = nd

    harvested_by_iso: Dict[str, List[Tuple[int, int, int, int, pathlib.Path, str]]] = {}
    run_summary = []

    for label, iso_name, iso_slug, iso_desc, seed_p in FLAGSHIPS:
        assert seed_p.exists(), f"Missing seed {seed_p}"
        spec_p = BENCH / f"{iso_name}.json"
        in_tt, out_tt = S.load_sbox_spec(str(spec_p))
        sg0, so0 = S.load_sbox_slp(str(seed_p))
        ok0, a0, ad0, g0, gd0, *_ = S.eval_sbox(sg0, so0, in_tt, out_tt)
        assert ok0, f"Seed invalid: {seed_p}"

        wdir = OUT_DIR / label
        wdir.mkdir(parents=True, exist_ok=True)
        print(f"\n=== POLISHING {label} ({iso_name}: start={a0}/{ad0}/{g0}/{gd0}) ===", flush=True)

        # Stage A: 90s Rust --squeeze
        sq_p = wdir / f"{label}_sq.slp"
        subprocess.run([
            str(RUST_BIN), "sbox", str(spec_p), str(sq_p),
            "--seed", str(seed_p), "--seconds", "90", "--threads", "24",
            "--cap-a", str(a0), "--cap-ad", str(ad0), "--cap-g", str(g0),
            "--cap-gd", str(gd0), "--target-gd", str(gd0),
            "--kmax", "9", "--squeeze",
        ], capture_output=True, text=True)

        cands = [seed_p]
        if sq_p.exists():
            cands.append(sq_p)
        cands.extend(sorted(wdir.glob(f"{label}_sq_a*.slp")))

        best_p = seed_p
        best_key = (a0, ad0, g0, gd0)
        local_pts = []
        for cf in cands:
            cg, co = S.load_sbox_slp(str(cf))
            okc, ca, cad, cgn, cgd, *_ = S.eval_sbox(cg, co, in_tt, out_tt)
            if okc and ca <= a0 and cad <= ad0:
                local_pts.append((ca, cad, cgn, cgd, cf, label))
                if (cgn, cgd) < (best_key[2], best_key[3]):
                    best_key = (ca, cad, cgn, cgd)
                    best_p = cf
        print(f"  [Stage A Rust --squeeze 90s] best={best_key[0]}/{best_key[1]}/{best_key[2]}/{best_key[3]}", flush=True)

        # Stage B: 60s CaDiCaL SAT-LNS
        sat_p = wdir / f"{label}_sat.slp"
        subprocess.run([
            str(VENV_PY), str(SAT_SBOX), str(spec_p), str(best_p), str(sat_p),
            "--seconds", "60", "--rounds", "3", "--workers", "16",
            "--cap-a", str(best_key[0]), "--cap-ad", str(best_key[1]), "--cap-gd", str(best_key[3]),
            "--solver", "cadical195", "--conflicts", "60000",
        ], capture_output=True, text=True)
        if sat_p.exists():
            cg, co = S.load_sbox_slp(str(sat_p))
            oks, sa, sad, sgn, sgd, *_ = S.eval_sbox(cg, co, in_tt, out_tt)
            if oks and sa <= a0 and sad <= ad0:
                local_pts.append((sa, sad, sgn, sgd, sat_p, label))
                if (sgn, sgd) < (best_key[2], best_key[3]):
                    best_key = (sa, sad, sgn, sgd)
                    best_p = sat_p
        print(f"  [Stage B CaDiCaL SAT-LNS 60s] best={best_key[0]}/{best_key[1]}/{best_key[2]}/{best_key[3]}", flush=True)

        # Stage C: 30s Rust --pull
        pull_p = wdir / f"{label}_pull.slp"
        tgt_gd = max(14, best_key[3] - 4)
        subprocess.run([
            str(RUST_BIN), "sbox", str(spec_p), str(pull_p),
            "--seed", str(best_p), "--seconds", "30", "--threads", "24",
            "--cap-a", str(best_key[0]), "--cap-ad", str(best_key[1]), "--cap-g", str(best_key[2] + 4),
            "--cap-gd", str(best_key[3]), "--target-gd", str(tgt_gd),
            "--kmax", "9", "--pull",
        ], capture_output=True, text=True)
        for pf in [pull_p] + sorted(wdir.glob(f"{label}_pull_a*.slp")):
            if not pf.exists():
                continue
            pg, po = S.load_sbox_slp(str(pf))
            okp, pa, pad, pgn, pgd, *_ = S.eval_sbox(pg, po, in_tt, out_tt)
            if okp and pa <= a0 and pad <= ad0:
                local_pts.append((pa, pad, pgn, pgd, pf, label))
        best_gd = min(local_pts, key=lambda x: (x[3], x[2]))
        print(f"  [Stage C Rust --pull 30s] best_minG={best_key} | best_minGD={best_gd[:4]}", flush=True)

        harvested_by_iso.setdefault(iso_name, []).extend(local_pts)
        run_summary.append({
            "label": label,
            "iso_name": iso_name,
            "start": [a0, ad0, g0, gd0],
            "best_minG": list(best_key),
            "best_minGD": list(best_gd[:4]),
            "strictly_improved_minG": (best_key[2], best_key[3]) < (g0, gd0),
        })

    # Extract strictly new non-dominated points across all harvested circuits!
    iso_meta = {
        "sm4_sbox":    ("sm4-sbox",    "SM4 S-Box (ISO/IEC 18033-3, GB/T 32907-2016, RFC 8998)"),
        "camellia_s1": ("camellia-s1", "Camellia S1 S-Box (ISO/IEC 18033-3, RFC 3713)"),
        "clefia_s1":   ("clefia-s1",   "CLEFIA S1 S-Box (ISO/IEC 29192-2, RFC 6114)"),
        "aria_s2":     ("aria-s2",     "ARIA S2 / SB2 S-Box (ISO/IEC 18033-3, RFC 5794)"),
        "aria_s2_inv": ("aria-s2-inv", "ARIA S2^-1 / SB4 S-Box (ISO/IEC 18033-3, RFC 5794)"),
    }
    new_dir = OUT_DIR / "new_improvements"
    new_dir.mkdir(parents=True, exist_ok=True)
    verified_improvements = []
    bf_checks_sm4 = []
    bf_checks_cam = []

    for iso_name, pts in harvested_by_iso.items():
        existing = cur_frontiers[iso_name]
        by_key: Dict[Tuple[int, int, int, int], Tuple[pathlib.Path, str]] = {}
        for a, ad, g, gd, p, lbl in pts:
            by_key.setdefault((a, ad, g, gd), (p, lbl))
        merged = existing | set(by_key.keys())
        nd = sorted(k1 for k1 in merged if not any(dominates(k2, k1) for k2 in merged))
        new_nd = [k for k in nd if k not in existing]
        if not new_nd:
            print(f"  [{iso_name}] No new non-dominated points beyond Stage 1 frontier.")
            continue
        spec_p = BENCH / f"{iso_name}.json"
        slug, desc = iso_meta[iso_name]
        idir = new_dir / iso_name
        idir.mkdir(parents=True, exist_ok=True)
        for k in new_nd:
            a, ad, g, gd = k
            src_p, lbl = by_key[k]
            slp_dst = idir / f"{iso_name}_a{a}_ad{ad}_g{g}_gd{gd}.slp"
            slp_dst.write_text(src_p.read_text(encoding="utf-8"), encoding="utf-8")

            r_ver = subprocess.run(
                [
                    sys.executable, str(VER_PY),
                    "--mode", "sbox", "--spec", str(spec_p), "--circuit", str(slp_dst),
                    "--claimed-and", str(a), "--claimed-gates", str(g), "--claimed-depth", str(gd),
                ],
                capture_output=True, text=True, check=True,
            )
            vres = json.loads(r_ver.stdout)
            assert vres["status"] == "PASS" and vres["counts"]["NOT"] == 0 and vres["mult_depth"] == ad
            n_xx = vres["counts"]["XOR"] + vres["counts"]["XNOR"]
            n_xnor = vres["counts"]["XNOR"]
            ncff_name = f"{slug}-a{a}-ad{ad}-g{g}-gd{gd}-xx{n_xx}-{n_xnor}"
            circ_dst = idir / f"{ncff_name}.circ.txt"
            TR.slp_to_ncff_sbox(slp_dst, circ_dst, ncff_name, desc)

            entry = {
                "iso_name": iso_name, "source_flagship": lbl,
                "A": a, "AD": ad, "G": g, "GD": gd,
                "XOR": vres["counts"]["XOR"], "XNOR": n_xnor, "NOT": 0,
                "slp": str(slp_dst), "circ_txt": str(circ_dst),
                "slp_sha256": vres["circuit_sha256"],
            }
            if iso_name == "camellia_s1":
                rots = {}
                for rname in ("camellia_s2", "camellia_s3", "camellia_s4"):
                    rslp = idir / f"{rname}_a{a}_ad{ad}_g{g}_gd{gd}.slp"
                    TR.make_camellia_rotation(slp_dst, rslp, rname)
                    rspec = ROOT / "github_repo" / "specs" / f"{rname}.json"
                    rv = subprocess.run(
                        [
                            sys.executable, str(VER_PY),
                            "--mode", "sbox", "--spec", str(rspec), "--circuit", str(rslp),
                            "--claimed-and", str(a), "--claimed-gates", str(g), "--claimed-depth", str(gd),
                        ],
                        capture_output=True, text=True, check=True,
                    )
                    rvj = json.loads(rv.stdout)
                    assert rvj["status"] == "PASS" and rvj["counts"]["NOT"] == 0
                    rots[rname] = {"slp": str(rslp), "sha256": rvj["circuit_sha256"]}
                entry["camellia_rotations"] = rots
                bf_checks_cam.append(circ_dst)
            elif iso_name == "sm4_sbox":
                bf_checks_sm4.append(circ_dst)
            verified_improvements.append(entry)
            print(f"  [NEW PHASE-2 PARETO PASS] {iso_name} {a}/{ad}/{g}/{gd} (#NOT=0) from {lbl}", flush=True)

    # Batch BoolFlux verify in WSL2 if any new SM4 or Camellia S1 improvements!
    wsl_bf = "/mnt/c/SCIENCE/crypto_circuit_record/joe_collab/xor-circuit-research/search/nonlinear/boolflux/cli.py"
    bf_logs = []
    if bf_checks_sm4:
        r = subprocess.run(
            ["wsl", "-d", "Ubuntu-24.04", "--", "python3", wsl_bf, "verify", *[win_to_wsl(p) for p in bf_checks_sm4], "--target", "sm4", "--model", "nist"],
            capture_output=True, text=True, check=True,
        )
        for line in r.stdout.splitlines():
            if line.strip():
                assert line.strip().startswith("ok")
                bf_logs.append(line.strip())
                print("  [BOOLFLUX SM4 PASS]", line.strip(), flush=True)
    if bf_checks_cam:
        r = subprocess.run(
            ["wsl", "-d", "Ubuntu-24.04", "--", "python3", wsl_bf, "verify", *[win_to_wsl(p) for p in bf_checks_cam], "--target", "camellia_s1", "--model", "nist"],
            capture_output=True, text=True, check=True,
        )
        for line in r.stdout.splitlines():
            if line.strip():
                assert line.strip().startswith("ok")
                bf_logs.append(line.strip())
                print("  [BOOLFLUX CAMELLIA PASS]", line.strip(), flush=True)

    out_summary = {
        "elapsed_seconds": round(time.perf_counter() - t0, 1),
        "flagship_runs": run_summary,
        "new_verified_improvements": verified_improvements,
        "boolflux_logs": bf_logs,
    }
    (OUT_DIR / "deep_polish_summary.json").write_text(json.dumps(out_summary, indent=2), encoding="utf-8")
    print(f"\n=== STEP 4 COMPLETE in {time.perf_counter()-t0:.1f}s | new improvements: {len(verified_improvements)} ===", flush=True)


if __name__ == "__main__":
    main()
