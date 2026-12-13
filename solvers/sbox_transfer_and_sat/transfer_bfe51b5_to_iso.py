#!/usr/bin/env python3
"""Step 2B: Transfer all 4 bfe51b5 28-AND forward AES S-box cores (especially the 2 newly screened
AD=5 cores 127@21 and 135@17) via our 2,040-automorphism tower-field transfer + #NOT=0 linear optimizer
+ 24-thread Rust sbox --squeeze/--pull + 16-worker CaDiCaL SAT-LNS across 5 ISO/IEC S-boxes:
  SM4, CLEFIA S1, ARIA S2, ARIA S2^-1, Camellia S1 (plus 0-gate rotations S2, S3, S4).

All outputs are strictly isolated in C:\\SCIENCE\\crypto_circuit_record\\joe_collab\\sbox_28and_audit\\.
"""
from __future__ import annotations

import datetime
import json
import pathlib
import re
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

JOE_COLLAB = ROOT / "joe_collab"
OUT_ROOT = JOE_COLLAB / "sbox_28and_audit"
CIRC_DIR = OUT_ROOT / "bfe51b5_circ"
SLP_CORES_DIR = OUT_ROOT / "cores_slp"
TRANSFERS_DIR = OUT_ROOT / "transfers"
NEW_PARETO_DIR = OUT_ROOT / "new_pareto"
for d in (SLP_CORES_DIR, TRANSFERS_DIR, NEW_PARETO_DIR):
    d.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(SCRIPTS))
import convert_sbox_seeds as CONV  # noqa: E402
import run_iso_sbox_world_records as ISO  # noqa: E402
import rust_sbox_conjugate_breakthrough as R  # noqa: E402
import sat_lns_sbox as S  # noqa: E402
import sbox_zone_optimizer as Z  # noqa: E402
import verify_circuit_independent as VER  # noqa: E402

CORES = [
    # (tag, circ_filename, cap_ad, is_new, ntop, td_bd_pairs, sq_secs, pull_secs, sat_secs)
    ("bfe_a28_ad5_g127_gd21", "aes-sbox-a28-ad5-g127-gd21-xx99-59.circ.txt",  5, True,  12, [(999, 999), (5, 5)], 35, 20, 15),
    ("bfe_a28_ad5_g135_gd17", "aes-sbox-a28-ad5-g135-gd17-xx107-52.circ.txt", 5, True,  12, [(999, 999), (5, 5)], 35, 20, 15),
    ("bfe_a28_ad4_g129_gd25", "aes-sbox-a28-ad4-g129-gd25-xx101-47.circ.txt", 4, False,  8, [(999, 999), (5, 5)], 20, 15,  0),
    ("bfe_a28_ad4_g131_gd21", "aes-sbox-a28-ad4-g131-gd21-xx103-42.circ.txt", 4, False,  8, [(999, 999), (5, 5)], 20, 15,  0),
]

ISO_TARGETS = [
    ("sm4_sbox",    "sm4-sbox",    "SM4 S-Box (ISO/IEC 18033-3, GB/T 32907-2016, RFC 8998)"),
    ("clefia_s1",   "clefia-s1",   "CLEFIA S1 S-Box (ISO/IEC 29192-2, RFC 6114)"),
    ("aria_s2",     "aria-s2",     "ARIA S2 / SB2 S-Box (ISO/IEC 18033-3, RFC 5794)"),
    ("aria_s2_inv", "aria-s2-inv", "ARIA S2^-1 / SB4 S-Box (ISO/IEC 18033-3, RFC 5794)"),
    ("camellia_s1", "camellia-s1", "Camellia S1 S-Box (ISO/IEC 18033-3, RFC 3713)"),
]


def slp_to_ncff_sbox(slp_path: pathlib.Path, out_path: pathlib.Path, circ_name: str, desc: str) -> dict:
    """Convert canonical .slp S-box circuit (x0..x7 -> y0..y7, #NOT=0) to NIST %NCFF-0.1-2026 .circ.txt."""
    gates, outs = S.load_sbox_slp(str(slp_path))
    n_in = 8
    total = n_in + len(gates)
    # Compute gate depth and AND depth for each wire
    gd = [0] * total
    ad = [0] * total
    for gi, (op, a, b) in enumerate(gates):
        op_s = S.OP_STR[op] if isinstance(op, int) else op
        wi = n_in + gi
        gd[wi] = 1 + max(gd[a], gd[b])
        ad[wi] = max(ad[a], ad[b]) + (1 if op_s == "AND" else 0)

    max_gd = max(gd[o] for o in outs)
    max_ad = max(ad[o] for o in outs)
    # Check if any output is shared or is an input (for 8-bit bijective S-boxes all 8 outputs are distinct gate outputs)
    wire_to_y = {}
    for yi, ow in enumerate(outs):
        assert ow >= n_in and ow not in wire_to_y, f"Unexpected output wire {ow} in {slp_path}"
        wire_to_y[ow] = f"y{yi}"

    # Group gates by gate level 1..max_gd (keeping relative topo order within each level)
    by_lvl: Dict[int, List[int]] = {lvl: [] for lvl in range(1, max_gd + 1)}
    for gi in range(len(gates)):
        by_lvl[gd[n_in + gi]].append(gi)

    wname = {i: f"x{i}" for i in range(n_in)}
    a_cnt = 0
    t_cnt = 0
    op_counts = {"AND": 0, "XOR": 0, "XNOR": 0, "NOT": 0}
    and_by_lvl: Dict[int, int] = {}
    lvl_lines: Dict[int, List[str]] = {}

    for lvl in range(1, max_gd + 1):
        lines_l = []
        for gi in by_lvl[lvl]:
            op, a, b = gates[gi]
            op_s = S.OP_STR[op] if isinstance(op, int) else op
            wi = n_in + gi
            op_counts[op_s] += 1
            if op_s == "AND":
                and_by_lvl[ad[wi]] = and_by_lvl.get(ad[wi], 0) + 1
            if wi in wire_to_y:
                dst = wire_to_y[wi]
            elif op_s == "AND":
                a_cnt += 1
                dst = f"a{a_cnt}"
            else:
                t_cnt += 1
                dst = f"t{t_cnt}"
            wname[wi] = dst
            lines_l.append(f"{op_s} {dst} {wname[a]} {wname[b]}")
        lvl_lines[lvl] = lines_l

    assert op_counts["NOT"] == 0, f"Non-zero NOT count in {slp_path}"
    n_g = len(gates)
    n_a = op_counts["AND"]
    n_xor = op_counts["XOR"]
    n_xnor = op_counts["XNOR"]
    n_xx = n_xor + n_xnor
    n_int = a_cnt + t_cnt
    n_vars = 8 + 8 + n_int
    per_gd = " ".join(str(len(lvl_lines[l])) for l in range(1, max_gd + 1))
    per_ad = " ".join(str(and_by_lvl.get(l, 0)) for l in range(1, max_ad + 1))
    now_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    internal_parts = []
    if a_cnt > 0:
        internal_parts.append(f"a1:a{a_cnt}")
    if t_cnt > 0:
        internal_parts.append(f"t1:t{t_cnt}")

    lines = [
        "%NCFF-0.1-2026 (NIST Circuit File Format)",
        "",
        "## File source",
        f"  % Timestamp (UTC): {now_utc}",
        "  % Not a NIST-issued circuit",
        "  % Tower-field 2,040-automorphism transfer + zero-NOT optimization",
        "",
        "## Index of circuits (circuitName numOutputs numInputs)",
        f"  % {circ_name} 8 8",
        "",
        "## Circuit",
        f"begin circuit {circ_name}",
        "",
        f"  % Description: {desc}",
        "  % Bit order: msb/msb (x0 is MSB of input byte, y0 is MSB of output byte)",
        "  % Circuit-name syntax: <basename>-aA-adAD-gG-gdGD-xxX-Y",
        f"  % Tally of variables ({n_vars}): 8 inputs; 8 outputs; {n_int} intermediates",
        f"  % Tally of gates ({n_g}): {n_a} AND; {n_xor} XOR; {n_xnor} XNOR",
        f"  % Gate depth {max_gd}; AND depth {max_ad}",
        f"  % Gates per gate level: {per_gd}",
        f"  % AND gates per AND level: {per_ad}",
        "",
        "Inputs: x0:x7",
        "Outputs: y0:y7",
        f"Internal: {' '.join(internal_parts)}",
        "GateSyntax: GateName Output Inputs",
        "",
        "begin SLP",
    ]
    for lvl in range(1, max_gd + 1):
        lines.append(f"%%%%%%%%%%%%%%%%%%%%%%%% Gate level {lvl}")
        lines.extend(lvl_lines[lvl])
    lines.append("end SLP")
    lines.append("end circuit")
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")
    return {
        "A": n_a, "AD": max_ad, "G": n_g, "GD": max_gd,
        "XOR": n_xor, "XNOR": n_xnor, "XX": n_xx, "NOT": 0,
    }


def make_camellia_rotation(s1_slp: pathlib.Path, out_slp: pathlib.Path, which: str) -> None:
    """Derive Camellia S2, S3, S4 from S1 at 0 extra gates via exact RFC 3713 1-bit wire rotations:
      S2(x) = ROL1(S1(x))     -> y_i' = y_{(i+1) % 8}  (in msb0: bit 0 is MSB, ROL1 shifts left by 1)
      S3(x) = ROR1(S1(x))     -> y_i' = y_{(i-1) % 8}
      S4(x) = S1(ROL1(x))     -> x_i' = x_{(i+1) % 8}
    """
    txt = s1_slp.read_text(encoding="utf-8")
    lines = txt.splitlines()
    out_lines = [f"# Derived {which} from {s1_slp.name} (0 extra gates)"]
    if which in ("camellia_s2", "camellia_s3"):
        shift = 1 if which == "camellia_s2" else -1
        y_src = {}
        body = []
        for raw in lines:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("y"):
                lhs, rhs = [p.strip() for p in s.split("=", 1)]
                y_src[int(lhs[1:])] = rhs
            else:
                body.append(s)
        out_lines.extend(body)
        for i in range(8):
            out_lines.append(f"y{i} = {y_src[(i + shift) % 8]}")
    elif which == "camellia_s4":
        # S4(x) = S1(ROL1(x)): input bit j of S1 receives bit (j+1)%8 of x!
        def repl_x(m):
            j = int(m.group(1))
            return f"x{(j + 1) % 8}"
        for raw in lines:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            out_lines.append(re.sub(r"\bx([0-7])\b", repl_x, s))
    else:
        raise ValueError(which)
    out_slp.write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def optimize_seed(
    spec_p: pathlib.Path, in_tt, out_tt, raw_p: pathlib.Path, out_prefix: pathlib.Path,
    cap_a: int, cap_ad: int, raw_g: int, raw_gd: int,
    sq_secs: int, pull_secs: int, sat_secs: int,
) -> List[Tuple[int, int, int, int, pathlib.Path]]:
    harvested: List[Tuple[int, int, int, int, pathlib.Path]] = []
    sq_p = pathlib.Path(str(out_prefix) + "_sq.slp")
    subprocess.run([
        str(RUST_BIN), "sbox", str(spec_p), str(sq_p),
        "--seed", str(raw_p), "--seconds", str(sq_secs), "--threads", "24",
        "--cap-a", str(cap_a), "--cap-ad", str(cap_ad), "--cap-g", str(raw_g),
        "--cap-gd", str(raw_gd), "--target-gd", str(raw_gd),
        "--kmax", "9", "--squeeze",
    ], capture_output=True, text=True)

    cand_files = [raw_p]
    if sq_p.exists():
        cand_files.append(sq_p)
    cand_files.extend(sorted(out_prefix.parent.glob(f"{out_prefix.name}_sq_a*.slp")))

    best_p = raw_p
    best_key = (raw_g, raw_gd)
    for cf in cand_files:
        cg, co = S.load_sbox_slp(str(cf))
        ok, fa, fad, fgn, fgd, *_ = S.eval_sbox(cg, co, in_tt, out_tt)
        if ok and fa <= cap_a and fad <= cap_ad:
            harvested.append((fa, fad, fgn, fgd, cf))
            if (fgn, fgd) < best_key:
                best_key = (fgn, fgd)
                best_p = cf

    if sat_secs > 0:
        sat_p = pathlib.Path(str(out_prefix) + "_sat.slp")
        subprocess.run([
            str(VENV_PY), str(SAT_SBOX), str(spec_p), str(best_p), str(sat_p),
            "--seconds", str(sat_secs), "--rounds", "2", "--workers", "16",
            "--cap-a", str(cap_a), "--cap-ad", str(cap_ad), "--cap-gd", str(best_key[1]),
            "--solver", "cadical195", "--conflicts", "40000",
        ], capture_output=True, text=True)
        if sat_p.exists():
            sg, so = S.load_sbox_slp(str(sat_p))
            oks, sa, sad, sgn, sgd, *_ = S.eval_sbox(sg, so, in_tt, out_tt)
            if oks and sa <= cap_a and sad <= cap_ad:
                harvested.append((sa, sad, sgn, sgd, sat_p))
                if (sgn, sgd) < best_key:
                    best_key = (sgn, sgd)
                    best_p = sat_p

    if pull_secs > 0:
        pull_p = pathlib.Path(str(out_prefix) + "_pull.slp")
        tgt_gd = max(14, best_key[1] - 5)
        subprocess.run([
            str(RUST_BIN), "sbox", str(spec_p), str(pull_p),
            "--seed", str(best_p), "--seconds", str(pull_secs), "--threads", "24",
            "--cap-a", str(cap_a), "--cap-ad", str(cap_ad), "--cap-g", str(best_key[0] + 8),
            "--cap-gd", str(best_key[1]), "--target-gd", str(tgt_gd),
            "--kmax", "9", "--pull",
        ], capture_output=True, text=True)
        for pf in [pull_p] + sorted(out_prefix.parent.glob(f"{out_prefix.name}_pull_a*.slp")):
            if not pf.exists():
                continue
            pg, po = S.load_sbox_slp(str(pf))
            okp, pa, pad, pgn, pgd, *_ = S.eval_sbox(pg, po, in_tt, out_tt)
            if okp and pa <= cap_a and pad <= cap_ad:
                harvested.append((pa, pad, pgn, pgd, pf))

    return harvested


def dominates(k1, k2):
    """True if k1 weakly dominates k2 and differs from k2."""
    return k1 != k2 and all(a <= b for a, b in zip(k1, k2))


def main():
    t0 = time.perf_counter()
    aes_tbl = VER.parse_sbox_file(BENCH / "aes_sbox.json")
    equivs = json.loads((BENCH / "iso_sbox_equivalences.json").read_text(encoding="utf-8"))
    existing_pareto = json.loads(PARETO_JSON.read_text(encoding="utf-8"))

    # 1. Convert and independently verify all 4 bfe51b5 AES cores
    print("=== STAGE 1: CONVERT & VERIFY 4 bfe51b5 28-AND AES CORES ===", flush=True)
    decomps = {}
    core_meta = {}
    for tag, fname, cap_ad, is_new, *_ in CORES:
        src_p = CIRC_DIR / fname
        slp_txt = CONV.convert_ncff_sbox(src_p)
        slp_p = SLP_CORES_DIR / f"{tag}.slp"
        slp_p.write_text(slp_txt, encoding="utf-8")
        res = VER.verify_sbox_circuit(slp_txt, aes_tbl, bit_order="msb0")
        assert res["counts"]["NOT"] == 0 and res["nonlinear_gates"] == 28 and res["mult_depth"] == cap_ad
        g0, o0 = S.load_sbox_slp(str(slp_p))
        decomps[tag] = Z.decompose_circuit(g0, o0)
        core_meta[tag] = {
            "source_file": fname,
            "is_new_unscreened": is_new,
            "A": res["nonlinear_gates"], "AD": res["mult_depth"],
            "G": res["total_gates"], "GD": res["output_depth"],
            "NOT": res["counts"]["NOT"],
        }
        print(
            f"  [PASS] {tag:24s} A={res['nonlinear_gates']} AD={res['mult_depth']} "
            f"G={res['total_gates']} GD={res['output_depth']} NOT=0 (new={is_new})",
            flush=True,
        )

    # 2. Run 2,040-automorphism transfer of ALL 4 cores across ALL 5 ISO S-boxes
    print("\n=== STAGE 2: 2,040-AUTOMORPHISM TOWER-FIELD TRANSFER ON 5 ISO/IEC S-BOXES ===", flush=True)
    summary_by_iso = {}

    for iso_name, iso_slug, iso_desc in ISO_TARGETS:
        t_iso = time.perf_counter()
        spec_p = BENCH / f"{iso_name}.json"
        in_tt, out_tt = S.load_sbox_spec(str(spec_p))
        eq = equivs[iso_name]
        conjs = ISO.build_all_2040_to_iso("sbox", eq)
        iso_work = TRANSFERS_DIR / iso_name
        iso_work.mkdir(parents=True, exist_ok=True)

        existing_pts = [(x["A"], x["AD"], x["G"], x["GD"]) for x in existing_pareto[iso_name]]
        existing_set = set(existing_pts)

        print(f"\n--- TARGET: {iso_name.upper()} (existing Pareto: {len(existing_pts)} pts; A=28: {[k for k in existing_pts if k[0]==28]}) ---", flush=True)

        iso_harvested: List[Tuple[int, int, int, int, pathlib.Path, str]] = []
        per_core_best = {}

        for tag, fname, cap_ad, is_new, ntop, td_bd_pairs, sq_secs, pull_secs, sat_secs in CORES:
            # Clean resume if this (iso, core) already completed!
            if (iso_work / f"{tag}_minG_sq.slp").exists():
                reloaded = []
                for pf in sorted(iso_work.glob(f"{tag}_*.slp")):
                    pg, po = S.load_sbox_slp(str(pf))
                    okp, pa, pad, pgn, pgd, *_ = S.eval_sbox(pg, po, in_tt, out_tt)
                    if okp and pa <= 28 and pad <= cap_ad:
                        reloaded.append((pa, pad, pgn, pgd, pf))
                        iso_harvested.append((pa, pad, pgn, pgd, pf, tag))
                if reloaded:
                    bg = min(reloaded, key=lambda x: (x[2], x[3]))
                    bdp = min(reloaded, key=lambda x: (x[3], x[2]))
                    per_core_best[tag] = {"min_g": list(bg[:4]), "min_gd": list(bdp[:4])}
                    print(f"  [{tag:22s} RESUMED] {len(reloaded)} files | minG={bg[:4]} minGD={bdp[:4]}", flush=True)
                continue

            dec = decomps[tag]
            scored = ISO.score_conjugates(dec, conjs)
            best_min_g = None
            best_min_gd = None

            for rank, (sc, ic) in enumerate(scored[:ntop]):
                a, k, Li, ci, Lo, co = conjs[ic]
                for td, bd in td_bd_pairs:
                    res = R.assemble_from_rust_zones(dec, Li, ci, Lo, co, td, bd, in_tt, out_tt, trials=1200, opt_secs=0)
                    if res is None:
                        continue
                    na, nad, ng, ngd, fg, fo = res
                    if na > 28 or nad > cap_ad:
                        continue
                    ctag = f"{tag}_a{a}_k{k}_td{td}_bd{bd}"
                    if best_min_g is None or (ng, ngd) < (best_min_g[0], best_min_g[1]):
                        best_min_g = (ng, ngd, na, nad, fg, fo, ctag, Li, ci, Lo, co, td, bd)
                    if best_min_gd is None or (ngd, ng) < (best_min_gd[0], best_min_gd[1]):
                        best_min_gd = (ngd, ng, na, nad, fg, fo, ctag, Li, ci, Lo, co, td, bd)

            if best_min_g is None:
                print(f"  [{tag}] no valid raw transfer", flush=True)
                continue

            # Polish winning min-G linear zones before Rust squeeze
            ng, ngd, na, nad, fg, fo, ctag, Li, ci, Lo, co, td, bd = best_min_g
            res_p = R.assemble_from_rust_zones(dec, Li, ci, Lo, co, td, bd, in_tt, out_tt, trials=3000, opt_secs=4 if is_new else 2)
            if res_p is not None:
                pa, pad, pg, pgd, pfg, pfo = res_p
                if pa <= 28 and pad <= cap_ad and (pg, pgd) < (ng, ngd):
                    ng, ngd, na, nad, fg, fo = pg, pgd, pa, pad, pfg, pfo

            raw_g_p = iso_work / f"{tag}_minG_raw.slp"
            S.save_sbox_slp(str(raw_g_p), fg, fo, f"{iso_name} from {ctag} raw {na}/{nad}/{ng}/{ngd}")
            h1 = optimize_seed(spec_p, in_tt, out_tt, raw_g_p, iso_work / f"{tag}_minG", 28, cap_ad, ng, ngd, sq_secs, pull_secs, sat_secs)
            for tup in h1:
                iso_harvested.append((*tup, tag))
            b1 = min(h1, key=lambda x: (x[2], x[3]))
            print(f"  [{tag:22s} minG ] RAW={na}/{nad}/{ng}/{ngd} -> BEST={b1[0]}/{b1[1]}/{b1[2]}/{b1[3]} (via {ctag})", flush=True)

            # Also optimize min-GD seed if strictly shallower than min-G best GD!
            d_gd, d_g, d_a, d_ad, d_fg, d_fo, d_tag, d_Li, d_ci, d_Lo, d_co, d_td, d_bd = best_min_gd
            h2 = []
            if d_gd < b1[3]:
                res_dp = R.assemble_from_rust_zones(dec, d_Li, d_ci, d_Lo, d_co, d_td, d_bd, in_tt, out_tt, trials=3000, opt_secs=3 if is_new else 2)
                if res_dp is not None:
                    pa, pad, pg, pgd, pfg, pfo = res_dp
                    if pa <= 28 and pad <= cap_ad and (pgd, pg) < (d_gd, d_g):
                        d_gd, d_g, d_a, d_ad, d_fg, d_fo = pgd, pg, pa, pad, pfg, pfo
                raw_d_p = iso_work / f"{tag}_minGD_raw.slp"
                S.save_sbox_slp(str(raw_d_p), d_fg, d_fo, f"{iso_name} from {d_tag} raw {d_a}/{d_ad}/{d_g}/{d_gd}")
                h2 = optimize_seed(
                    spec_p, in_tt, out_tt, raw_d_p, iso_work / f"{tag}_minGD",
                    28, cap_ad, d_g, d_gd, sq_secs if is_new else 20, pull_secs if is_new else 10, sat_secs if is_new else 0,
                )
                for tup in h2:
                    iso_harvested.append((*tup, tag))
                b2 = min(h2, key=lambda x: (x[3], x[2]))
                print(f"  [{tag:22s} minGD] RAW={d_a}/{d_ad}/{d_g}/{d_gd} -> BEST={b2[0]}/{b2[1]}/{b2[2]}/{b2[3]} (via {d_tag})", flush=True)

            all_core_pts = h1 + h2
            per_core_best[tag] = {
                "min_g": list(min(all_core_pts, key=lambda x: (x[2], x[3]))[:4]),
                "min_gd": list(min(all_core_pts, key=lambda x: (x[3], x[2]))[:4]),
            }

        # Filter strictly non-dominated NEW points relative to merged (existing + harvested)
        by_key: Dict[Tuple[int, int, int, int], Tuple[pathlib.Path, str]] = {}
        for a, ad, g, gd, p, src_tag in iso_harvested:
            by_key.setdefault((a, ad, g, gd), (p, src_tag))

        all_keys = list(existing_set | set(by_key.keys()))
        nd_keys = []
        for k1 in all_keys:
            if not any(dominates(k2, k1) for k2 in all_keys):
                nd_keys.append(k1)
        nd_keys.sort()

        new_nd = [k for k in nd_keys if k not in existing_set]
        dominated_old = [k for k in existing_pts if k not in nd_keys]

        iso_new_dir = NEW_PARETO_DIR / iso_name
        iso_new_dir.mkdir(parents=True, exist_ok=True)
        verified_new = []

        print(f"  => {iso_name.upper()} NEW PARETO POINTS: {len(new_nd)} (dominated {len(dominated_old)} old pts) in {time.perf_counter()-t_iso:.1f}s", flush=True)
        for k in new_nd:
            a, ad, g, gd = k
            src_p, src_tag = by_key[k]
            slp_dst = iso_new_dir / f"{iso_name}_a{a}_ad{ad}_g{g}_gd{gd}.slp"
            slp_dst.write_text(src_p.read_text(encoding="utf-8"), encoding="utf-8")

            # Independent 256/256 verification via verify_circuit_independent.py!
            r_ver = subprocess.run(
                [
                    sys.executable, str(VER_PY),
                    "--mode", "sbox",
                    "--spec", str(spec_p),
                    "--circuit", str(slp_dst),
                    "--claimed-and", str(a),
                    "--claimed-gates", str(g),
                    "--claimed-depth", str(gd),
                ],
                capture_output=True, text=True, check=True,
            )
            vres = json.loads(r_ver.stdout)
            assert vres["status"] == "PASS" and vres["counts"]["NOT"] == 0 and vres["mult_depth"] == ad

            n_xx = vres["counts"]["XOR"] + vres["counts"]["XNOR"]
            n_xnor = vres["counts"]["XNOR"]
            ncff_name = f"{iso_slug}-a{a}-ad{ad}-g{g}-gd{gd}-xx{n_xx}-{n_xnor}"
            circ_dst = iso_new_dir / f"{ncff_name}.circ.txt"
            slp_to_ncff_sbox(slp_dst, circ_dst, ncff_name, iso_desc)

            item = {
                "A": a, "AD": ad, "G": g, "GD": gd,
                "XOR": vres["counts"]["XOR"], "XNOR": n_xnor, "NOT": 0,
                "source_core": src_tag,
                "slp": str(slp_dst),
                "circ_txt": str(circ_dst),
                "slp_sha256": vres["circuit_sha256"],
            }

            # If camellia_s1, also derive and verify S2, S3, S4 at 0 extra gates!
            if iso_name == "camellia_s1":
                rot_verified = {}
                for rname in ("camellia_s2", "camellia_s3", "camellia_s4"):
                    rslp = iso_new_dir / f"{rname}_a{a}_ad{ad}_g{g}_gd{gd}.slp"
                    make_camellia_rotation(slp_dst, rslp, rname)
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
                    assert rvj["status"] == "PASS" and rvj["counts"]["NOT"] == 0 and rvj["mult_depth"] == ad
                    rot_verified[rname] = {"slp": str(rslp), "sha256": rvj["circuit_sha256"], "status": "PASS"}
                item["camellia_rotations"] = rot_verified

            verified_new.append(item)
            print(f"    [NEW PARETO PASS] {iso_name} A={a} AD={ad} G={g} GD={gd} (#NOT=0) via {src_tag}", flush=True)

        summary_by_iso[iso_name] = {
            "existing_a28_pareto": [list(k) for k in sorted(existing_pts) if k[0] == 28],
            "per_core_best": per_core_best,
            "new_non_dominated_points": verified_new,
            "old_points_dominated": [list(k) for k in sorted(dominated_old)],
            "updated_a28_pareto": [list(k) for k in nd_keys if k[0] == 28],
        }

    full_out = {
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "cores": core_meta,
        "iso_results": summary_by_iso,
    }
    (OUT_ROOT / "bfe51b5_transfer_summary.json").write_text(json.dumps(full_out, indent=2), encoding="utf-8")
    print(f"\n=== ALL 4 bfe51b5 CORES x 5 ISO S-BOXES COMPLETE in {time.perf_counter()-t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
