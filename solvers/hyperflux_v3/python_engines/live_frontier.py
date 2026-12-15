"""Live Read-Only Frontier Aggregator (Linear + S-Box).

Computes exact Pareto frontiers combining:
  - Joe-b-20 HEAD (joe_collab/v3_pingpong_goal/xor-circuit-research-v9/circuits/)
  - Other agent's live moving frontier (joe_collab/v3_pingpong_goal/live_frontier/frontier_state.json)
  - Our Dec-14 S-box baseline (sbox_2026-12-14.csv)
  - Our own newly verified records in algo_breakthrough_lab/records/
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from circuit_core import LAB_ROOT, ROOT, V3_FRONTIER, V9_REPO

CALIB_LINEAR = [
    ("khazad", 5),
    ("fox-mu8", 5),
    ("grostl", 5),
    ("bkl16-8x8-gf256", 4),
    ("kuznyechik-l-step", 7),
    ("aes-mc-invmc-combined", 6),
    ("aes-mc-invmc-combined", 15),
]


def parse_linear_filename(name: str) -> Optional[Tuple[int, int]]:
    m = re.search(r"-xor(\d+)-depth(\d+)\.circ\.txt$", name)
    if m:
        return int(m.group(1)), int(m.group(2))
    m2 = re.search(r"-xor(\d+)-d(\d+)\.(?:circ\.txt|slp)$", name)
    if m2:
        return int(m2.group(1)), int(m2.group(2))
    return None


def parse_sbox_filename(name: str) -> Optional[Tuple[int, int, int, int]]:
    m = re.search(r"-a(\d+)-ad(\d+)-g(\d+)-gd(\d+)", name)
    if m:
        return int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))
    return None


def pareto_2d(points: List[dict]) -> List[dict]:
    """Keep strictly non-dominated (gates, depth) points."""
    by_d: Dict[int, dict] = {}
    for p in points:
        d = p["depth"]
        if d not in by_d or p["gates"] < by_d[d]["gates"]:
            by_d[d] = p
    out: List[dict] = []
    best_g = 10**9
    for d in sorted(by_d):
        if by_d[d]["gates"] < best_g:
            best_g = by_d[d]["gates"]
            out.append(by_d[d])
    return out


def pareto_4d_sbox(points: List[dict]) -> List[dict]:
    """Keep strictly non-dominated (A, AD, G, GD) points."""
    uniq: Dict[Tuple[int, int, int, int], dict] = {}
    for p in points:
        k = (p["A"], p["AD"], p["G"], p["GD"])
        if k not in uniq:
            uniq[k] = p
    items = list(uniq.values())
    out: List[dict] = []
    for p in items:
        dom = False
        for q in items:
            if q is p:
                continue
            if (
                q["A"] <= p["A"]
                and q["AD"] <= p["AD"]
                and q["G"] <= p["G"]
                and q["GD"] <= p["GD"]
                and (q["A"], q["AD"], q["G"], q["GD"]) != (p["A"], p["AD"], p["G"], p["GD"])
            ):
                dom = True
                break
        if not dom:
            out.append(p)
    out.sort(key=lambda x: (x["A"], x["AD"], x["G"], x["GD"]))
    return out


def collect_linear_frontier() -> Dict[str, List[dict]]:
    raw: Dict[str, List[dict]] = {}
    # 1. Joe HEAD circuits
    croot = V9_REPO / "circuits"
    if croot.is_dir():
        for mdir in sorted(croot.iterdir()):
            if not mdir.is_dir():
                continue
            mname = mdir.name
            if not (mdir / f"{mname}.mat.txt").is_file():
                continue
            for fp in mdir.glob("*.circ.txt"):
                parsed = parse_linear_filename(fp.name)
                if parsed:
                    g, d = parsed
                    raw.setdefault(mname, []).append(
                        {"gates": g, "depth": d, "source": "joe_head", "path": str(fp)}
                    )

    # 2. Other agent's live moving frontier (READ-ONLY!)
    fstate = V3_FRONTIER / "frontier_state.json"
    if fstate.is_file():
        try:
            data = json.loads(fstate.read_text(encoding="utf-8"))
            for mname, dmap in data.items():
                if not isinstance(dmap, dict):
                    continue
                for _, entry in dmap.items():
                    if isinstance(entry, dict) and "gates" in entry and "depth" in entry:
                        raw.setdefault(mname, []).append(
                            {
                                "gates": int(entry["gates"]),
                                "depth": int(entry["depth"]),
                                "source": f"v3_agent:{entry.get('source', '')}",
                                "path": entry.get("slp") or entry.get("json") or "",
                            }
                        )
        except Exception as exc:
            print(f"[WARN] Could not parse live v3 frontier_state.json: {exc}")

    # 3. Also scan v3_agent discoveries.jsonl in case newer than frontier_state.json
    disc = V3_FRONTIER / "discoveries.jsonl"
    if disc.is_file():
        try:
            for ln in disc.read_text(encoding="utf-8").splitlines():
                if not ln.strip():
                    continue
                obj = json.loads(ln)
                mname = obj["map"]
                raw.setdefault(mname, []).append(
                    {
                        "gates": int(obj["gates"]),
                        "depth": int(obj["depth"]),
                        "source": f"v3_disc:{obj.get('provenance', '')}",
                        "path": "",
                    }
                )
        except Exception:
            pass

    return {m: pareto_2d(pts) for m, pts in sorted(raw.items())}


def collect_sbox_frontier() -> Dict[str, List[dict]]:
    raw: Dict[str, List[dict]] = {}
    # 1. Joe HEAD aes-sbox / aes-invsbox
    for sname in ("aes-sbox", "aes-invsbox"):
        sdir = V9_REPO / "circuits" / sname
        if sdir.is_dir():
            for fp in sdir.glob("*.circ.txt"):
                parsed = parse_sbox_filename(fp.name)
                if parsed:
                    a, ad, g, gd = parsed
                    raw.setdefault(sname, []).append(
                        {"A": a, "AD": ad, "G": g, "GD": gd, "source": "joe_head", "path": str(fp)}
                    )

    # 2. Our Dec-14 sbox CSV
    scsv = ROOT / "sbox_2026-12-14.csv"
    if scsv.is_file():
        with scsv.open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                fn = row["function"].strip()
                raw.setdefault(fn, []).append(
                    {
                        "A": int(row["AND"]),
                        "AD": int(row["AD"]),
                        "G": int(row["gates"]),
                        "GD": int(row["depth"]),
                        "source": "ours_dec14",
                        "path": "",
                    }
                )
    return {fn: pareto_4d_sbox(pts) for fn, pts in sorted(raw.items())}


def best_at_cap(frontier_pts: List[dict], cap: int) -> Optional[dict]:
    cands = [p for p in frontier_pts if p["depth"] <= cap]
    if not cands:
        return None
    return min(cands, key=lambda p: (p["gates"], p["depth"]))


def main() -> None:
    lin = collect_linear_frontier()
    sbx = collect_sbox_frontier()
    out_dir = LAB_ROOT / "frontier"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "live_linear_snapshot.json").write_text(json.dumps(lin, indent=2), encoding="utf-8")
    (out_dir / "live_sbox_snapshot.json").write_text(json.dumps(sbx, indent=2), encoding="utf-8")

    print("=== LIVE LINEAR CALIBRATION FRONTIER ===")
    for m, cap in CALIB_LINEAR:
        pts = lin.get(m, [])
        b = best_at_cap(pts, cap)
        glob = min(pts, key=lambda p: (p["gates"], p["depth"])) if pts else None
        b_str = f"{b['gates']}@{b['depth']} ({b['source']})" if b else "NONE"
        g_str = f"{glob['gates']}@{glob['depth']}" if glob else "NONE"
        print(f"  {m:26s} cap={cap:2d} -> best={b_str:42s} | global={g_str}")

    print("\n=== ADDITIONAL KEY LINEAR FRONTIERS (64x64 + 128x128 + AES) ===")
    for m in [
        "whirlpool-maelstrom",
        "klsw17-m-8x8-gf256-inv",
        "jpst17-8x8-gf256-inv",
        "ls16-8x8-gf256",
        "ss17-8x8-gf256",
        "skop15-8x8-gf256-inv",
        "aes-mixcolumns",
        "aes-invmixcolumns",
        "aria",
    ]:
        pts = lin.get(m, [])
        summary = ", ".join(f"{p['gates']}@{p['depth']}" for p in pts[:8])
        print(f"  {m:26s}: {summary}")

    print("\n=== LIVE S-BOX FRONTIER SUMMARY ===")
    for fn, pts in sbx.items():
        min_g = min(pts, key=lambda p: (p["G"], p["GD"], p["A"]))
        min_a = min(pts, key=lambda p: (p["A"], p["G"], p["GD"]))
        ad3 = [p for p in pts if p["AD"] <= 3]
        ad3_s = f"{min(ad3, key=lambda p: p['G'])['A']}/3/{min(ad3, key=lambda p: p['G'])['G']}/{min(ad3, key=lambda p: p['G'])['GD']}" if ad3 else "-"
        print(
            f"  {fn:14s}: {len(pts):2d} Pareto | minG={min_g['A']}/{min_g['AD']}/{min_g['G']}/{min_g['GD']} "
            f"| minA={min_a['A']}/{min_a['AD']}/{min_a['G']}/{min_a['GD']} | bestAD3={ad3_s}"
        )


if __name__ == "__main__":
    main()
