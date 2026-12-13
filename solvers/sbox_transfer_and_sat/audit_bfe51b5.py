#!/usr/bin/env python3
"""Exact audit of Joe's 4 new 28-AND forward AES S-box circuits from commit bfe51b5
against our 41-core screening in C:\\SCIENCE\\crypto_circuit_record\\data\\ and run_iso_sbox_superfactory.py.
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import subprocess

ROOT = pathlib.Path(r"C:\SCIENCE\crypto_circuit_record")
REPO = ROOT / "joe_collab" / "xor-circuit-research"
OUT_DIR = ROOT / "joe_collab" / "sbox_28and_audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CORES_CIRC_DIR = OUT_DIR / "bfe51b5_circ"
CORES_CIRC_DIR.mkdir(parents=True, exist_ok=True)

COMMIT = "bfe51b5faa0970526619da4cf7b236cdf8c95dca"
BFE_FILES = [
    "circuits/aes-sbox/aes-sbox-a28-ad4-g129-gd25-xx101-47.circ.txt",
    "circuits/aes-sbox/aes-sbox-a28-ad4-g131-gd21-xx103-42.circ.txt",
    "circuits/aes-sbox/aes-sbox-a28-ad5-g127-gd21-xx99-59.circ.txt",
    "circuits/aes-sbox/aes-sbox-a28-ad5-g135-gd17-xx107-52.circ.txt",
]


def norm_sha(b: bytes) -> str:
    return hashlib.sha256(b.replace(b"\r\n", b"\n")).hexdigest()


def main():
    # 1. Index all files in C:\SCIENCE\crypto_circuit_record\data\ by LF-normalized SHA-256
    data_dir = ROOT / "data"
    by_hash = {}
    for p in data_dir.rglob("*"):
        if p.is_file() and p.stat().st_size < 5_000_000:
            try:
                h = norm_sha(p.read_bytes())
                by_hash.setdefault(h, []).append(str(p.relative_to(ROOT)))
            except Exception:
                pass

    # 2. Extract exact 41 unique cores from run_iso_sbox_superfactory.py
    sf_text = (ROOT / "scripts" / "run_iso_sbox_superfactory.py").read_text(encoding="utf-8")
    # Parse tuples ("*.slp", "sbox"|"invsbox")
    screened_41 = sorted(set(re.findall(r'\("([^"]+\.slp)",\s*"(?:sbox|invsbox)"\)', sf_text)))
    assert len(screened_41) == 41, f"Expected 41 screened cores, found {len(screened_41)}"

    # 3. Scan headers in records/r2_iso_super/ to trace lineage of ISO Pareto circuits
    lineage_hits = {}
    super_dir = ROOT / "records" / "r2_iso_super"
    if super_dir.exists():
        for p in super_dir.rglob("*.slp"):
            first_line = p.read_text(encoding="utf-8", errors="replace").splitlines()[0]
            for tag in ("joe_sbox_a28_ad4_g129_gd25", "joe_sbox_a28_ad4_g131_gd21", "127_gd21", "135_gd17"):
                if tag in first_line:
                    lineage_hits.setdefault(tag, []).append(f"{p.relative_to(super_dir)} :: {first_line}")

    # 4. Extract each of the 4 bfe51b5 files via git show and check exact match
    report = {
        "commit": COMMIT,
        "total_screened_cores_in_superfactory": len(screened_41),
        "screened_41_cores": screened_41,
        "cores": [],
    }

    for rel in BFE_FILES:
        fname = pathlib.Path(rel).name
        raw = subprocess.check_output(["git", "-C", str(REPO), "show", f"{COMMIT}:{rel}"])
        dst = CORES_CIRC_DIR / fname
        dst.write_bytes(raw)
        h_raw = hashlib.sha256(raw).hexdigest()
        h_lf = norm_sha(raw)
        data_matches = by_hash.get(h_lf, [])

        # Check which screened_41 .slp corresponds to any data_matches
        matched_screened = []
        for dm in data_matches:
            stem = pathlib.Path(dm).name.replace(".circ.txt", ".slp")
            if stem in screened_41:
                matched_screened.append(stem)

        in_41 = len(matched_screened) > 0
        lineage = []
        for ms in matched_screened:
            tag = ms.replace(".slp", "")
            lineage.extend(lineage_hits.get(tag, []))

        entry = {
            "repo_path": rel,
            "filename": fname,
            "sha256_raw": h_raw,
            "sha256_lf": h_lf,
            "size_bytes": len(raw),
            "present_in_data_dir": data_matches,
            "included_in_41_screened_cores": in_41,
            "matched_41_core_names": matched_screened,
            "iso_super_lineage_hits": lineage[:20],
        }
        report["cores"].append(entry)
        status = f"YES ({matched_screened[0]})" if in_41 else "NO (NOT IN 41 CORES)"
        print(f"  {fname:48s} | sha256={h_lf[:12]} | in_41={status} | lineage_hits={len(lineage)}")

    out_p = OUT_DIR / "bfe51b5_audit.json"
    out_p.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nSaved audit report -> {out_p}")


if __name__ == "__main__":
    main()
