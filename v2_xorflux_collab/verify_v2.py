#!/usr/bin/env python3
"""One-command zero-dependency verifier for ALL v2.0.0 artifacts in v2_xorflux_collab/:
  1. Verifies every SHA-256 digest in v2_xorflux_collab/SHA256SUMS.txt
  2. Independently verifies all 28 linear .slp circuits (2 MixColumns + 9 d=4..5 + 17 d=4..18)
  3. Independently verifies all 85 S-box .slp circuits (256/256 truth table, #NOT = 0)
"""
from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

V2 = Path(__file__).resolve().parent
REPO = V2.parent
sys.path.insert(0, str(REPO))
import verify_circuit_independent as ver


def parse_clean_matrix(mat_path: Path):
    rows = []
    for line in mat_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        bits = s.replace(" ", "")
        if set(bits) <= {"0", "1"} and len(bits) in (32, 64):
            rows.append([int(c) for c in bits])
    assert len(rows) in (32, 64), f"Unexpected matrix row count in {mat_path}: {len(rows)}"
    return rows


def main() -> int:
    # 1. Verify SHA-256 sums
    sha_p = V2 / "SHA256SUMS.txt"
    lines = [l for l in sha_p.read_text(encoding="utf-8").splitlines() if l.strip()]
    for line in lines:
        expected, rel = line.split("  ", 1)
        actual = hashlib.sha256((V2 / rel).read_bytes()).hexdigest()
        if actual != expected:
            print(f"[SHA256 FAIL] {rel}: expected {expected}, got {actual}", file=sys.stderr)
            return 1
    print(f"[SHA256 PASS] Verified {len(lines)}/{len(lines)} v2.0.0 artifact digests cleanly.")

    # 2. Verify all 28 linear SLPs
    lin_slps = (
        sorted((V2 / "mixcolumns_90d4").glob("*.slp"))
        + sorted((V2 / "xorflux_lowdepth").rglob("*.slp"))
        + sorted((V2 / "pareto_middepth_d4_d18").rglob("*.slp"))
    )
    lin_ok = 0
    for slp in lin_slps:
        mats = list(slp.parent.glob("*.mat.txt"))
        assert len(mats) == 1, f"Expected 1 matrix in {slp.parent}, found {mats}"
        mat = parse_clean_matrix(mats[0])
        m = re.search(r"-xor(\d+)-d(\d+)\.slp$", slp.name)
        if m:
            cg, cd = int(m.group(1)), int(m.group(2))
        else:
            cg, cd = 90, 4
        res = ver.verify_linear_gx_slp(slp.read_text(encoding="utf-8"), mat, claimed_gates=cg, claimed_depth=cd)
        assert res["status"] == "PASS" and res["gates"] == cg and res["output_depth"] == cd
        lin_ok += 1
    print(f"[LINEAR PASS] Verified {lin_ok}/{len(lin_slps)} linear circuits (exact matrix, gates, depth).")

    # 3. Verify all 85 S-box SLPs (256/256 truth table, #NOT = 0)
    sbox_slps = (
        sorted((V2 / "sm4_for_boolflux").glob("*.slp"))
        + sorted((V2 / "iso_sboxes_28and_bfe51b5").rglob("*.slp"))
        + sorted((V2 / "sbox_deep_polish").rglob("*.slp"))
    )
    spec_map = [
        ("sm4", "sm4_sbox.json"),
        ("clefia", "clefia_s1.json"),
        ("aria_s2_inv", "aria_s2_inv.json"),
        ("aria_s2", "aria_s2.json"),
        ("camellia_s1", "camellia_s1.json"),
        ("camellia_s2", "camellia_s2.json"),
        ("camellia_s3", "camellia_s3.json"),
        ("camellia_s4", "camellia_s4.json"),
    ]
    tbl_cache = {}
    sb_ok = 0
    for slp in sbox_slps:
        lo = slp.name.lower()
        spec_fn = next(v for k, v in spec_map if k in lo)
        if spec_fn not in tbl_cache:
            tbl_cache[spec_fn] = ver.parse_sbox_file(REPO / "specs" / spec_fn)
        m = re.search(r"a(\d+)[_-]ad(\d+)[_-]g(\d+)[_-]gd(\d+)", lo)
        kwargs = {}
        if m:
            kwargs = {
                "claimed_and": int(m.group(1)),
                "claimed_gates": int(m.group(3)),
                "claimed_depth": int(m.group(4)),
            }
        res = ver.verify_sbox_circuit(slp.read_text(encoding="utf-8"), tbl_cache[spec_fn], bit_order="msb0", **kwargs)
        assert res["status"] == "PASS" and res["counts"]["NOT"] == 0
        sb_ok += 1
    print(f"[SBOX PASS]   Verified {sb_ok}/{len(sbox_slps)} ISO/IEC S-box circuits 256/256 PASS (#NOT=0).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
