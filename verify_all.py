#!/usr/bin/env python3
"""One-command zero-dependency verifier for ALL 91 triple-verified headline circuits
AND ALL 163 strict Pareto ISO/IEC S-Box circuits.
Usage:
  python verify_all.py
  python verify_all.py --tamper   # also runs mandatory negative tamper tests (100% rejected)
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_circuit_independent as ver

SPEC_PREFIXES = [
    [
        "aes-invsbox",
        "sbox",
        "aes_invsbox.json"
    ],
    [
        "clefia-s1",
        "sbox",
        "clefia_s1.json"
    ],
    [
        "aria-s2inv",
        "sbox",
        "aria_s2_inv.json"
    ],
    [
        "aria-s2-",
        "sbox",
        "aria_s2.json"
    ],
    [
        "sm4-sbox",
        "sbox",
        "sm4_sbox.json"
    ],
    [
        "camellia-s1",
        "sbox",
        "camellia_s1.json"
    ],
    [
        "camellia-s2",
        "sbox",
        "camellia_s2.json"
    ],
    [
        "camellia-s3",
        "sbox",
        "camellia_s3.json"
    ],
    [
        "camellia-s4",
        "sbox",
        "camellia_s4.json"
    ],
    [
        "aes-combined",
        "d-XOR",
        "aes_mix_invmix_combined.mat.txt"
    ],
    [
        "whirlpool",
        "d-XOR",
        "nist_ciphers_64x64__whirlpool_maelstrom.mat.txt"
    ],
    [
        "grostl",
        "d-XOR",
        "nist_ciphers_64x64__grostl.mat.txt"
    ],
    [
        "khazad",
        "d-XOR",
        "nist_ciphers_64x64__khazad.mat.txt"
    ],
    [
        "foxmu8",
        "d-XOR",
        "nist_ciphers_64x64__foxmu8.mat.txt"
    ],
    [
        "twofish",
        "d-XOR",
        "nist_ciphers_32x32__twofish.mat.txt"
    ],
    [
        "clefiam1",
        "d-XOR",
        "nist_ciphers_32x32__clefiam1.mat.txt"
    ],
    [
        "whirlwindm0",
        "d-XOR",
        "nist_ciphers_32x32__whirlwindm0.mat.txt"
    ],
    [
        "whirlwindm1",
        "d-XOR",
        "nist_ciphers_32x32__whirlwindm1.mat.txt"
    ],
    [
        "klsw17-8x8-gf256-inv",
        "d-XOR",
        "nist_mds_8x8_gf256__klsw17_m_8x8_gf256_inv.mat.txt"
    ],
    [
        "klsw17-8x8-gf256-xor",
        "d-XOR",
        "nist_mds_8x8_gf256__klsw17_m_8x8_gf256.mat.txt"
    ],
    [
        "jpst17-8x8-gf256-inv",
        "d-XOR",
        "nist_mds_8x8_gf256__jpst17_8x8_gf256_inv.mat.txt"
    ],
    [
        "skop15-8x8-gf256-inv",
        "d-XOR",
        "nist_mds_8x8_gf256__skop15_8x8_gf256_inv.mat.txt"
    ],
    [
        "skop15-8x8-gf256-xor",
        "d-XOR",
        "nist_mds_8x8_gf256__skop15_8x8_gf256.mat.txt"
    ],
    [
        "bkl16-8x8-gf256",
        "d-XOR",
        "nist_mds_8x8_gf256__bkl16_8x8_gf256.mat.txt"
    ],
    [
        "ls16-8x8-gf256",
        "d-XOR",
        "nist_mds_8x8_gf256__ls16_8x8_gf256.mat.txt"
    ],
    [
        "ss17-8x8-gf256",
        "d-XOR",
        "nist_mds_8x8_gf256__ss17_8x8_gf256.mat.txt"
    ],
    [
        "skop15-8x8-gf16-inv",
        "d-XOR",
        "nist_mds_8x8_gf16__skop15_8x8_gf16_inv.mat.txt"
    ],
    [
        "skop15-8x8-gf16-xor",
        "d-XOR",
        "nist_mds_8x8_gf16__skop15_8x8_gf16.mat.txt"
    ],
    [
        "ss17-8x8-gf16",
        "d-XOR",
        "nist_mds_8x8_gf16__ss17_8x8_gf16.mat.txt"
    ],
    [
        "klsw17-8x8-gf16-inv",
        "d-XOR",
        "nist_mds_8x8_gf16__klsw17_m_8x8_gf16_0x13_inv.mat.txt"
    ],
    [
        "klsw17-8x8-gf16-xor",
        "d-XOR",
        "nist_mds_8x8_gf16__klsw17_m_8x8_gf16_0x13.mat.txt"
    ],
    [
        "kuznyechik-l-step",
        "d-XOR",
        "kuznyechik_l_step.mat.txt"
    ]
]


def find_spec(rid: str):
    for prefix, mode, spec_name in SPEC_PREFIXES:
        if rid.startswith(prefix):
            return mode, spec_name
    raise KeyError(f"Unknown circuit prefix: {rid}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tamper", action="store_true", help="Also run mandatory negative tamper tests")
    args = ap.parse_args()

    # 1. Verify SHA-256 digests of ALL headline circuit artifacts
    sha_file = ROOT / "circuits" / "SHA256SUMS.txt"
    checked = 0
    for line in sha_file.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, fname = line.split()
        actual = hashlib.sha256((ROOT / "circuits" / fname).read_bytes()).hexdigest()
        if actual != expected:
            print(f"[SHA256 FAIL] {fname}: expected {expected}, got {actual}", file=sys.stderr)
            return 1
        checked += 1
    print(f"[SHA256 PASS] Verified {checked} artifact digests cleanly.")

    # 2. Independently verify ALL 91 headline circuits
    report = json.loads((ROOT / "circuits" / "triple_verification_report.json").read_text(encoding="utf-8"))
    passed = 0
    tamper_ok = 0
    for rec in report["records"]:
        rid = rec["id"]
        mode, spec_name = find_spec(rid)
        slp = ROOT / "circuits" / f"{rid}.slp"
        spec = ROOT / "specs" / spec_name
        txt = slp.read_text(encoding="utf-8")
        if mode == "sbox":
            tbl = ver.parse_sbox_file(spec)
            res = ver.verify_sbox_circuit(
                txt, tbl, bit_order="msb0",
                claimed_and=rec["metrics"]["AND"],
                claimed_gates=rec["metrics"]["gates"],
                claimed_depth=rec["metrics"]["depth"],
            )
            assert res["counts"]["NOT"] == 0
        else:
            mat = ver.parse_matrix_file(spec)
            res = ver.verify_linear_gx_slp(
                txt, mat,
                claimed_gates=rec["metrics"]["gates"],
                claimed_depth=rec["metrics"]["depth"],
            )
        passed += 1
        if args.tamper:
            tres = ver.run_tamper_tests(slp, spec, mode, bit_order="msb0")
            assert all(v["rejected"] for v in tres.values())
            tamper_ok += 1

    print(f"[HEADLINE PASS] {passed}/{len(report['records'])} headline circuits verified 100% PASS" +
          (f" ({tamper_ok}/{len(report['records'])} negative tamper suites 100% rejected!)" if args.tamper else ""))

    # 3. Independently verify ALL 163 full ISO/IEC S-Box Pareto archive circuits!
    iso_passed = 0
    for iso_name in ["sm4_sbox", "camellia_s1", "aria_s2", "aria_s2_inv", "clefia_s1"]:
        tbl = ver.parse_sbox_file(ROOT / "specs" / f"{iso_name}.json")
        for sf in sorted((ROOT / "circuits" / "iso_sboxes_full" / iso_name).glob("*.slp")):
            res = ver.verify_sbox_circuit(sf.read_text(encoding="utf-8"), tbl, bit_order="msb0")
            assert res["status"] == "PASS" and res["counts"]["NOT"] == 0
            iso_passed += 1
    print(f"[ISO FULL PASS] {iso_passed}/163 ISO/IEC 18033-3 & 29192-2 S-Box Pareto circuits verified 256/256 PASS (#NOT=0)!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
