#!/usr/bin/env python3
"""Standalone zero-dependency verifier for v5/ circuits, SLPs, checksums, and Lean 4 proofs.

Checks (using Python 3 standard library only):
  1. SHA-256 checksums of all files listed in SHA256SUMS.txt
  2. All 52 linear GF(2) circuits in linear/ (.circ.txt) AND linear_slp/ (.slp)
     against their .mat.txt (exact matrix equivalence, gate count, depth, zero dead gates)
  3. All 178 8-bit S-box circuits in sbox/ (.circ.txt) AND sbox_slp/ (.slp)
     against their .fn.json (exhaustive 256/256 equivalence, {AND, XOR, XNOR} with #NOT = 0,
     zero dead gates, exact A/AD/G/GD counts)
  4. Static audit of all 304 Lean 4 formal kernel certificates:
       - 52 linear XorCert proofs in lean_xorcerts/
       - 178 V5 S-box BoolCert proofs in lean_boolcerts/
       - 74 bonus V3/V4 crown-jewel BoolCert proofs in bonus_v3v4_boolcerts/
     (decide +kernel present; zero sorry; zero native_decide)
  5. Static audit of the self-contained Lean 4 BoolCert library in lean_boolcert_lib/
     (zero sorry; zero native_decide; zero custom axioms)
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent


def expand_tokens(tokens: list[str]) -> list[str]:
    out = []
    for tok in tokens:
        m = re.fullmatch(r"([A-Za-z_]+)(\d+):([A-Za-z_]+)(\d+)", tok)
        if m and m.group(1) == m.group(3):
            pref, a, b = m.group(1), int(m.group(2)), int(m.group(4))
            step = 1 if b >= a else -1
            for i in range(a, b + step, step):
                out.append(f"{pref}{i}")
        else:
            out.append(tok)
    return out


def parse_mat_txt(p: pathlib.Path) -> tuple[int, int, list[int]]:
    words = []
    for ln in p.read_text(encoding="utf-8").splitlines():
        ln = re.split(r"[%#]", ln, maxsplit=1)[0].strip()
        if ln:
            words.extend(ln.split())
    nums = [int(w) for w in words]
    assert nums[0] == 1, f"Unsupported matrix header in {p}"
    r, c = nums[1], nums[2]
    bits = nums[3 : 3 + r * c]
    assert len(bits) == r * c
    rows = []
    for i in range(r):
        mask = 0
        for j in range(c):
            if bits[i * c + j]:
                mask |= 1 << j
        rows.append(mask)
    return c, r, rows


def parse_ncff(p: pathlib.Path) -> tuple[list[str], list[str], list[tuple[str, str, str, str]]]:
    inputs, outputs, gates = [], [], []
    in_slp = False
    for raw in p.read_text(encoding="utf-8").splitlines():
        ln = re.split(r"[%#]", raw, maxsplit=1)[0].strip()
        if not ln:
            continue
        if ln == "begin SLP":
            in_slp = True
            continue
        if ln == "end SLP":
            in_slp = False
            continue
        if not in_slp:
            if ln.startswith("Inputs:"):
                inputs = expand_tokens(ln[len("Inputs:") :].strip().split())
            elif ln.startswith("Outputs:"):
                outputs = expand_tokens(ln[len("Outputs:") :].strip().split())
        else:
            toks = ln.split()
            assert len(toks) == 4, f"Malformed gate in {p}: {ln}"
            gates.append((toks[0], toks[1], toks[2], toks[3]))
    return inputs, outputs, gates


def parse_slp(p: pathlib.Path, n_in: int, m_out: int, is_linear: bool):
    gates: list[tuple[str, str, str, str]] = []
    out_map: dict[int, str] = {}
    for raw in p.read_text(encoding="utf-8").splitlines():
        ln = raw.split("#", 1)[0].strip()
        if not ln:
            continue
        lhs, rhs = [x.strip() for x in ln.split("=", 1)]
        if is_linear and "^" in rhs:
            a, b = [x.strip() for x in rhs.split("^", 1)]
            gates.append(("XOR", lhs, a, b))
        elif not is_linear and any(f" {op} " in rhs for op in ("AND", "XOR", "XNOR")):
            toks = rhs.split()
            assert len(toks) == 3 and toks[1] in ("AND", "XOR", "XNOR"), f"Malformed SLP gate in {p}: {ln}"
            gates.append((toks[1], lhs, toks[0], toks[2]))
        else:
            m = re.fullmatch(r"y(\d+)", lhs)
            assert m, f"Unexpected assignment in {p}: {ln}"
            out_map[int(m.group(1))] = rhs
    inputs = [f"x{i}" for i in range(n_in)]
    outputs = [out_map[i] for i in range(m_out)]
    return inputs, outputs, gates


def _check_linear_graph(
    label: str,
    inputs: list[str],
    outputs: list[str],
    gates: list[tuple[str, str, str, str]],
    n_in: int,
    m_out: int,
    rows: list[int],
) -> tuple[int, int]:
    assert len(inputs) == n_in and len(outputs) == m_out
    val = {name: (1 << i) for i, name in enumerate(inputs)}
    dep = {name: 0 for name in inputs}
    parents: dict[str, tuple[str, str]] = {}
    for op, z, a, b in gates:
        assert op == "XOR" and z not in val and a in val and b in val and a != b, f"{label}: invalid gate"
        val[z] = val[a] ^ val[b]
        dep[z] = max(dep[a], dep[b]) + 1
        parents[z] = (a, b)
    for i, oname in enumerate(outputs):
        assert oname in val and val[oname] == rows[i], f"{label}: row {i} mismatch"
    live = set(outputs)
    stack = list(outputs)
    while stack:
        u = stack.pop()
        if u in parents:
            for v in parents[u]:
                if v not in live:
                    live.add(v)
                    stack.append(v)
    dead = sum(1 for _, z, _, _ in gates if z not in live)
    assert dead == 0, f"{label}: {dead} dead gates"
    return len(gates), max(dep[o] for o in outputs)


def verify_linear_pair(circ_p: pathlib.Path, slp_p: pathlib.Path, mat_p: pathlib.Path) -> tuple[int, int]:
    n_in, m_out, rows = parse_mat_txt(mat_p)
    mm = re.search(r"-xor(\d+)-depth(\d+)\.circ\.txt$", circ_p.name)
    assert mm, f"Bad linear filename: {circ_p.name}"
    exp = (int(mm.group(1)), int(mm.group(2)))

    ins, outs, gates = parse_ncff(circ_p)
    got_ncff = _check_linear_graph(circ_p.name, ins, outs, gates, n_in, m_out, rows)
    assert got_ncff == exp, f"{circ_p.name}: got {got_ncff} vs {exp}"

    assert slp_p.is_file(), f"Missing SLP mirror: {slp_p}"
    s_ins, s_outs, s_gates = parse_slp(slp_p, n_in, m_out, is_linear=True)
    got_slp = _check_linear_graph(slp_p.name, s_ins, s_outs, s_gates, n_in, m_out, rows)
    assert got_slp == exp, f"{slp_p.name}: got {got_slp} vs {exp}"
    return exp


def _check_sbox_graph(
    label: str,
    inputs: list[str],
    outputs: list[str],
    gates: list[tuple[str, str, str, str]],
    tbl: list[int],
) -> tuple[int, int, int, int]:
    assert len(inputs) == 8 and len(outputs) == 8
    full_mask = (1 << 256) - 1
    in_tt = [0] * 8
    out_tt = [0] * 8
    for x in range(256):
        y = tbl[x]
        for b in range(8):
            if (x >> (7 - b)) & 1:
                in_tt[b] |= 1 << x
            if (y >> (7 - b)) & 1:
                out_tt[b] |= 1 << x

    val = {inputs[i]: in_tt[i] for i in range(8)}
    gd = {inputs[i]: 0 for i in range(8)}
    ad = {inputs[i]: 0 for i in range(8)}
    parents: dict[str, tuple[str, str]] = {}
    n_and = 0
    for op, z, a, b in gates:
        assert op in ("AND", "XOR", "XNOR") and z not in val and a in val and b in val and a != b, f"{label}: invalid gate"
        if op == "AND":
            val[z] = val[a] & val[b]
            n_and += 1
            ad[z] = max(ad[a], ad[b]) + 1
        elif op == "XOR":
            val[z] = val[a] ^ val[b]
            ad[z] = max(ad[a], ad[b])
        else:
            val[z] = (val[a] ^ val[b]) ^ full_mask
            ad[z] = max(ad[a], ad[b])
        gd[z] = max(gd[a], gd[b]) + 1
        parents[z] = (a, b)

    for i, oname in enumerate(outputs):
        assert oname in val and val[oname] == out_tt[i], f"{label}: output y{i} mismatch"

    live = set(outputs)
    stack = list(outputs)
    while stack:
        u = stack.pop()
        if u in parents:
            for v in parents[u]:
                if v not in live:
                    live.add(v)
                    stack.append(v)
    dead = sum(1 for _, z, _, _ in gates if z not in live)
    assert dead == 0, f"{label}: {dead} dead gates"
    return (n_and, max(ad[o] for o in outputs), len(gates), max(gd[o] for o in outputs))


def verify_sbox_pair(circ_p: pathlib.Path, slp_p: pathlib.Path, fn_p: pathlib.Path) -> tuple[int, int, int, int]:
    tbl = json.loads(fn_p.read_text(encoding="utf-8"))["table"]
    assert len(tbl) == 256
    mm = re.search(r"-a(\d+)-ad(\d+)-g(\d+)-gd(\d+)-", circ_p.name)
    assert mm, f"Bad S-box filename: {circ_p.name}"
    exp = tuple(int(x) for x in mm.groups())

    ins, outs, gates = parse_ncff(circ_p)
    got_ncff = _check_sbox_graph(circ_p.name, ins, outs, gates, tbl)
    assert got_ncff == exp, f"{circ_p.name}: got {got_ncff} vs {exp}"

    assert slp_p.is_file(), f"Missing SLP mirror: {slp_p}"
    s_ins, s_outs, s_gates = parse_slp(slp_p, 8, 8, is_linear=False)
    got_slp = _check_sbox_graph(slp_p.name, s_ins, s_outs, s_gates, tbl)
    assert got_slp == exp, f"{slp_p.name}: got {got_slp} vs {exp}"
    return exp


def strip_lean_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    src = re.sub(r"--[^\n]*", "", src)
    return src


def audit_lean_cert(lp: pathlib.Path) -> None:
    code = strip_lean_comments(lp.read_text(encoding="utf-8"))
    assert "decide +kernel" in code, f"Missing decide +kernel in {lp}"
    assert not re.search(r"\b(sorry|native_decide)\b", code), f"Forbidden token in {lp}"


def main() -> int:
    # 1. SHA-256 verification
    sums_p = HERE / "SHA256SUMS.txt"
    checked = 0
    for ln in sums_p.read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if not ln:
            continue
        expected, rel = ln.split(None, 1)
        target = HERE / rel
        assert target.is_file(), f"Missing file: {rel}"
        assert hashlib.sha256(target.read_bytes()).hexdigest() == expected, f"Checksum mismatch: {rel}"
        checked += 1
    print(f"ok  checksums:        {checked}/{checked}")

    # 2. Linear circuits (.circ.txt + .slp)
    lin_ok = 0
    for circ_p in sorted((HERE / "linear").rglob("*.circ.txt")):
        rel = circ_p.relative_to(HERE / "linear")
        slp_p = HERE / "linear_slp" / rel.with_name(circ_p.name[: -len(".circ.txt")] + ".slp")
        verify_linear_pair(circ_p, slp_p, circ_p.parent / f"{circ_p.parent.name}.mat.txt")
        lin_ok += 1
    print(f"ok  linear (NCFF+SLP): {lin_ok}/{lin_ok} (exact matrix match, 0 dead gates)")

    # 3. S-box circuits (.circ.txt + .slp)
    sb_ok = 0
    for circ_p in sorted((HERE / "sbox").rglob("*.circ.txt")):
        rel = circ_p.relative_to(HERE / "sbox")
        slp_p = HERE / "sbox_slp" / rel.with_name(circ_p.name[: -len(".circ.txt")] + ".slp")
        verify_sbox_pair(circ_p, slp_p, circ_p.parent / f"{circ_p.parent.name}.fn.json")
        sb_ok += 1
    print(f"ok  sbox   (NCFF+SLP): {sb_ok}/{sb_ok} (256/256 match, #NOT=0, 0 dead gates)")

    # 4. Lean 4 XorCert + BoolCert + bonus V3/V4 BoolCert static audits
    xor_ok = 0
    for lp in sorted((HERE / "lean_xorcerts").rglob("*.lean")):
        audit_lean_cert(lp)
        xor_ok += 1
    assert xor_ok == lin_ok

    bool_ok = 0
    for lp in sorted((HERE / "lean_boolcerts").rglob("*.lean")):
        audit_lean_cert(lp)
        bool_ok += 1
    assert bool_ok == sb_ok

    bonus_ok = 0
    for lp in sorted((HERE / "bonus_v3v4_boolcerts").rglob("*.lean")):
        audit_lean_cert(lp)
        bonus_ok += 1

    # 5. Audit BoolCert library itself (0 sorry, 0 native_decide, 0 custom axiom)
    lib_ok = 0
    for lp in sorted((HERE / "lean_boolcert_lib").rglob("*.lean")):
        code = strip_lean_comments(lp.read_text(encoding="utf-8"))
        assert not re.search(r"\b(sorry|native_decide)\b", code) and not re.search(r"^\s*axiom\b", code, re.M), \
            f"Forbidden construct in BoolCert library: {lp}"
        lib_ok += 1

    print(f"ok  lean4 XorCert:    {xor_ok}/{xor_ok} (decide +kernel, 0 sorry)")
    print(f"ok  lean4 BoolCert:   {bool_ok}/{bool_ok} V5 + {bonus_ok}/{bonus_ok} bonus V3/V4 (decide +kernel, 0 sorry)")
    print(f"ok  BoolCert library: {lib_ok}/{lib_ok} modules (0 sorry, 0 native_decide, 0 axioms)")
    print(f"ALL V5 ZERO-TRUST CHECKS PASSED ({lin_ok + sb_ok} circuits, {xor_ok + bool_ok + bonus_ok} Lean 4 kernel proofs)!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
