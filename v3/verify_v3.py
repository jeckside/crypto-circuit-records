#!/usr/bin/env python3
"""Standalone verifier for v3/ circuits, checksums, and Lean 4 certificates.

Checks (using Python 3 standard library only):
  1. SHA-256 checksums in SHA256SUMS.txt
  2. All 141 linear GF(2) circuits in linear/ against their .mat.txt
     (exact matrix equivalence, gate count, depth, zero dead gates)
  3. All 205 8-bit S-box circuits in sbox/ against their .fn.json
     (exhaustive 256-input equivalence, {AND, XOR, XNOR} with #NOT = 0,
     zero dead gates, exact A/AD/G/GD counts)
  4. Static audit of all 141 Lean 4 certificates in lean_certs/
     (decide +kernel present; no sorry or native_decide)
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
    bits = nums[3:3 + r * c]
    assert len(bits) == r * c
    rows = []
    for i in range(r):
        mask = 0
        for j in range(c):
            if bits[i * c + j]:
                mask |= (1 << j)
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
                inputs = expand_tokens(ln[len("Inputs:"):].strip().split())
            elif ln.startswith("Outputs:"):
                outputs = expand_tokens(ln[len("Outputs:"):].strip().split())
        else:
            toks = ln.split()
            assert len(toks) == 4, f"Malformed gate in {p}: {ln}"
            gates.append((toks[0], toks[1], toks[2], toks[3]))
    return inputs, outputs, gates


def verify_linear_circuit(circ_p: pathlib.Path, mat_p: pathlib.Path) -> tuple[int, int]:
    n_in, m_out, rows = parse_mat_txt(mat_p)
    inputs, outputs, gates = parse_ncff(circ_p)
    assert len(inputs) == n_in and len(outputs) == m_out

    val = {name: (1 << i) for i, name in enumerate(inputs)}
    dep = {name: 0 for name in inputs}
    parents: dict[str, tuple[str, str]] = {}
    for op, z, a, b in gates:
        assert op == "XOR" and z not in val and a in val and b in val and a != b
        val[z] = val[a] ^ val[b]
        dep[z] = max(dep[a], dep[b]) + 1
        parents[z] = (a, b)

    for i, oname in enumerate(outputs):
        assert oname in val and val[oname] == rows[i], f"{circ_p.name}: row {i} mismatch"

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
    assert dead == 0, f"{circ_p.name}: {dead} dead gates"

    g_cnt = len(gates)
    depth = max(dep[o] for o in outputs)
    mm = re.search(r"-xor(\d+)-depth(\d+)\.circ\.txt$", circ_p.name)
    assert mm and (g_cnt, depth) == (int(mm.group(1)), int(mm.group(2)))
    return g_cnt, depth


def verify_sbox_circuit(circ_p: pathlib.Path, fn_p: pathlib.Path) -> tuple[int, int, int, int]:
    tbl = json.loads(fn_p.read_text(encoding="utf-8"))["table"]
    assert len(tbl) == 256
    inputs, outputs, gates = parse_ncff(circ_p)
    assert len(inputs) == 8 and len(outputs) == 8

    full_mask = (1 << 256) - 1
    in_tt = [0] * 8
    out_tt = [0] * 8
    for x in range(256):
        y = tbl[x]
        for b in range(8):
            if (x >> (7 - b)) & 1:
                in_tt[b] |= (1 << x)
            if (y >> (7 - b)) & 1:
                out_tt[b] |= (1 << x)

    val = {inputs[i]: in_tt[i] for i in range(8)}
    gd = {inputs[i]: 0 for i in range(8)}
    ad = {inputs[i]: 0 for i in range(8)}
    parents: dict[str, tuple[str, str]] = {}
    n_and = 0
    for op, z, a, b in gates:
        assert op in ("AND", "XOR", "XNOR") and z not in val and a in val and b in val and a != b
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
        assert oname in val and val[oname] == out_tt[i], f"{circ_p.name}: output y{i} mismatch"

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
    assert dead == 0, f"{circ_p.name}: {dead} dead gates"

    metrics = (n_and, max(ad[o] for o in outputs), len(gates), max(gd[o] for o in outputs))
    mm = re.search(r"-a(\d+)-ad(\d+)-g(\d+)-gd(\d+)-", circ_p.name)
    assert mm and metrics == tuple(int(x) for x in mm.groups())
    return metrics


def main() -> int:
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
    print(f"ok  checksums: {checked}/{checked}")

    lin_ok = 0
    for circ_p in sorted((HERE / "linear").rglob("*.circ.txt")):
        verify_linear_circuit(circ_p, circ_p.parent / f"{circ_p.parent.name}.mat.txt")
        lin_ok += 1
    print(f"ok  linear:    {lin_ok}/{lin_ok} (exact matrix match, 0 dead gates)")

    sb_ok = 0
    for circ_p in sorted((HERE / "sbox").rglob("*.circ.txt")):
        verify_sbox_circuit(circ_p, circ_p.parent / f"{circ_p.parent.name}.fn.json")
        sb_ok += 1
    print(f"ok  sbox:      {sb_ok}/{sb_ok} (256/256 match, #NOT=0, 0 dead gates)")

    lean_ok = 0
    for lp in sorted((HERE / "lean_certs").rglob("*.lean")):
        src = lp.read_text(encoding="utf-8")
        assert "decide +kernel" in src and "sorry" not in src and "native_decide" not in src
        lean_ok += 1
    assert lean_ok == lin_ok
    print(f"ok  lean4:     {lean_ok}/{lean_ok} (decide +kernel, 0 sorry)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
