#!/usr/bin/env python3
"""
Zero-Trust Independent Verifier for Cryptographic Linear & S-Box Boolean Circuits.

Zero shared code with any Rust/Python solver. Pure Python arbitrary-precision integers.
Zero floating-point arithmetic anywhere.

Supported circuit models:
  - g-XOR   : General 2-input XOR Straight-Line Program (DAG over F_2)
  - d-XOR   : Depth-bounded g-XOR (identical semantics + strict depth bound verification)
  - s-XOR   : Strictly in-place sequential XOR program (r[i] ^= r[j], i != j, + output permutation)
  - sbox    : 2-input Boolean combinational circuit over {AND, XOR, XNOR, OR, NAND, NOR, NOT}
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


class VerificationError(Exception):
    pass


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_matrix_file(path: Path) -> List[List[int]]:
    text = path.read_text(encoding="utf-8").strip()
    if path.suffix.lower() == ".json":
        obj = json.loads(text)
        mat = obj["matrix"] if isinstance(obj, dict) else obj
        return [[int(v) for v in row] for row in mat]
    rows: List[List[int]] = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if " " in line or "," in line:
            toks = [t for t in re.split(r"[\s,]+", line) if t]
            if len(toks) == 2 and all(t.isdigit() for t in toks) and not rows:
                continue  # optional "rows cols" header
            rows.append([int(t) for t in toks])
        else:
            rows.append([int(c) for c in line])
    if not rows:
        raise VerificationError(f"Empty matrix file: {path}")
    ncols = len(rows[0])
    for r in rows:
        if len(r) != ncols or any(v not in (0, 1) for v in r):
            raise VerificationError(f"Malformed binary matrix in {path}")
    return rows


def parse_sbox_file(path: Path) -> List[int]:
    obj = json.loads(path.read_text(encoding="utf-8"))
    table = obj["table"] if isinstance(obj, dict) else obj
    table = [int(v) for v in table]
    if len(table) != 256 or any(not (0 <= v < 256) for v in table):
        raise VerificationError(f"Invalid 8-bit S-box table in {path}")
    return table


def verify_linear_gx_slp(
    circuit_text: str,
    spec_matrix: List[List[int]],
    claimed_gates: Optional[int] = None,
    claimed_depth: Optional[int] = None,
) -> Dict:
    """Verify a g-XOR / d-XOR straight-line program against an exact m x n binary matrix."""
    m = len(spec_matrix)
    n = len(spec_matrix[0])

    # Wire state: each wire holds an n-bit integer representing its linear combination of x0..x{n-1}.
    wires: Dict[str, int] = {}
    depths: Dict[str, int] = {}
    for i in range(n):
        wires[f"x{i}"] = 1 << i
        depths[f"x{i}"] = 0

    outputs: Dict[int, str] = {}
    gate_count = 0
    seen_lhs = set(wires.keys())

    gate_re = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([A-Za-z_][A-Za-z0-9_]*)\s*\^\s*([A-Za-z_][A-Za-z0-9_]*)$")
    out_re = re.compile(r"^y(\d+)\s*=\s*([A-Za-z_][A-Za-z0-9_]*)$")

    for lineno, raw in enumerate(circuit_text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if "^=" in line:
            raise VerificationError(f"Line {lineno}: in-place '^=' syntax not allowed in g-XOR/d-XOR mode")

        mo = out_re.match(line)
        if mo:
            idx = int(mo.group(1))
            src = mo.group(2)
            if not (0 <= idx < m):
                raise VerificationError(f"Line {lineno}: output index y{idx} out of range 0..{m-1}")
            if idx in outputs:
                raise VerificationError(f"Line {lineno}: duplicate output y{idx}")
            if src not in wires:
                raise VerificationError(f"Line {lineno}: output y{idx} references undefined wire '{src}'")
            outputs[idx] = src
            continue

        mg = gate_re.match(line)
        if mg:
            lhs, a, b = mg.group(1), mg.group(2), mg.group(3)
            if lhs in seen_lhs:
                raise VerificationError(f"Line {lineno}: wire '{lhs}' redefined (cycle or shadowing forbidden)")
            if a not in wires:
                raise VerificationError(f"Line {lineno}: undefined input wire '{a}' (forward ref or cycle)")
            if b not in wires:
                raise VerificationError(f"Line {lineno}: undefined input wire '{b}' (forward ref or cycle)")
            if a == b:
                raise VerificationError(f"Line {lineno}: degenerate self-XOR '{a} ^ {b}'")
            wires[lhs] = wires[a] ^ wires[b]
            depths[lhs] = max(depths[a], depths[b]) + 1
            seen_lhs.add(lhs)
            gate_count += 1
            continue

        raise VerificationError(f"Line {lineno}: unrecognized syntax: {line!r}")

    if len(outputs) != m:
        missing = sorted(set(range(m)) - set(outputs.keys()))
        raise VerificationError(f"Missing outputs: {missing[:10]} (total missing {len(missing)})")

    max_depth = 0
    mismatches = 0
    for row_idx in range(m):
        src = outputs[row_idx]
        actual_mask = wires[src]
        max_depth = max(max_depth, depths[src])
        expected_mask = 0
        for col_idx, bit in enumerate(spec_matrix[row_idx]):
            if bit:
                expected_mask |= (1 << col_idx)
        if actual_mask != expected_mask:
            mismatches += 1

    if mismatches > 0:
        raise VerificationError(f"Matrix mismatch on {mismatches}/{m} output rows")

    # Also check actual max depth across all defined gates vs outputs
    all_gate_depth = max(depths.values()) if depths else 0

    if claimed_gates is not None and gate_count > claimed_gates:
        raise VerificationError(f"Gate count {gate_count} exceeds claimed {claimed_gates}")
    if claimed_depth is not None and max_depth > claimed_depth:
        raise VerificationError(f"Circuit depth {max_depth} exceeds claimed {claimed_depth}")

    return {
        "model": "g-XOR",
        "rows": m,
        "cols": n,
        "gates": gate_count,
        "output_depth": max_depth,
        "all_wire_depth": all_gate_depth,
        "status": "PASS",
    }


def verify_linear_sx_slp(
    circuit_text: str,
    spec_matrix: List[List[int]],
    claimed_gates: Optional[int] = None,
    claimed_depth: Optional[int] = None,
) -> Dict:
    """Verify a strictly in-place s-XOR program (r[i] ^= r[j], i != j, + bijection y_k = r_{p[k]})."""
    m = len(spec_matrix)
    n = len(spec_matrix[0])
    if m != n:
        raise VerificationError(f"s-XOR requires square matrix, got {m}x{n}")

    regs = [1 << i for i in range(n)]
    reg_depths = [0] * n
    outputs: Dict[int, int] = {}
    gate_count = 0
    saw_output = False

    sx_re = re.compile(r"^x(\d+)\s*\^=\s*x(\d+)$")
    out_re = re.compile(r"^y(\d+)\s*=\s*x(\d+)$")

    for lineno, raw in enumerate(circuit_text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue

        mo = out_re.match(line)
        if mo:
            saw_output = True
            yi = int(mo.group(1))
            xi = int(mo.group(2))
            if not (0 <= yi < n) or not (0 <= xi < n):
                raise VerificationError(f"Line {lineno}: output permutation index out of range")
            if yi in outputs:
                raise VerificationError(f"Line {lineno}: duplicate output y{yi}")
            outputs[yi] = xi
            continue

        ms = sx_re.match(line)
        if ms:
            if saw_output:
                raise VerificationError(f"Line {lineno}: gate after output mapping forbidden in s-XOR")
            dst, src = int(ms.group(1)), int(ms.group(2))
            if not (0 <= dst < n) or not (0 <= src < n):
                raise VerificationError(f"Line {lineno}: register index out of range 0..{n-1}")
            if dst == src:
                raise VerificationError(f"Line {lineno}: self-XOR x{dst} ^= x{src} forbidden")
            regs[dst] ^= regs[src]
            reg_depths[dst] = max(reg_depths[dst], reg_depths[src]) + 1
            gate_count += 1
            continue

        raise VerificationError(f"Line {lineno}: invalid s-XOR syntax (strictly 'xI ^= xJ' or 'yI = xJ'): {line!r}")

    if len(outputs) != n:
        raise VerificationError(f"s-XOR requires exactly {n} outputs, got {len(outputs)}")
    if len(set(outputs.values())) != n:
        raise VerificationError("s-XOR output mapping MUST be a bijection (permutation of registers x0..x{n-1})")

    max_depth = 0
    mismatches = 0
    for row_idx in range(n):
        ri = outputs[row_idx]
        max_depth = max(max_depth, reg_depths[ri])
        expected_mask = 0
        for col_idx, bit in enumerate(spec_matrix[row_idx]):
            if bit:
                expected_mask |= (1 << col_idx)
        if regs[ri] != expected_mask:
            mismatches += 1

    if mismatches > 0:
        raise VerificationError(f"s-XOR matrix mismatch on {mismatches}/{n} rows")

    if claimed_gates is not None and gate_count > claimed_gates:
        raise VerificationError(f"s-XOR gate count {gate_count} exceeds claimed {claimed_gates}")
    if claimed_depth is not None and max_depth > claimed_depth:
        raise VerificationError(f"s-XOR depth {max_depth} exceeds claimed {claimed_depth}")

    return {
        "model": "s-XOR",
        "rows": n,
        "cols": n,
        "gates": gate_count,
        "output_depth": max_depth,
        "status": "PASS",
    }


def verify_sbox_circuit(
    circuit_text: str,
    sbox_table: List[int],
    bit_order: str = "msb0",
    claimed_and: Optional[int] = None,
    claimed_gates: Optional[int] = None,
    claimed_depth: Optional[int] = None,
) -> Dict:
    """
    Exhaustively verify an 8->8 Boolean S-box circuit over all 256 inputs using 256-bit truth tables.
    Supported 2-input gates: & (AND), ^ (XOR), # (XNOR), | (OR), ~& (NAND), ~| (NOR), and 1-input ~ (NOT).
    bit_order:
      - 'msb0': x0 is bit 7 (0x80), x7 is bit 0 (0x01) [NIST / Boyar-Peralta AES convention]
      - 'lsb0': x0 is bit 0 (0x01), x7 is bit 7 (0x80)
    """
    ALL256 = (1 << 256) - 1
    wires: Dict[str, int] = {}
    depths: Dict[str, int] = {}
    mdepths: Dict[str, int] = {}

    for i in range(8):
        bit_pos = (7 - i) if bit_order == "msb0" else i
        tt = 0
        for x in range(256):
            if (x >> bit_pos) & 1:
                tt |= (1 << x)
        wires[f"x{i}"] = tt
        depths[f"x{i}"] = 0
        mdepths[f"x{i}"] = 0

    seen_lhs = set(wires.keys())
    outputs: Dict[int, str] = {}
    counts = {"AND": 0, "XOR": 0, "XNOR": 0, "OR": 0, "NAND": 0, "NOR": 0, "NOT": 0}

    bin_re = re.compile(
        r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([A-Za-z_][A-Za-z0-9_]*)\s*(AND|XOR|XNOR|OR|NAND|NOR|\^|&|#|\|)\s*([A-Za-z_][A-Za-z0-9_]*)$"
    )
    not_re = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(?:NOT\s+|~)([A-Za-z_][A-Za-z0-9_]*)$")
    out_re = re.compile(r"^y(\d+)\s*=\s*([A-Za-z_][A-Za-z0-9_]*)$")

    op_map = {"&": "AND", "^": "XOR", "#": "XNOR", "|": "OR"}

    for lineno, raw in enumerate(circuit_text.splitlines(), 1):
        line = raw.split("# ", 1)[0].strip()
        if line.startswith("#") or not line:
            continue

        mo = out_re.match(line)
        if mo:
            idx = int(mo.group(1))
            src = mo.group(2)
            if not (0 <= idx < 8):
                raise VerificationError(f"Line {lineno}: output y{idx} out of range 0..7")
            if idx in outputs:
                raise VerificationError(f"Line {lineno}: duplicate output y{idx}")
            if src not in wires:
                raise VerificationError(f"Line {lineno}: undefined wire '{src}'")
            outputs[idx] = src
            continue

        mn = not_re.match(line)
        if mn:
            lhs, a = mn.group(1), mn.group(2)
            if lhs in seen_lhs:
                raise VerificationError(f"Line {lineno}: wire '{lhs}' redefined")
            if a not in wires:
                raise VerificationError(f"Line {lineno}: undefined wire '{a}'")
            wires[lhs] = ALL256 ^ wires[a]
            depths[lhs] = depths[a] + 1
            mdepths[lhs] = mdepths[a]
            seen_lhs.add(lhs)
            counts["NOT"] += 1
            continue

        mb = bin_re.match(line)
        if mb:
            lhs, a, op_raw, b = mb.group(1), mb.group(2), mb.group(3), mb.group(4)
            op = op_map.get(op_raw, op_raw)
            if lhs in seen_lhs:
                raise VerificationError(f"Line {lineno}: wire '{lhs}' redefined")
            if a not in wires or b not in wires:
                raise VerificationError(f"Line {lineno}: undefined input wire in '{line}'")
            va, vb = wires[a], wires[b]
            if op == "AND":
                val = va & vb
                md = max(mdepths[a], mdepths[b]) + 1
            elif op == "XOR":
                val = va ^ vb
                md = max(mdepths[a], mdepths[b])
            elif op == "XNOR":
                val = ALL256 ^ (va ^ vb)
                md = max(mdepths[a], mdepths[b])
            elif op == "OR":
                val = va | vb
                md = max(mdepths[a], mdepths[b]) + 1
            elif op == "NAND":
                val = ALL256 ^ (va & vb)
                md = max(mdepths[a], mdepths[b]) + 1
            elif op == "NOR":
                val = ALL256 ^ (va | vb)
                md = max(mdepths[a], mdepths[b]) + 1
            else:
                raise VerificationError(f"Line {lineno}: unsupported op {op}")
            wires[lhs] = val
            depths[lhs] = max(depths[a], depths[b]) + 1
            mdepths[lhs] = md
            seen_lhs.add(lhs)
            counts[op] += 1
            continue

        raise VerificationError(f"Line {lineno}: unrecognized S-box syntax: {line!r}")

    if len(outputs) != 8:
        raise VerificationError(f"Expected 8 outputs, got {len(outputs)}")

    # Check all 256 inputs exhaustively
    mismatches = 0
    for x in range(256):
        out_byte = 0
        for i in range(8):
            bit_val = (wires[outputs[i]] >> x) & 1
            bit_pos = (7 - i) if bit_order == "msb0" else i
            if bit_val:
                out_byte |= (1 << bit_pos)
        if out_byte != sbox_table[x]:
            mismatches += 1
    if mismatches > 0:
        raise VerificationError(f"S-box mismatch on {mismatches}/256 inputs (bit_order={bit_order})")

    total_gates = sum(counts.values())
    nonlinear_gates = counts["AND"] + counts["OR"] + counts["NAND"] + counts["NOR"]
    max_depth = max(depths[outputs[i]] for i in range(8))
    max_mdepth = max(mdepths[outputs[i]] for i in range(8))

    if claimed_and is not None and nonlinear_gates > claimed_and:
        raise VerificationError(f"Nonlinear gate count {nonlinear_gates} exceeds claimed {claimed_and}")
    if claimed_gates is not None and total_gates > claimed_gates:
        raise VerificationError(f"Total gate count {total_gates} exceeds claimed {claimed_gates}")
    if claimed_depth is not None and max_depth > claimed_depth:
        raise VerificationError(f"Depth {max_depth} exceeds claimed {claimed_depth}")

    return {
        "model": "sbox",
        "bit_order": bit_order,
        "counts": counts,
        "nonlinear_gates": nonlinear_gates,
        "total_gates": total_gates,
        "mult_depth": max_mdepth,
        "output_depth": max_depth,
        "status": "PASS",
    }


def run_tamper_tests(circuit_path: Path, spec_path: Path, mode: str, bit_order: str = "msb0") -> Dict:
    """Run mandatory negative tamper tests on an already-verified circuit."""
    text = circuit_path.read_text(encoding="utf-8")
    lines = text.splitlines()
    results = {}

    if mode in ("g-XOR", "d-XOR"):
        mat = parse_matrix_file(spec_path)
        base = verify_linear_gx_slp(text, mat)

        # Tamper 1: flip 1 input wire in first gate
        t1 = list(lines)
        for idx, l in enumerate(t1):
            s = l.split("#", 1)[0].strip()
            if "=" in s and "^" in s and not s.startswith("y"):
                lhs, rhs = s.split("=", 1)
                a, b = [x.strip() for x in rhs.split("^", 1)]
                alt = "x0" if a != "x0" and b != "x0" else ("x1" if a != "x1" and b != "x1" else "x2")
                t1[idx] = f"{lhs.strip()} = {alt} ^ {b}"
                break
        results["tamper_flip_wire"] = _expect_fail(lambda: verify_linear_gx_slp("\n".join(t1), mat))

        # Tamper 2: swap two outputs y0 and y1
        t2 = list(lines)
        y0_i = y1_i = None
        for idx, l in enumerate(t2):
            s = l.split("#", 1)[0].strip()
            if s.startswith("y0 =") or s.startswith("y0="):
                y0_i = idx
            elif s.startswith("y1 =") or s.startswith("y1="):
                y1_i = idx
        if y0_i is not None and y1_i is not None:
            r0 = t2[y0_i].split("=", 1)[1].strip()
            r1 = t2[y1_i].split("=", 1)[1].strip()
            t2[y0_i] = f"y0 = {r1}"
            t2[y1_i] = f"y1 = {r0}"
        results["tamper_swap_outputs"] = _expect_fail(lambda: verify_linear_gx_slp("\n".join(t2), mat))

        # Tamper 3: inject cycle (redefine x0 or forward ref)
        t3 = ["t_cyc = t_future ^ x0", "t_future = t_cyc ^ x1"] + lines
        results["tamper_cycle"] = _expect_fail(lambda: verify_linear_gx_slp("\n".join(t3), mat))

        # Tamper 4: claim gates - 1
        results["tamper_claimed_gates_minus_1"] = _expect_fail(
            lambda: verify_linear_gx_slp(text, mat, claimed_gates=base["gates"] - 1)
        )

        # Tamper 5: claim depth - 1
        results["tamper_claimed_depth_minus_1"] = _expect_fail(
            lambda: verify_linear_gx_slp(text, mat, claimed_depth=base["output_depth"] - 1)
        )

        # Tamper 6: feed g-XOR circuit into s-XOR verifier
        results["tamper_gx_as_sx"] = _expect_fail(lambda: verify_linear_sx_slp(text, mat))

    elif mode == "s-XOR":
        mat = parse_matrix_file(spec_path)
        base = verify_linear_sx_slp(text, mat)

        t1 = list(lines)
        for idx, l in enumerate(t1):
            s = l.split("#", 1)[0].strip()
            if "^=" in s:
                a, b = [x.strip() for x in s.split("^=", 1)]
                bi = int(b[1:])
                ai = int(a[1:])
                alt = (bi + 1) % len(mat)
                if alt == ai:
                    alt = (alt + 1) % len(mat)
                t1[idx] = f"{a} ^= x{alt}"
                break
        results["tamper_flip_wire"] = _expect_fail(lambda: verify_linear_sx_slp("\n".join(t1), mat))

        t2 = [l for l in lines if not l.split("#", 1)[0].strip().startswith("y0")]
        t2.append("y0 = x0" if "y0 = x1" in text else "y0 = x1")
        results["tamper_non_bijection_output"] = _expect_fail(lambda: verify_linear_sx_slp("\n".join(t2), mat))

        t3 = ["t0 = x0 ^ x1"] + lines
        results["tamper_extra_temp_wire"] = _expect_fail(lambda: verify_linear_sx_slp("\n".join(t3), mat))

        results["tamper_claimed_gates_minus_1"] = _expect_fail(
            lambda: verify_linear_sx_slp(text, mat, claimed_gates=base["gates"] - 1)
        )
        results["tamper_claimed_depth_minus_1"] = _expect_fail(
            lambda: verify_linear_sx_slp(text, mat, claimed_depth=base["output_depth"] - 1)
        )

    elif mode == "sbox":
        tbl = parse_sbox_file(spec_path)
        base = verify_sbox_circuit(text, tbl, bit_order=bit_order)

        t1 = list(lines)
        for idx, l in enumerate(t1):
            s = l.split("# ", 1)[0].strip()
            if not s or s.startswith("#") or s.startswith("y"):
                continue
            if " XOR " in s:
                t1[idx] = s.replace(" XOR ", " AND ", 1)
                break
            if " ^ " in s:
                t1[idx] = s.replace(" ^ ", " & ", 1)
                break
        results["tamper_gate_op"] = _expect_fail(lambda: verify_sbox_circuit("\n".join(t1), tbl, bit_order=bit_order))

        t2 = ["t_cyc = t_fwd XOR x0", "t_fwd = t_cyc XOR x1"] + lines
        results["tamper_cycle"] = _expect_fail(lambda: verify_sbox_circuit("\n".join(t2), tbl, bit_order=bit_order))

        results["tamper_claimed_gates_minus_1"] = _expect_fail(
            lambda: verify_sbox_circuit(text, tbl, bit_order=bit_order, claimed_gates=base["total_gates"] - 1)
        )
        results["tamper_claimed_depth_minus_1"] = _expect_fail(
            lambda: verify_sbox_circuit(text, tbl, bit_order=bit_order, claimed_depth=base["output_depth"] - 1)
        )
        results["tamper_claimed_and_minus_1"] = _expect_fail(
            lambda: verify_sbox_circuit(text, tbl, bit_order=bit_order, claimed_and=base["nonlinear_gates"] - 1)
        )

    if not all(v["rejected"] for v in results.values()):
        raise VerificationError(f"One or more tamper tests FAILED to reject: {results}")
    return results


def _expect_fail(fn) -> Dict:
    try:
        fn()
        return {"rejected": False, "error": "UNEXPECTED PASS"}
    except VerificationError as e:
        return {"rejected": True, "error": str(e)}


def main() -> int:
    ap = argparse.ArgumentParser(description="Zero-trust cryptographic circuit verifier")
    ap.add_argument("--mode", required=True, choices=["g-XOR", "d-XOR", "s-XOR", "sbox"])
    ap.add_argument("--circuit", required=True, type=Path)
    ap.add_argument("--spec", required=True, type=Path)
    ap.add_argument("--bit-order", default="msb0", choices=["msb0", "lsb0"])
    ap.add_argument("--claimed-gates", type=int, default=None)
    ap.add_argument("--claimed-depth", type=int, default=None)
    ap.add_argument("--claimed-and", type=int, default=None)
    ap.add_argument("--tamper-test", action="store_true")
    args = ap.parse_args()

    try:
        text = args.circuit.read_text(encoding="utf-8")
        if args.mode in ("g-XOR", "d-XOR"):
            mat = parse_matrix_file(args.spec)
            res = verify_linear_gx_slp(text, mat, args.claimed_gates, args.claimed_depth)
            res["model"] = args.mode
        elif args.mode == "s-XOR":
            mat = parse_matrix_file(args.spec)
            res = verify_linear_sx_slp(text, mat, args.claimed_gates, args.claimed_depth)
        else:
            tbl = parse_sbox_file(args.spec)
            res = verify_sbox_circuit(
                text, tbl, args.bit_order, args.claimed_and, args.claimed_gates, args.claimed_depth
            )

        res["circuit_sha256"] = sha256_file(args.circuit)
        res["spec_sha256"] = sha256_file(args.spec)

        if args.tamper_test:
            res["tamper_tests"] = run_tamper_tests(args.circuit, args.spec, args.mode, args.bit_order)

        print(json.dumps(res, indent=2))
        return 0
    except VerificationError as e:
        print(json.dumps({"status": "FAIL", "error": str(e)}, indent=2), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
