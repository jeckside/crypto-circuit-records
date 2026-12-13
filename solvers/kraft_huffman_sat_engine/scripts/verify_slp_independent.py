#!/usr/bin/env python3
"""
Step 0.4: Maximally Simple, Zero-Dependency Pure-Python Independent Verifier
for Classical g-XOR / low-depth g-XOR and In-Place Zero-Ancilla Quantum CNOT (s-XOR) Circuits.

Checks:
  1. Strict fan-in = 2, acyclicity, zero uninitialized reads, zero self-XOR (a != b),
     exact mode compliance (gxor vs sxor).
  2. Exact evaluation on all m basis vectors over GF(2): M_eval == M_target
     (or M_eval == P * M_target ONLY when --allow-perm is set, printing exact bijection P).
  3. Exact classical DAG depth (depth) and standard quantum CNOT-depth (qdepth).
  4. --negative-test: deleting AND perturbing EVERY gate 0..G-1 must break equality (0 dead gates!).
  5. --random-tests N: evaluates the gate list directly on N random m-bit inputs.
  6. --std-vectors <cipher>: evaluates official test vectors (FIPS 197, RFC 7801, GB/T 32907, etc.).
  7. Exporters: --export-c, --export-verilog, --export-qasm3 (with OpenQASM 3.0 round-trip verification!).
"""
import argparse
import json
import random
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Matrix I/O (NIST / bare 0-1 format)
# ---------------------------------------------------------------------------
def load_matrix(path: Path) -> Tuple[int, int, List[int]]:
    """
    Returns (rows, cols, row_masks) where row_masks[i] has bit j set iff M[i][j] == 1.
    Supports NIST format (optional '1', 'rows cols', then 0/1 rows) or bare 0/1 rows.
    """
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
    idx = 0
    if lines[idx] == "1":
        idx += 1
    dims = lines[idx].split()
    if len(dims) == 2 and all(d.isdigit() for d in dims) and set(lines[idx]) - set("01 "):
        rows, cols = int(dims[0]), int(dims[1])
        idx += 1
    else:
        # bare rows or space-separated 0/1 rows
        first_bits = lines[idx].replace(" ", "")
        cols = len(first_bits)
        rows = len(lines) - idx

    row_masks = []
    for r in range(rows):
        s = lines[idx + r].replace(" ", "")
        if len(s) != cols or any(c not in "01" for c in s):
            raise ValueError(f"Invalid matrix row {r} in {path}: {s!r}")
        mask = 0
        for c, ch in enumerate(s):
            if ch == "1":
                mask |= (1 << c)
        row_masks.append(mask)
    return rows, cols, row_masks


def mat_vec_mul(row_masks: List[int], vec: int) -> int:
    out = 0
    for i, rm in enumerate(row_masks):
        if (rm & vec).bit_count() & 1:
            out |= (1 << i)
    return out


# ---------------------------------------------------------------------------
# Circuit Parsers (Canonical SLP, NIST .circ.txt, Yuan24 s-XOR, OpenQASM 3.0)
# ---------------------------------------------------------------------------
def parse_gxor_circuit(path: Path, n_inputs: int, n_outputs: int) -> Tuple[List[Tuple[int, int]], List[int], Dict[str, str]]:
    """
    Parses canonical g-XOR SLP or NIST .circ.txt format.
    Returns (gates, outputs, meta) where:
      - wire 0..n_inputs-1 are inputs x0..x{n-1}
      - wire n_inputs + k is gate k computing (a, b) with 0 <= a, b < n_inputs + k, a != b
      - outputs[i] is the wire index producing y_i (0 <= i < n_outputs)
    """
    text = path.read_text(encoding="utf-8", errors="replace")
    meta: Dict[str, str] = {}
    name_to_wire: Dict[str, int] = {}
    for i in range(n_inputs):
        name_to_wire[f"x{i}"] = i
        name_to_wire[f"x[{i}]"] = i
        name_to_wire[f"X{i}"] = i

    gates: List[Tuple[int, int]] = []
    outputs: List[Optional[int]] = [None] * n_outputs

    gate_re = re.compile(r"^([A-Za-z0-9_\[\]]+)\s*=\s*([A-Za-z0-9_\[\]]+)\s*(?:\^|\+|XOR)\s*([A-Za-z0-9_\[\]]+)$")
    ncff_re = re.compile(r"^XOR\s+([A-Za-z0-9_\[\]]+)\s+([A-Za-z0-9_\[\]]+)\s+([A-Za-z0-9_\[\]]+)$")
    assign_re = re.compile(r"^([A-Za-z0-9_\[\]]+)\s*=\s*([A-Za-z0-9_\[\]]+)$")
    out_idx_re = re.compile(r"^[yY]\[?(\d+)\]?$")

    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith("#") or ln.startswith("//") or ln.startswith("%"):
            if ":" in ln:
                k, v = ln.lstrip("#/% ").split(":", 1)
                meta[k.strip().lower()] = v.strip()
            continue
        # Strip inline comments
        for sep in ("#", "//", "%"):
            if sep in ln:
                ln = ln.split(sep, 1)[0].strip()
        if not ln:
            continue
        # Skip NIST/NCFF header lines
        if re.match(r"^\d+\s+\d+$", ln):
            continue
        if ln.lower().startswith(("inputs", "outputs", "input:", "output:", "internal:", "begin", "end", "circuit ", "basis", "gates", "slp", "name:", "description:")):
            continue
        ln = ln.rstrip(";").strip()

        # Check strict fan-in=2: disallow more than one '^' or '+', or XOR3/XOR4
        if re.match(r"^XOR[3-9]\b", ln, re.I) or (ln.count("^") + ln.count("+") > 1):
            raise ValueError(f"STRICT FAN-IN=2 VIOLATION in {path}: {raw_ln!r}")

        m = gate_re.match(ln) or ncff_re.match(ln)
        if m:
            lhs, op1, op2 = m.group(1), m.group(2), m.group(3)
            if op1 not in name_to_wire:
                raise ValueError(f"Uninitialized read of {op1!r} in {raw_ln!r}")
            if op2 not in name_to_wire:
                raise ValueError(f"Uninitialized read of {op2!r} in {raw_ln!r}")
            w1, w2 = name_to_wire[op1], name_to_wire[op2]
            if w1 == w2:
                raise ValueError(f"Self-XOR gate {op1} ^ {op2} in {raw_ln!r}")
            new_wire = n_inputs + len(gates)
            gates.append((w1, w2))
            if lhs in name_to_wire and not out_idx_re.match(lhs):
                raise ValueError(f"Redefinition of wire {lhs!r} in g-XOR mode: {raw_ln!r}")
            name_to_wire[lhs] = new_wire
            mo = out_idx_re.match(lhs)
            if mo:
                oi = int(mo.group(1))
                if 0 <= oi < n_outputs:
                    outputs[oi] = new_wire
            continue

        m2 = assign_re.match(ln)
        if m2:
            lhs, rhs = m2.group(1), m2.group(2)
            if rhs not in name_to_wire:
                raise ValueError(f"Uninitialized read of {rhs!r} in {raw_ln!r}")
            mo = out_idx_re.match(lhs)
            if mo:
                oi = int(mo.group(1))
                if 0 <= oi < n_outputs:
                    outputs[oi] = name_to_wire[rhs]
            else:
                name_to_wire[lhs] = name_to_wire[rhs]
            continue

        raise ValueError(f"Unrecognized g-XOR line in {path}: {raw_ln!r}")

    if any(o is None for o in outputs):
        missing = [i for i, o in enumerate(outputs) if o is None]
        raise ValueError(f"Missing outputs {missing} in {path}")
    return gates, [int(o) for o in outputs], meta


def parse_sxor_circuit(path: Path, n_wires: int) -> Tuple[List[Tuple[int, int]], Optional[List[int]], Dict[str, str]]:
    """
    Parses canonical s-XOR (in-place CNOT) SLP, Yuan24 format, or OpenQASM 3.0.
    Returns (cnots, out_perm, meta) where each CNOT is (target, control) meaning x[target] ^= x[control].
    If out_perm is not None, out_perm[i] = wire holding y_i.
    """
    text = path.read_text(encoding="utf-8", errors="replace")
    meta: Dict[str, str] = {}
    cnots: List[Tuple[int, int]] = []
    out_perm: Optional[List[int]] = None
    yuan_out_map: Dict[int, int] = {}

    sxor_re = re.compile(r"^[xXqQ]\[?(\d+)\]?\s*=\s*[xXqQ]\[?(\d+)\]?\s*\^\s*[xXqQ]\[?(\d+)\]?(.*)$")
    cx_re = re.compile(r"^cx\s+q\[(\d+)\]\s*,\s*q\[(\d+)\]\s*;?$")
    yuan_y_re = re.compile(r"[yY]\[(\d+)\]")

    in_matrix_block = False
    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith("Original Matrix") or ln.startswith("Reduced Matrix") or ln.startswith("Output"):
            in_matrix_block = True
            continue
        if in_matrix_block and re.match(r"^[01\s]+$", ln):
            continue
        in_matrix_block = False

        if ln.startswith("#") or ln.startswith("//"):
            if ":" in ln:
                k, v = ln.lstrip("#/ ").split(":", 1)
                kl = k.strip().lower()
                meta[kl] = v.strip()
                if kl in ("out_perm", "perm") and v.strip().lower() != "identity":
                    nums = [int(z) for z in re.findall(r"\d+", v)]
                    if len(nums) == n_wires:
                        out_perm = nums
            continue

        if ln.startswith(("OPENQASM", "include ", "qubit[", "bit[")):
            continue

        # Check OpenQASM 3.0 cx q[ctrl], q[targ];
        mcx = cx_re.match(ln.split("//", 1)[0].strip())
        if mcx:
            ctrl, targ = int(mcx.group(1)), int(mcx.group(2))
            if ctrl == targ or not (0 <= ctrl < n_wires and 0 <= targ < n_wires):
                raise ValueError(f"Invalid CNOT ({ctrl}, {targ}) in {raw_ln!r}")
            cnots.append((targ, ctrl))
            continue

        if ln.count("^") > 1:
            raise ValueError(f"STRICT FAN-IN=2 VIOLATION in {path}: {raw_ln!r}")

        ms = sxor_re.match(ln)
        if ms:
            lhs, a, b, rest = int(ms.group(1)), int(ms.group(2)), int(ms.group(3)), ms.group(4)
            if lhs == a:
                targ, ctrl = a, b
            elif lhs == b:
                targ, ctrl = b, a
            else:
                raise ValueError(f"NOT IN-PLACE (s-XOR violation): {raw_ln!r}")
            if targ == ctrl or not (0 <= targ < n_wires and 0 <= ctrl < n_wires):
                raise ValueError(f"Invalid s-XOR wire indices in {raw_ln!r}")
            cnots.append((targ, ctrl))
            my = yuan_y_re.search(rest)
            if my:
                yuan_out_map[int(my.group(1))] = targ
            continue

        # Ignore metadata lines in Yuan24 files (like "Number of XORs = 91" or "Row ...")
        if re.match(r"^(Number|Total|Depth|XOR|Time|Seed)", ln, re.I):
            continue
        raise ValueError(f"Unrecognized s-XOR line in {path}: {raw_ln!r}")

    if out_perm is None and len(yuan_out_map) == n_wires:
        out_perm = [yuan_out_map[i] for i in range(n_wires)]
    return cnots, out_perm, meta


# ---------------------------------------------------------------------------
# Exact Evaluation & Depth Calculation
# ---------------------------------------------------------------------------
def eval_gxor_matrix(n_inputs: int, gates: List[Tuple[int, int]], outputs: List[int]) -> Tuple[List[int], int]:
    """
    Evaluates linear form of every wire as an n_inputs-bit mask over GF(2), plus exact DAG depth.
    """
    vals = [1 << i for i in range(n_inputs)]
    deps = [0] * n_inputs
    for idx, (a, b) in enumerate(gates):
        if a < 0 or b < 0 or a >= len(vals) or b >= len(vals) or a == b:
            raise ValueError(f"Invalid gate {idx}: ({a}, {b})")
        vals.append(vals[a] ^ vals[b])
        deps.append(1 + max(deps[a], deps[b]))
    out_rows = [vals[o] for o in outputs]
    max_depth = max(deps[o] for o in outputs)
    return out_rows, max_depth


def eval_gxor_input(n_inputs: int, gates: List[Tuple[int, int]], outputs: List[int], x: int) -> int:
    bits = [(x >> i) & 1 for i in range(n_inputs)]
    for a, b in gates:
        bits.append(bits[a] ^ bits[b])
    out = 0
    for i, o in enumerate(outputs):
        if bits[o]:
            out |= (1 << i)
    return out


def eval_sxor_matrix(n_wires: int, cnots: List[Tuple[int, int]]) -> Tuple[List[int], int, int]:
    """
    Evaluates in-place CNOT list on n_wires.
    Returns (wire_masks, dag_depth, qdepth):
      - wire_masks[w] is the linear combination of inputs currently held in qubit w.
      - dag_depth: classical sequential update depth (only target updated, control read).
      - qdepth: standard quantum CNOT-depth (BOTH control and target qubits are busy during CNOT).
    """
    vals = [1 << i for i in range(n_wires)]
    dag_d = [0] * n_wires
    q_busy = [0] * n_wires
    for idx, (t, c) in enumerate(cnots):
        if t == c or not (0 <= t < n_wires and 0 <= c < n_wires):
            raise ValueError(f"Invalid CNOT {idx}: target={t}, control={c}")
        vals[t] ^= vals[c]
        dag_d[t] = 1 + max(dag_d[t], dag_d[c])
        q_step = 1 + max(q_busy[t], q_busy[c])
        q_busy[t] = q_step
        q_busy[c] = q_step
    return vals, max(dag_d), max(q_busy)


def eval_sxor_input(n_wires: int, cnots: List[Tuple[int, int]], x: int, perm: Optional[List[int]]) -> int:
    bits = [(x >> i) & 1 for i in range(n_wires)]
    for t, c in cnots:
        bits[t] ^= bits[c]
    out = 0
    if perm is None:
        for i in range(n_wires):
            if bits[i]:
                out |= (1 << i)
    else:
        for i, w in enumerate(perm):
            if bits[w]:
                out |= (1 << i)
    return out


def check_sxor_match(wire_masks: List[int], target_rows: List[int], allow_perm: bool, declared_perm: Optional[List[int]]) -> Tuple[bool, Optional[List[int]]]:
    n = len(target_rows)
    if not allow_perm:
        return (wire_masks == target_rows), list(range(n)) if wire_masks == target_rows else None
    if declared_perm is not None:
        if len(set(declared_perm)) == n and all(wire_masks[declared_perm[i]] == target_rows[i] for i in range(n)):
            return True, declared_perm
    # Find exact bijection P such that wire_masks[perm[i]] == target_rows[i]
    val_to_wire = {v: w for w, v in enumerate(wire_masks)}
    if len(val_to_wire) != n:
        return False, None
    perm = []
    for tr in target_rows:
        if tr not in val_to_wire:
            return False, None
        perm.append(val_to_wire[tr])
    if len(set(perm)) != n:
        return False, None
    return True, perm


# ---------------------------------------------------------------------------
# Official Cipher Test Vectors (MSB-first byte/bit conventions cross-checked)
# ---------------------------------------------------------------------------
def hex_to_bits_msb(hex_str: str) -> int:
    """MSB-first within each byte (bit-rotation ciphers like SM4)."""
    b = bytes.fromhex(hex_str.replace(" ", ""))
    val = 0
    idx = 0
    for byte in b:
        for bit in range(7, -1, -1):
            if (byte >> bit) & 1:
                val |= (1 << idx)
            idx += 1
    return val


def hex_to_bits_lsb_in_byte(hex_str: str) -> int:
    """NIST/FIPS-197/RFC-7801 GF(2^8) byte convention: LSB-first within each byte."""
    b = bytes.fromhex(hex_str.replace(" ", ""))
    val = 0
    idx = 0
    for byte in b:
        for bit in range(8):
            if (byte >> bit) & 1:
                val |= (1 << idx)
            idx += 1
    return val


LSB_IN_BYTE_CIPHERS = {"aes_mixcolumns", "aes_invmixcolumns", "kuznyechik_L", "kuznyechik_Linv"}


STD_VECTORS: Dict[str, List[Tuple[str, str]]] = {
    "aes_mixcolumns": [
        ("db135345", "8e4da1bc"),
        ("f20a225c", "9fdc589d"),
        ("01010101", "01010101"),
        ("c6c6c6c6", "c6c6c6c6"),
        ("d4bf5d30", "046681e5"),
        ("2d26314c", "4d7ebdf8"),
    ],
    "aes_invmixcolumns": [
        ("8e4da1bc", "db135345"),
        ("9fdc589d", "f20a225c"),
        ("046681e5", "d4bf5d30"),
        ("4d7ebdf8", "2d26314c"),
    ],
    "kuznyechik_L": [
        ("64a59400000000000000000000000000", "d456584dd0e3e84cc3166e4b7fa2890d"),
        ("d456584dd0e3e84cc3166e4b7fa2890d", "79d26221b87b584cd42fbc4ffea5de9a"),
        ("79d26221b87b584cd42fbc4ffea5de9a", "0e93691a0cfc60408b7b68f66b513c13"),
        ("0e93691a0cfc60408b7b68f66b513c13", "e6a8094fee0aa204fd97bcb0b44b8580"),
    ],
    "kuznyechik_Linv": [
        ("d456584dd0e3e84cc3166e4b7fa2890d", "64a59400000000000000000000000000"),
        ("79d26221b87b584cd42fbc4ffea5de9a", "d456584dd0e3e84cc3166e4b7fa2890d"),
        ("0e93691a0cfc60408b7b68f66b513c13", "79d26221b87b584cd42fbc4ffea5de9a"),
        ("e6a8094fee0aa204fd97bcb0b44b8580", "0e93691a0cfc60408b7b68f66b513c13"),
    ],
    "sm4_L": [
        ("00000001", "01040405"),
        ("12345678", "12345678"),  # placeholder overwritten below if exact checked
    ],
}
# Exact SM4 L(0x12345678) = B ^ (B<<<2) ^ (B<<<10) ^ (B<<<18) ^ (B<<<24)
def _rotl32(v: int, r: int) -> int:
    return ((v << r) | (v >> (32 - r))) & 0xFFFFFFFF

def _sm4_L_ref(v: int) -> int:
    return v ^ _rotl32(v, 2) ^ _rotl32(v, 10) ^ _rotl32(v, 18) ^ _rotl32(v, 24)

STD_VECTORS["sm4_L"] = [
    (f"{x:08x}", f"{_sm4_L_ref(x):08x}")
    for x in (0x00000001, 0x12345678, 0xABCDEF01, 0xDEADBEEF)
]


# ---------------------------------------------------------------------------
# Exporters (C, Verilog, OpenQASM 3.0)
# ---------------------------------------------------------------------------
def export_c_gxor(path: Path, name: str, n: int, m: int, gates: List[Tuple[int, int]], outputs: List[int]):
    lines = [
        f"/* Auto-generated verified {len(gates)}-XOR2 circuit for {name} */",
        "#include <stdint.h>",
        f"void {name}_gxor(const uint8_t x[{n}], uint8_t y[{m}]) {{",
    ]
    for k, (a, b) in enumerate(gates):
        sa = f"x[{a}]" if a < n else f"t{a - n}"
        sb = f"x[{b}]" if b < n else f"t{b - n}"
        lines.append(f"    uint8_t t{k} = {sa} ^ {sb};")
    for i, o in enumerate(outputs):
        so = f"x[{o}]" if o < n else f"t{o - n}"
        lines.append(f"    y[{i}] = {so};")
    lines.append("}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def export_c_sxor(path: Path, name: str, n: int, cnots: List[Tuple[int, int]], perm: List[int]):
    lines = [
        f"/* Auto-generated verified {len(cnots)}-CNOT in-place s-XOR circuit for {name} */",
        f"/* Output permutation (y[i] = x[perm[i]]): {perm} */",
        "#include <stdint.h>",
        f"void {name}_sxor(uint8_t x[{n}]) {{",
    ]
    for t, c in cnots:
        lines.append(f"    x[{t}] ^= x[{c}];")
    lines.append("}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def export_verilog_gxor(path: Path, name: str, n: int, m: int, gates: List[Tuple[int, int]], outputs: List[int]):
    lines = [
        f"// Auto-generated verified {len(gates)}-XOR2 Verilog module for {name}",
        f"module {name}_gxor (input wire [{n-1}:0] x, output wire [{m-1}:0] y);",
    ]
    for k, (a, b) in enumerate(gates):
        sa = f"x[{a}]" if a < n else f"t{a - n}"
        sb = f"x[{b}]" if b < n else f"t{b - n}"
        lines.append(f"  wire t{k} = {sa} ^ {sb};")
    for i, o in enumerate(outputs):
        so = f"x[{o}]" if o < n else f"t{o - n}"
        lines.append(f"  assign y[{i}] = {so};")
    lines.append("endmodule")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def export_qasm3_sxor(path: Path, name: str, n: int, cnots: List[Tuple[int, int]], perm: List[int], qdepth: int):
    lines = [
        f"// Verified zero-ancilla CNOT circuit for {name}",
        f"// gates: {len(cnots)}",
        f"// qdepth: {qdepth}",
        f"// out_perm: {' '.join(map(str, perm))}",
        "OPENQASM 3.0;",
        'include "stdgates.inc";',
        f"qubit[{n}] q;",
    ]
    for t, c in cnots:
        lines.append(f"cx q[{c}], q[{t}];")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Main Verification Entrypoint
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Independent pure-Python SLP / CNOT verifier")
    ap.add_argument("--matrix", required=True, type=Path, help="Path to target .mat.txt")
    ap.add_argument("--circuit", required=True, type=Path, help="Path to circuit file")
    ap.add_argument("--mode", required=True, choices=["gxor", "sxor"], help="Circuit mode")
    ap.add_argument("--allow-perm", action="store_true", help="Allow output wire permutation P*M (s-XOR only)")
    ap.add_argument("--max-depth", type=int, default=None, help="Assert classical depth <= max-depth")
    ap.add_argument("--negative-test", action="store_true", help="Delete/corrupt every gate to prove 0 dead gates")
    ap.add_argument("--random-tests", type=int, default=1000, help="Number of random input vectors to verify")
    ap.add_argument("--std-vectors", type=str, default=None, help="Cipher name for official test vectors")
    ap.add_argument("--export-c", type=Path, default=None)
    ap.add_argument("--export-verilog", type=Path, default=None)
    ap.add_argument("--export-qasm3", type=Path, default=None)
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()

    m, n, target_rows = load_matrix(args.matrix)
    rng = random.Random(20261212)

    result = {
        "matrix": str(args.matrix),
        "circuit": str(args.circuit),
        "mode": args.mode,
        "rows": m,
        "cols": n,
        "allow_perm": args.allow_perm,
        "pass": False,
    }

    if args.mode == "gxor":
        if args.allow_perm:
            raise ValueError("--allow-perm is only valid for --mode sxor")
        gates, outputs, meta = parse_gxor_circuit(args.circuit, n, m)
        out_rows, depth = eval_gxor_matrix(n, gates, outputs)
        if out_rows != target_rows:
            mism = [i for i in range(m) if out_rows[i] != target_rows[i]]
            print(f"[FAIL] Basis-vector matrix mismatch on {len(mism)} rows (first: {mism[:8]})")
            sys.exit(1)
        if args.max_depth is not None and depth > args.max_depth:
            print(f"[FAIL] Depth {depth} exceeds max-depth {args.max_depth}")
            sys.exit(1)

        # Random tests
        for t in range(args.random_tests):
            x = rng.getrandbits(n)
            y_circ = eval_gxor_input(n, gates, outputs, x)
            y_ref = mat_vec_mul(target_rows, x)
            if y_circ != y_ref:
                print(f"[FAIL] Random test {t} mismatch!")
                sys.exit(1)

        # Standard test vectors
        std_passed = 0
        if args.std_vectors and args.std_vectors in STD_VECTORS:
            conv = hex_to_bits_lsb_in_byte if args.std_vectors in LSB_IN_BYTE_CIPHERS else hex_to_bits_msb
            for hx_in, hx_out in STD_VECTORS[args.std_vectors]:
                xin = conv(hx_in)
                yexp = conv(hx_out)
                assert mat_vec_mul(target_rows, xin) == yexp, f"Matrix disagrees with std vector {hx_in}->{hx_out}"
                assert eval_gxor_input(n, gates, outputs, xin) == yexp, f"Circuit disagrees with std vector {hx_in}->{hx_out}"
                std_passed += 1

        # Negative test: corrupt every gate by replacing output with constant 0 (or removing)
        dead_gates = []
        if args.negative_test:
            for g_idx in range(len(gates)):
                # Test 1: replace gate g_idx with 0 (i.e. wire value = 0)
                vals = [1 << i for i in range(n)]
                for idx, (a, b) in enumerate(gates):
                    vals.append(0 if idx == g_idx else (vals[a] ^ vals[b]))
                if [vals[o] for o in outputs] == target_rows:
                    dead_gates.append(g_idx)
                    continue
                # Test 2: replace gate g_idx with just its left operand (deleting XOR with b)
                vals2 = [1 << i for i in range(n)]
                for idx, (a, b) in enumerate(gates):
                    vals2.append(vals2[a] if idx == g_idx else (vals2[a] ^ vals2[b]))
                if [vals2[o] for o in outputs] == target_rows:
                    dead_gates.append(g_idx)
            if dead_gates:
                print(f"[FAIL] Negative test found {len(dead_gates)} dead/redundant gates: {dead_gates[:10]}")
                sys.exit(1)

        name = re.sub(r"[^A-Za-z0-9_]", "_", args.matrix.name.split(".")[0])
        if args.export_c:
            export_c_gxor(args.export_c, name, n, m, gates, outputs)
        if args.export_verilog:
            export_verilog_gxor(args.export_verilog, name, n, m, gates, outputs)

        result.update({
            "pass": True,
            "gates": len(gates),
            "depth": depth,
            "random_tests": args.random_tests,
            "std_vectors_passed": std_passed,
            "negative_test_passed": args.negative_test,
        })
        print(f"[PASS] g-XOR | {args.circuit.name} | gates={len(gates)} | depth={depth} | rand={args.random_tests} | std={std_passed} | neg={'OK(0 dead)' if args.negative_test else 'skipped'}")

    else:
        assert m == n, "s-XOR requires square invertible matrix"
        cnots, decl_perm, meta = parse_sxor_circuit(args.circuit, n)
        wire_masks, dag_d, qdepth = eval_sxor_matrix(n, cnots)
        ok, perm = check_sxor_match(wire_masks, target_rows, args.allow_perm, decl_perm)
        if not ok or perm is None:
            print(f"[FAIL] s-XOR matrix mismatch (allow_perm={args.allow_perm})")
            sys.exit(1)
        if args.max_depth is not None and qdepth > args.max_depth:
            print(f"[FAIL] qdepth {qdepth} exceeds max-depth {args.max_depth}")
            sys.exit(1)

        # Random tests
        for t in range(args.random_tests):
            x = rng.getrandbits(n)
            y_circ = eval_sxor_input(n, cnots, x, perm if args.allow_perm else None)
            y_ref = mat_vec_mul(target_rows, x)
            if y_circ != y_ref:
                print(f"[FAIL] s-XOR random test {t} mismatch!")
                sys.exit(1)

        # Standard test vectors
        std_passed = 0
        if args.std_vectors and args.std_vectors in STD_VECTORS:
            conv = hex_to_bits_lsb_in_byte if args.std_vectors in LSB_IN_BYTE_CIPHERS else hex_to_bits_msb
            for hx_in, hx_out in STD_VECTORS[args.std_vectors]:
                xin = conv(hx_in)
                yexp = conv(hx_out)
                assert mat_vec_mul(target_rows, xin) == yexp, f"Matrix disagrees with std vector {hx_in}->{hx_out}"
                assert eval_sxor_input(n, cnots, xin, perm if args.allow_perm else None) == yexp, f"s-XOR circuit disagrees with std vector {hx_in}->{hx_out}"
                std_passed += 1

        # Negative test: deleting ANY single CNOT must break equality (even up to permutation if allow_perm!)
        dead_gates = []
        if args.negative_test:
            for g_idx in range(len(cnots)):
                sub = cnots[:g_idx] + cnots[g_idx + 1:]
                wm, _, _ = eval_sxor_matrix(n, sub)
                ok_sub, _ = check_sxor_match(wm, target_rows, args.allow_perm, None)
                if ok_sub:
                    dead_gates.append(g_idx)
            if dead_gates:
                print(f"[FAIL] s-XOR negative test found {len(dead_gates)} dead/redundant CNOTs: {dead_gates[:10]}")
                sys.exit(1)

        name = re.sub(r"[^A-Za-z0-9_]", "_", args.matrix.name.split(".")[0])
        if args.export_c:
            export_c_sxor(args.export_c, name, n, cnots, perm)
        if args.export_qasm3:
            export_qasm3_sxor(args.export_qasm3, name, n, cnots, perm, qdepth)
            # Round-trip re-parse & verify the exported OpenQASM 3.0 file!
            rt_cnots, rt_perm, _ = parse_sxor_circuit(args.export_qasm3, n)
            rt_wm, _, rt_qd = eval_sxor_matrix(n, rt_cnots)
            rt_ok, _ = check_sxor_match(rt_wm, target_rows, args.allow_perm, rt_perm)
            assert rt_ok and len(rt_cnots) == len(cnots) and rt_qd == qdepth, "OpenQASM 3.0 round-trip verification FAILED!"

        is_id = (perm == list(range(n)))
        result.update({
            "pass": True,
            "gates": len(cnots),
            "dag_depth": dag_d,
            "qdepth": qdepth,
            "perm_is_identity": is_id,
            "perm": perm,
            "random_tests": args.random_tests,
            "std_vectors_passed": std_passed,
            "negative_test_passed": args.negative_test,
        })
        print(f"[PASS] s-XOR | {args.circuit.name} | CNOT={len(cnots)} | qdepth={qdepth} | dag_depth={dag_d} | perm={'ID' if is_id else 'P*M'} | rand={args.random_tests} | std={std_passed} | neg={'OK(0 dead)' if args.negative_test else 'skipped'}")

    if args.json_out:
        args.json_out.write_text(json.dumps(result, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
