"""Core zero-trust 8-bit S-Box I/O, exact 256-input verifier, NCFF/SLP writers,
and standardized S-Box specifications (AES, ISO/IEC, GOST Kuznyechik Pi, Whirlpool, SKINNY-8).

Strict zero-NOT {AND, XOR, XNOR} model (no NOT, no constants, no cycles, msb0 bit order: x0=bit7..x7=bit0).
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from circuit_core import GITHUB_SPECS, INDEP_VERIFIER, LAB_ROOT, PY_MSYS312, PY_VENV_ROOT, ROOT, V9_REPO

MASK256 = (1 << 256) - 1
OP_AND = 0
OP_XOR = 1
OP_XNOR = 2
OP_NAMES = {OP_AND: "AND", OP_XOR: "XOR", OP_XNOR: "XNOR"}

# Official RFC / Standard S-Box lookup tables (256 bytes each):
# GOST R 34.12-2015 Kuznyechik Pi S-Box (verbatim from RFC 7801 Section 4.1)
KUZNYECHIK_PI = [
    252, 238, 221, 17, 207, 110, 49, 22, 251, 196, 250, 218, 35, 197, 4, 77,
    233, 119, 240, 219, 147, 46, 153, 186, 23, 54, 241, 187, 20, 205, 95, 193,
    249, 24, 101, 90, 226, 92, 239, 33, 129, 28, 60, 66, 139, 1, 142, 79,
    5, 132, 2, 174, 227, 106, 143, 160, 6, 11, 237, 152, 127, 212, 211, 31,
    235, 52, 44, 81, 234, 200, 72, 171, 242, 42, 104, 162, 253, 58, 206, 204,
    181, 112, 14, 86, 8, 12, 118, 18, 191, 114, 19, 71, 156, 183, 93, 135,
    21, 161, 150, 41, 16, 123, 154, 199, 243, 145, 120, 111, 157, 158, 178, 177,
    50, 117, 25, 61, 255, 53, 138, 126, 109, 84, 198, 128, 195, 189, 13, 87,
    223, 245, 36, 169, 62, 168, 67, 201, 215, 121, 214, 246, 124, 34, 185, 3,
    224, 15, 236, 222, 122, 148, 176, 188, 220, 232, 40, 80, 78, 51, 10, 74,
    167, 151, 96, 115, 30, 0, 98, 68, 26, 184, 56, 130, 100, 159, 38, 65,
    173, 69, 70, 146, 39, 94, 85, 47, 140, 163, 165, 125, 105, 213, 149, 59,
    7, 88, 179, 64, 134, 172, 29, 247, 48, 55, 107, 228, 136, 217, 231, 137,
    225, 27, 131, 73, 76, 63, 248, 254, 141, 83, 170, 144, 202, 216, 133, 97,
    32, 113, 103, 164, 45, 43, 9, 91, 203, 155, 37, 208, 190, 229, 108, 82,
    89, 166, 116, 210, 230, 244, 180, 192, 209, 102, 175, 194, 57, 75, 99, 182,
]

# SKINNY-8 (Beierle et al., CRYPTO 2016) 8-bit S-Box (exact test vectors: 0x65,0x4c,0x6a,0x42,0x4b,0x63,0x43,0x6b)
def _build_skinny8_table() -> List[int]:
    tbl = []
    for x in range(256):
        b = [(x >> i) & 1 for i in range(8)]
        for r in range(4):
            b[4] ^= ~(b[7] | b[6]) & 1
            b[0] ^= ~(b[3] | b[2]) & 1
            if r < 3:
                # Exact CRYPTO 2016 SKINNY-8 bit permutation: (b7..b0) -> (b2,b1,b7,b6,b4,b0,b3,b5)
                b = [b[5], b[3], b[0], b[4], b[6], b[7], b[1], b[2]]
            else:
                b[1], b[2] = b[2], b[1]
        y = sum(b[i] << i for i in range(8))
        tbl.append(y)
    assert tbl[:8] == [0x65, 0x4C, 0x6A, 0x42, 0x4B, 0x63, 0x43, 0x6B] and tbl[0xFF] == 0xFF
    assert len(set(tbl)) == 256
    return tbl


# ISO/IEC 10118-3 Whirlpool 8-bit S-Box (exact test vectors: 0x18,0x23,0xc6,...,0x20)
def _build_whirlpool_table() -> List[int]:
    E = [0x1, 0xB, 0x9, 0xC, 0xD, 0x6, 0xF, 0x3, 0xE, 0x8, 0x7, 0x4, 0xA, 0x2, 0x5, 0x0]
    Ei = [0] * 16
    for i, v in enumerate(E):
        Ei[v] = i
    R = [0x7, 0xC, 0xB, 0xD, 0xE, 0x4, 0x9, 0xF, 0x6, 0x3, 0x8, 0xA, 0x2, 0x5, 0x1, 0x0]
    tbl = []
    for x in range(256):
        u, v = E[(x >> 4) & 0xF], Ei[x & 0xF]
        r = R[u ^ v]
        tbl.append((E[u ^ r] << 4) | Ei[v ^ r])
    assert tbl[0x00] == 0x18 and tbl[0x01] == 0x23 and tbl[0x02] == 0xC6 and tbl[0xFF] == 0x86
    assert len(set(tbl)) == 256
    return tbl


SKINNY8_SBOX = _build_skinny8_table()
WHIRLPOOL_SBOX = _build_whirlpool_table()


def load_sbox_table(name_or_path: str) -> List[int]:
    p = Path(name_or_path)
    if p.is_file():
        data = json.loads(p.read_text(encoding="utf-8"))
        tbl = data["table"] if isinstance(data, dict) and "table" in data else data
        assert len(tbl) == 256
        return [int(x) for x in tbl]
    key = name_or_path.lower().replace("_", "-")
    if key == "kuznyechik-pi":
        return list(KUZNYECHIK_PI)
    if key == "skinny8":
        return list(SKINNY8_SBOX)
    if key == "whirlpool-sbox":
        return list(WHIRLPOOL_SBOX)
    if key == "aes-sbox":
        inv_tbl = load_sbox_table("aes-invsbox")
        fwd = [0] * 256
        for x, y in enumerate(inv_tbl):
            fwd[y] = x
        return fwd
    mapping = {
        "aes-invsbox": GITHUB_SPECS / "aes_invsbox.json",
        "clefia-s1": GITHUB_SPECS / "clefia_s1.json",
        "sm4-sbox": GITHUB_SPECS / "sm4_sbox.json",
        "aria-s2": GITHUB_SPECS / "aria_s2.json",
        "aria-s2inv": GITHUB_SPECS / "aria_s2_inv.json",
        "camellia-s1": GITHUB_SPECS / "camellia_s1.json",
        "camellia-s2": GITHUB_SPECS / "camellia_s2.json",
        "camellia-s3": GITHUB_SPECS / "camellia_s3.json",
        "camellia-s4": GITHUB_SPECS / "camellia_s4.json",
    }
    if key in mapping and mapping[key].is_file():
        return load_sbox_table(str(mapping[key]))
    raise FileNotFoundError(f"Unknown S-box spec: {name_or_path}")


def ensure_sbox_json(name: str) -> Path:
    spec_dir = LAB_ROOT / "frontier" / "sbox_specs"
    spec_dir.mkdir(parents=True, exist_ok=True)
    fp = spec_dir / f"{name}.json"
    if not fp.is_file():
        tbl = load_sbox_table(name)
        fp.write_text(json.dumps({"name": name, "bit_order": "msb0", "table": tbl}, indent=2), encoding="utf-8")
    return fp


def sbox_truth_tables(table: Sequence[int]) -> Tuple[List[int], List[int]]:
    """Return (in_tt[0..7], out_tt[0..7]) in msb0 bit order (x0 = bit 7, x7 = bit 0)."""
    in_tt = [0] * 8
    out_tt = [0] * 8
    for x in range(256):
        y = table[x]
        for b in range(8):
            if (x >> (7 - b)) & 1:
                in_tt[b] |= 1 << x
            if (y >> (7 - b)) & 1:
                out_tt[b] |= 1 << x
    return in_tt, out_tt


def eval_gate_tt(op: int, a: int, b: int) -> int:
    if op == OP_AND:
        return a & b
    if op == OP_XOR:
        return a ^ b
    if op == OP_XNOR:
        return (a ^ b) ^ MASK256
    raise ValueError(f"Unsupported op {op}")


def load_sbox_circuit(path: Path) -> Tuple[List[Tuple[int, int, int]], List[int]]:
    """Load zero-NOT {AND, XOR, XNOR} circuit from .slp or NIST %NCFF .circ.txt."""
    text = path.read_text(encoding="utf-8")
    if "begin SLP" in text:
        in_names: List[str] = []
        out_names: List[str] = []
        wire_id: Dict[str, int] = {}
        gates: List[Tuple[int, int, int]] = []
        in_slp = False
        for raw in text.splitlines():
            line = raw.split("%", 1)[0].strip()
            if not line:
                continue
            if line.startswith("Inputs:"):
                for tok in line.split(":", 1)[1].split():
                    if ":" in tok:
                        l, r = tok.split(":")
                        pl = re.match(r"([A-Za-z_]+)(\d+)", l)
                        pr = re.match(r"([A-Za-z_]+)(\d+)", r)
                        a, b = int(pl.group(2)), int(pr.group(2))
                        step = 1 if b >= a else -1
                        in_names.extend(f"{pl.group(1)}{k}" for k in range(a, b + step, step))
                    else:
                        in_names.append(tok)
                for idx, nm in enumerate(in_names):
                    wire_id[nm] = idx
                continue
            if line.startswith("Outputs:"):
                for tok in line.split(":", 1)[1].split():
                    if ":" in tok:
                        l, r = tok.split(":")
                        pl = re.match(r"([A-Za-z_]+)(\d+)", l)
                        pr = re.match(r"([A-Za-z_]+)(\d+)", r)
                        a, b = int(pl.group(2)), int(pr.group(2))
                        step = 1 if b >= a else -1
                        out_names.extend(f"{pl.group(1)}{k}" for k in range(a, b + step, step))
                    else:
                        out_names.append(tok)
                continue
            if line == "begin SLP":
                in_slp = True
                continue
            if line == "end SLP":
                in_slp = False
                continue
            if not in_slp:
                continue
            toks = line.split()
            op_s = toks[0].upper()
            if op_s in ("AND", "XOR", "XNOR") and len(toks) == 4:
                lhs, sa, sb = toks[1], toks[2], toks[3]
                if sa in ("0", "1") or sb in ("0", "1"):
                    raise ValueError(f"Circuit uses constant/NOT gate ({line}) - violates #NOT=0")
                a, b = wire_id[sa], wire_id[sb]
                op = OP_AND if op_s == "AND" else (OP_XOR if op_s == "XOR" else OP_XNOR)
                wid = 8 + len(gates)
                gates.append((op, a, b) if a <= b else (op, b, a))
                wire_id[lhs] = wid
            elif op_s in ("COPY", "BUF") and len(toks) == 3:
                wire_id[toks[1]] = wire_id[toks[2]]
            else:
                raise ValueError(f"Unsupported NCFF S-box op: {line}")
        assert len(in_names) == 8 and len(out_names) == 8
        return gates, [wire_id[nm] for nm in out_names]

    # Plain .slp
    wire_id = {f"x{i}": i for i in range(8)}
    gates = []
    out_map: Dict[int, int] = {}
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line or line.startswith("INPUTS"):
            continue
        if line.startswith("OUTPUTS"):
            for oi, tok in enumerate(line.split()[1:]):
                out_map[oi] = wire_id[tok]
            continue
        if "=" not in line:
            continue
        lhs, rhs = [p.strip() for p in line.split("=", 1)]
        op = None
        for sym, code in [("~^", OP_XNOR), ("XNOR", OP_XNOR), ("^", OP_XOR), ("XOR", OP_XOR), ("&", OP_AND), ("AND", OP_AND)]:
            if f" {sym} " in f" {rhs} " or (sym in ("~^", "^", "&") and sym in rhs):
                sa, sb = [p.strip() for p in rhs.split(sym, 1)]
                op = code
                a, b = wire_id[sa], wire_id[sb]
                wid = 8 + len(gates)
                gates.append((op, a, b) if a <= b else (op, b, a))
                wire_id[lhs] = wid
                if lhs.startswith("y") and lhs[1:].isdigit():
                    out_map[int(lhs[1:])] = wid
                break
        if op is None:
            wid = wire_id[rhs]
            wire_id[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
    return gates, [out_map[i] for i in range(8)]


def verify_sbox(
    table: Sequence[int], gates: Sequence[Tuple[int, int, int]], outputs: Sequence[int]
) -> Tuple[bool, dict]:
    """Exhaustive 256/256 zero-trust S-box verifier (#NOT=0, {AND, XOR, XNOR})."""
    in_tt, out_tt = sbox_truth_tables(table)
    total = 8 + len(gates)
    tts = list(in_tt) + [0] * len(gates)
    gds = [0] * total
    ads = [0] * total
    cnt = [0, 0, 0]
    for gi, (op, a, b) in enumerate(gates):
        w = 8 + gi
        if a < 0 or b < 0 or a >= w or b >= w or a == b:
            return False, {"error": f"Invalid gate {gi}: ({op},{a},{b})"}
        if op not in (OP_AND, OP_XOR, OP_XNOR):
            return False, {"error": f"Forbidden op {op}"}
        cnt[op] += 1
        tts[w] = eval_gate_tt(op, tts[a], tts[b])
        gds[w] = (gds[a] if gds[a] > gds[b] else gds[b]) + 1
        ads[w] = (ads[a] if ads[a] > ads[b] else ads[b]) + (1 if op == OP_AND else 0)
    if len(outputs) != 8:
        return False, {"error": "Need 8 outputs"}
    for oi, ow in enumerate(outputs):
        if ow < 0 or ow >= total or tts[ow] != out_tt[oi]:
            return False, {"error": f"Output y{oi} mismatch"}
    # Live check
    used = [False] * total
    stack = list(outputs)
    for o in outputs:
        used[o] = True
    while stack:
        u = stack.pop()
        if u >= 8:
            _, a, b = gates[u - 8]
            if not used[a]:
                used[a] = True
                stack.append(a)
            if not used[b]:
                used[b] = True
                stack.append(b)
    dead = sum(1 for gi in range(len(gates)) if not used[8 + gi])
    return True, {
        "A": cnt[OP_AND],
        "AD": max(ads[o] for o in outputs),
        "G": len(gates),
        "GD": max(gds[o] for o in outputs),
        "XOR": cnt[OP_XOR],
        "XNOR": cnt[OP_XNOR],
        "NOT": 0,
        "dead": dead,
    }


def compact_sbox(
    table: Sequence[int], gates: Sequence[Tuple[int, int, int]], outputs: Sequence[int]
) -> Tuple[List[Tuple[int, int, int]], List[int]]:
    """Deduplicate identical truth tables + DCE + topological level sort."""
    in_tt, _ = sbox_truth_tables(table)
    tts = list(in_tt)
    gds = [0] * 8
    ads = [0] * 8
    best_tt: Dict[int, Tuple[int, int, int]] = {in_tt[i]: (0, 0, i) for i in range(8)}
    remap = list(range(8 + len(gates)))
    ng: List[Tuple[int, int, int]] = []
    for gi, (op, a, b) in enumerate(gates):
        ra, rb = remap[a], remap[b]
        if ra == rb:
            # Self-AND = ra; self-XOR/XNOR = const (avoid)
            if op == OP_AND:
                remap[8 + gi] = ra
                continue
        tt = eval_gate_tt(op, tts[ra], tts[rb])
        gd = max(gds[ra], gds[rb]) + 1
        ad = max(ads[ra], ads[rb]) + (1 if op == OP_AND else 0)
        prev = best_tt.get(tt)
        if prev is not None and prev[0] <= ad and prev[1] <= gd:
            remap[8 + gi] = prev[2]
        else:
            wid = 8 + len(ng)
            ng.append((op, ra, rb) if ra <= rb else (op, rb, ra))
            tts.append(tt)
            gds.append(gd)
            ads.append(ad)
            best_tt[tt] = (ad, gd, wid)
            remap[8 + gi] = wid
    nouts = [remap[o] for o in outputs]
    # DCE
    used = [False] * (8 + len(ng))
    stack = list(nouts)
    for o in nouts:
        used[o] = True
    while stack:
        u = stack.pop()
        if u >= 8:
            _, a, b = ng[u - 8]
            if not used[a]:
                used[a] = True
                stack.append(a)
            if not used[b]:
                used[b] = True
                stack.append(b)
    live_gis = [gi for gi in range(len(ng)) if used[8 + gi]]
    live_gis.sort(key=lambda gi: (gds[8 + gi], ads[8 + gi], gi))
    o2n = list(range(8)) + [-1] * len(ng)
    fg: List[Tuple[int, int, int]] = []
    for gi in live_gis:
        op, a, b = ng[gi]
        na, nb = o2n[a], o2n[b]
        o2n[8 + gi] = 8 + len(fg)
        fg.append((op, na, nb) if na <= nb else (op, nb, na))
    return fg, [o2n[o] for o in nouts]


def write_sbox_slp(path: Path, gates: Sequence[Tuple[int, int, int]], outputs: Sequence[int], comment: str = "") -> None:
    def wn(w: int) -> str:
        return f"x{w}" if w < 8 else f"t{w - 8}"

    lines = ([f"# {comment}"] if comment else [])
    for gi, (op, a, b) in enumerate(gates):
        lines.append(f"t{gi} = {wn(a)} {OP_NAMES[op]} {wn(b)}")
    for oi, ow in enumerate(outputs):
        lines.append(f"y{oi} = {wn(ow)}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def write_sbox_ncff(
    path: Path,
    sbox_name: str,
    table: Sequence[int],
    gates: Sequence[Tuple[int, int, int]],
    outputs: Sequence[int],
    provenance: str = "BoolHyperFlux",
) -> dict:
    gates, outputs = compact_sbox(table, gates, outputs)
    ok, m = verify_sbox(table, gates, outputs)
    assert ok and m["dead"] == 0, f"Invalid S-box circuit: {m}"
    g_cnt = m["G"]
    gds = [0] * (8 + g_cnt)
    for gi, (_, a, b) in enumerate(gates):
        gds[8 + gi] = max(gds[a], gds[b]) + 1

    wire_name: Dict[int, str] = {i: f"U{i}" for i in range(8)}
    gate_out: Dict[int, int] = {}
    alias_outs: List[Tuple[int, int]] = []
    for oi, ow in enumerate(outputs):
        if ow >= 8 and (ow - 8) not in gate_out:
            gate_out[ow - 8] = oi
        else:
            alias_outs.append((oi, ow))
    order = sorted(range(g_cnt), key=lambda gi: (gds[8 + gi], gi))
    t_idx = 0
    for gi in order:
        if gi in gate_out:
            wire_name[8 + gi] = f"S{gate_out[gi]}"
        else:
            t_idx += 1
            wire_name[8 + gi] = f"t{t_idx}"

    cname = f"{sbox_name}-a{m['A']}-ad{m['AD']}-g{m['G']}-gd{m['GD']}-xx{m['XOR']+m['XNOR']}-{m['XNOR']}"
    per_lvl = [0] * m["GD"]
    for gi in order:
        per_lvl[gds[8 + gi] - 1] += 1

    lines = [
        "%NCFF-0.1-2026 (NIST Circuit File Format)",
        "",
        "## File source",
        f"  % Found by: {provenance}",
        "",
        "## Index of circuits (circuitName numOutputs numInputs)",
        f"  % {cname} 8 8   % {sbox_name}; 8-bit S-box; zero-NOT {{AND, XOR, XNOR}}",
        "",
        "## Circuit",
        f"begin circuit {cname}",
        "",
        f"  % Tally of gates ({g_cnt}): {m['A']} AND; {m['XOR']} XOR; {m['XNOR']} XNOR; 0 NOT",
        f"  % Multiplicative depth {m['AD']}",
        f"  % Gate depth {m['GD']}",
        f"  % Gates per gate level: {' '.join(str(x) for x in per_lvl)}",
        "",
        "Inputs: U0:U7",
        "Outputs: S0:S7",
        f"Internal: t1:t{t_idx}",
        "GateSyntax: GateName Output Inputs",
        "",
        "begin SLP",
    ]
    cur_l = 0
    for gi in order:
        lvl = gds[8 + gi]
        if lvl != cur_l:
            cur_l = lvl
            lines.append(f"%%%%%%%%%%%%%%%%%%%%%%%% Gate level {lvl}")
        op, a, b = gates[gi]
        lines.append(f"{OP_NAMES[op]} {wire_name[8 + gi]} {wire_name[a]} {wire_name[b]}")
    for oi, ow in alias_outs:
        lines.append(f"COPY S{oi} {wire_name[ow]}")
    lines += ["end SLP", f"end circuit {cname}", ""]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    return m
