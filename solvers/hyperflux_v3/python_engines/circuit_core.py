"""Core zero-trust circuit I/O, verification, pruning, and CPU-aware helpers
for algo_breakthrough_lab (100% isolated, read-only access to external repos).
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

ROOT = Path(r"C:\SCIENCE\crypto_circuit_record")
LAB_ROOT = ROOT / "algo_breakthrough_lab"
V9_REPO = ROOT / "joe_collab" / "v3_pingpong_goal" / "xor-circuit-research-v9"
V3_FRONTIER = ROOT / "joe_collab" / "v3_pingpong_goal" / "live_frontier"
INDEP_VERIFIER = ROOT / "scripts" / "verify_circuit_independent.py"
GITHUB_SPECS = ROOT / "github_repo" / "specs"
PY_VENV_ROOT = ROOT / ".venv" / "Scripts" / "python.exe"
PY_MSYS312 = Path(r"C:\msys64\ucrt64\bin\python3.12.exe")

MASK256 = (1 << 256) - 1


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_matrix_file(mat_path: Path) -> Tuple[int, int, List[int]]:
    """Return (n_cols, m_rows, rows_bitmasks) where bit j of row i is M[i, j]."""
    lines = [
        ln.strip()
        for ln in mat_path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith(("#", "%"))
    ]
    idx = 0
    if lines[0] == "1":
        idx = 1
    toks0 = lines[idx].replace("[", "").replace("]", "").replace(",", " ").split()
    if len(toks0) == 2 and all(t.isdigit() for t in toks0) and int(toks0[0]) >= 1:
        m_rows, n_cols = int(toks0[0]), int(toks0[1])
        data_lines = lines[idx + 1 : idx + 1 + m_rows]
    else:
        data_lines = lines[idx:]
        m_rows = len(data_lines)
        n_cols = len(toks0[0]) if len(toks0) == 1 else len(toks0)
    rows: List[int] = []
    for rline in data_lines:
        clean = rline.replace("[", "").replace("]", "").replace(",", " ").strip()
        toks = clean.split()
        if len(toks) == 1 and len(toks[0]) == n_cols:
            bits = toks[0]
        else:
            bits = "".join(toks)
        if len(bits) != n_cols:
            raise ValueError(f"Row width mismatch in {mat_path}: {len(bits)} != {n_cols}")
        mask = 0
        for j, ch in enumerate(bits):
            if ch == "1":
                mask |= 1 << j
        rows.append(mask)
    return n_cols, m_rows, rows


def write_matrix_file(mat_path: Path, n_cols: int, rows: Sequence[int], nist_header: bool = True) -> None:
    mat_path.parent.mkdir(parents=True, exist_ok=True)
    out = (["1"] if nist_header else []) + [f"{len(rows)} {n_cols}"]
    for mask in rows:
        out.append(" ".join("1" if (mask >> j) & 1 else "0" for j in range(n_cols)))
    mat_path.write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


def transpose_matrix(n_cols: int, rows: Sequence[int]) -> Tuple[int, List[int]]:
    """Return (m_rows_as_new_cols, transposed_rows_of_len_n_cols)."""
    m_rows = len(rows)
    t_rows = [0] * n_cols
    for i, mask in enumerate(rows):
        m = mask
        while m:
            lsb = m & -m
            j = lsb.bit_length() - 1
            t_rows[j] |= 1 << i
            m ^= lsb
    return m_rows, t_rows


def matrix_path_for_map(map_name: str) -> Path:
    p = V9_REPO / "circuits" / map_name / f"{map_name}.mat.txt"
    if p.is_file():
        return p
    alt = {
        "kuznyechik-l-step": GITHUB_SPECS / "kuznyechik_l_step.mat.txt",
        "aes-mc-invmc-combined": GITHUB_SPECS / "aes_mix_invmix_combined.mat.txt",
    }
    if map_name in alt and alt[map_name].is_file():
        return alt[map_name]
    raise FileNotFoundError(f"Matrix not found for {map_name}")


def _expand_ncff_range(tok: str) -> List[str]:
    if ":" not in tok:
        return [tok]
    left, right = tok.split(":", 1)
    ml = re.fullmatch(r"([A-Za-z_]+)(\d+)", left)
    mr = re.fullmatch(r"([A-Za-z_]+)(\d+)", right)
    if not ml or not mr or ml.group(1) != mr.group(1):
        raise ValueError(f"Invalid range token: {tok}")
    a, b = int(ml.group(2)), int(mr.group(2))
    step = 1 if b >= a else -1
    return [f"{ml.group(1)}{k}" for k in range(a, b + step, step)]


def load_linear_circuit(path: Path, n_in: int, m_out: int) -> Tuple[List[Tuple[int, int]], List[int]]:
    """Load linear XOR circuit from .slp, .circ.txt (%NCFF), or XORFlux .json."""
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".json":
        obj = json.loads(text)
        gates = [(int(a), int(b)) for a, b in obj["gates"]]
        outputs = [int(o) for o in obj["outputs"]]
        return gates, outputs

    if "%NCFF" in text[:200] or "begin SLP" in text:
        in_names: List[str] = []
        out_names: List[str] = []
        in_slp = False
        wire_id: Dict[str, int] = {}
        gates: List[Tuple[int, int]] = []
        for raw in text.splitlines():
            line = raw.split("%", 1)[0].strip()
            if not line:
                continue
            if line.startswith("Inputs:"):
                for tok in line.split(":", 1)[1].split():
                    in_names.extend(_expand_ncff_range(tok))
                for idx, nm in enumerate(in_names):
                    wire_id[nm] = idx
                continue
            if line.startswith("Outputs:"):
                for tok in line.split(":", 1)[1].split():
                    out_names.extend(_expand_ncff_range(tok))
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
            op = toks[0].upper()
            if op == "XOR" and len(toks) == 4:
                lhs, sa, sb = toks[1], toks[2], toks[3]
                a, b = wire_id[sa], wire_id[sb]
                wid = len(in_names) + len(gates)
                gates.append((a, b))
                wire_id[lhs] = wid
            elif op in ("COPY", "ALIAS", "BUF") and len(toks) == 3:
                wire_id[toks[1]] = wire_id[toks[2]]
            else:
                raise ValueError(f"Unsupported NCFF linear gate line in {path}: {line}")
        if not in_names:
            raise ValueError(f"Missing Inputs: in {path}")
        if len(in_names) != n_in or len(out_names) != m_out:
            raise ValueError(f"Dim mismatch in {path}: ({len(out_names)}x{len(in_names)}) != ({m_out}x{n_in})")
        outputs = [wire_id[nm] for nm in out_names]
        return gates, outputs

    # Plain .slp format
    wire_id = {f"x{i}": i for i in range(n_in)}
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
        if "^" in rhs or " XOR " in rhs:
            sep = "^" if "^" in rhs else "XOR"
            sa, sb = [p.strip() for p in rhs.split(sep, 1)]
            a, b = wire_id[sa], wire_id[sb]
            wid = n_in + len(gates)
            gates.append((a, b))
            wire_id[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
        else:
            wid = wire_id[rhs]
            wire_id[lhs] = wid
            if lhs.startswith("y") and lhs[1:].isdigit():
                out_map[int(lhs[1:])] = wid
    outputs = [out_map[i] for i in range(m_out)]
    return gates, outputs


def prune_dead_linear(
    n_in: int, gates: Sequence[Tuple[int, int]], outputs: Sequence[int]
) -> Tuple[List[Tuple[int, int]], List[int]]:
    """Deduplicate identical masks (keeping shallowest) + dead-code elimination + level sort."""
    total = n_in + len(gates)
    vals = [0] * total
    depths = [0] * total
    for i in range(n_in):
        vals[i] = 1 << i
    best_mask: Dict[int, Tuple[int, int]] = {1 << i: (0, i) for i in range(n_in)}
    remap = list(range(total))
    new_gates: List[Tuple[int, int]] = []
    new_vals = [1 << i for i in range(n_in)]
    new_depths = [0] * n_in
    for gi, (a, b) in enumerate(gates):
        ra, rb = remap[a], remap[b]
        v = new_vals[ra] ^ new_vals[rb]
        d = (new_depths[ra] if new_depths[ra] > new_depths[rb] else new_depths[rb]) + 1
        if v == 0:
            remap[n_in + gi] = -1
            continue
        prev = best_mask.get(v)
        if prev is not None and prev[0] <= d:
            remap[n_in + gi] = prev[1]
        else:
            wid = n_in + len(new_gates)
            new_gates.append((ra, rb) if ra < rb else (rb, ra))
            new_vals.append(v)
            new_depths.append(d)
            best_mask[v] = (d, wid)
            remap[n_in + gi] = wid
    new_outs = [remap[o] for o in outputs]
    # Live mark
    used = [False] * (n_in + len(new_gates))
    stack = [o for o in new_outs if o >= 0]
    for o in stack:
        used[o] = True
    while stack:
        u = stack.pop()
        if u >= n_in:
            a, b = new_gates[u - n_in]
            if not used[a]:
                used[a] = True
                stack.append(a)
            if not used[b]:
                used[b] = True
                stack.append(b)
    # Level-ordered compact
    live_gis = [gi for gi in range(len(new_gates)) if used[n_in + gi]]
    live_gis.sort(key=lambda gi: (new_depths[n_in + gi], gi))
    o2n = list(range(n_in)) + [-1] * len(new_gates)
    final_gates: List[Tuple[int, int]] = []
    for gi in live_gis:
        a, b = new_gates[gi]
        na, nb = o2n[a], o2n[b]
        o2n[n_in + gi] = n_in + len(final_gates)
        final_gates.append((na, nb) if na < nb else (nb, na))
    final_outs = [o2n[o] for o in new_outs]
    return final_gates, final_outs


def verify_linear(
    n_in: int, rows: Sequence[int], gates: Sequence[Tuple[int, int]], outputs: Sequence[int]
) -> Tuple[bool, int, int, int, str]:
    """Return (ok, n_gates, depth, dead_gates, msg)."""
    total = n_in + len(gates)
    vals = [0] * total
    depths = [0] * total
    for i in range(n_in):
        vals[i] = 1 << i
    for gi, (a, b) in enumerate(gates):
        w = n_in + gi
        if a < 0 or b < 0 or a >= w or b >= w or a == b:
            return False, len(gates), 999, 0, f"Invalid gate {gi}: ({a},{b})"
        vals[w] = vals[a] ^ vals[b]
        depths[w] = (depths[a] if depths[a] > depths[b] else depths[b]) + 1
    if len(outputs) != len(rows):
        return False, len(gates), 999, 0, f"Output count {len(outputs)} != {len(rows)}"
    max_d = 0
    for oi, ow in enumerate(outputs):
        if ow < 0 or ow >= total:
            return False, len(gates), 999, 0, f"Output {oi} wire {ow} out of range"
        if vals[ow] != rows[oi]:
            return False, len(gates), 999, 0, f"Row {oi} mismatch"
        if depths[ow] > max_d:
            max_d = depths[ow]
    # Count dead gates
    used = [False] * total
    stack = list(outputs)
    for o in outputs:
        used[o] = True
    while stack:
        u = stack.pop()
        if u >= n_in:
            a, b = gates[u - n_in]
            if not used[a]:
                used[a] = True
                stack.append(a)
            if not used[b]:
                used[b] = True
                stack.append(b)
    dead = sum(1 for gi in range(len(gates)) if not used[n_in + gi])
    return True, len(gates), max_d, dead, "PASS"


def write_linear_slp(
    path: Path, n_in: int, gates: Sequence[Tuple[int, int]], outputs: Sequence[int], comment: str = ""
) -> None:
    def wn(w: int) -> str:
        return f"x{w}" if w < n_in else f"t{w - n_in}"

    lines: List[str] = []
    if comment:
        lines.append(f"# {comment}")
    for gi, (a, b) in enumerate(gates):
        lines.append(f"t{gi} = {wn(a)} ^ {wn(b)}")
    for oi, ow in enumerate(outputs):
        lines.append(f"y{oi} = {wn(ow)}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def write_linear_ncff(
    path: Path,
    map_name: str,
    n_in: int,
    rows: Sequence[int],
    gates: Sequence[Tuple[int, int]],
    outputs: Sequence[int],
    provenance: str = "algo_breakthrough_lab",
) -> None:
    """Write NIST %NCFF-0.1-2026 .circ.txt compatible with Joe's circuits/check.py."""
    gates, outputs = prune_dead_linear(n_in, gates, outputs)
    ok, g_cnt, depth, dead, msg = verify_linear(n_in, rows, gates, outputs)
    if not ok or dead != 0:
        raise ValueError(f"Refusing to write invalid circuit: {msg} dead={dead}")
    m_out = len(rows)
    cname = f"{map_name}-xor{g_cnt}-depth{depth}"

    # Assign wire names: outputs that are distinct gate wires get y{oi}; shared outputs or input outputs handled cleanly
    depths = [0] * (n_in + g_cnt)
    for gi, (a, b) in enumerate(gates):
        depths[n_in + gi] = max(depths[a], depths[b]) + 1

    # Map wire -> primary name; if an output is a gate not already named y*, name that gate y{oi}
    wire_to_name: Dict[int, str] = {i: f"x{i}" for i in range(n_in)}
    gate_is_out: Dict[int, int] = {}
    alias_outs: List[Tuple[int, int]] = []
    for oi, ow in enumerate(outputs):
        if ow >= n_in and (ow - n_in) not in gate_is_out:
            gate_is_out[ow - n_in] = oi
        else:
            alias_outs.append((oi, ow))

    # Order gates by level
    order = sorted(range(g_cnt), key=lambda gi: (depths[n_in + gi], gi))
    t_idx = 0
    for gi in order:
        if gi in gate_is_out:
            wire_to_name[n_in + gi] = f"y{gate_is_out[gi]}"
        else:
            t_idx += 1
            wire_to_name[n_in + gi] = f"t{t_idx}"

    per_level = [0] * depth
    for gi in order:
        per_level[depths[n_in + gi] - 1] += 1

    lines = [
        "%NCFF-0.1-2026 (NIST Circuit File Format)",
        "",
        "## File source",
        f"  % Found by: {provenance}",
        "",
        "## Index of circuits (circuitName numOutputs numInputs)",
        f"  % {cname} {m_out} {n_in}   % {map_name}; {m_out}x{n_in} bit matrix; 2-input XOR basis",
        "",
        "## Circuit",
        f"begin circuit {cname}",
        "",
        f"  % Description: y = A.x with A in {map_name}.mat.txt (row i = y_i, column j = x_j)",
        f"  % Tally of variables ({n_in + m_out + t_idx}): {n_in} inputs; {m_out} outputs; {t_idx} intermediates",
        f"  % Tally of gates ({g_cnt}): {g_cnt} XOR",
        f"  % Gate depth {depth}",
        f"  % Gates per gate level: {' '.join(str(x) for x in per_level)}",
        "",
        f"Inputs: x0:x{n_in - 1}",
        f"Outputs: y0:y{m_out - 1}",
    ]
    if t_idx > 0:
        lines.append(f"Internal: t1:t{t_idx}")
    lines += ["GateSyntax: GateName Output Inputs", "", "begin SLP"]
    cur_lvl = 0
    for gi in order:
        lvl = depths[n_in + gi]
        if lvl != cur_lvl:
            cur_lvl = lvl
            lines.append(f"%%%%%%%%%%%%%%%%%%%%%%%% Gate level {lvl}")
        a, b = gates[gi]
        lines.append(f"XOR {wire_to_name[n_in + gi]} {wire_to_name[a]} {wire_to_name[b]}")
    for oi, ow in alias_outs:
        lines.append(f"COPY y{oi} {wire_to_name[ow]}")
    lines += ["end SLP", f"end circuit {cname}", ""]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def run_joe_linear_check(circ_txt: Path, mat_path: Path) -> Tuple[bool, str]:
    """Run Joe's independent circuits/check.py on a .circ.txt + .mat.txt."""
    py = str(PY_MSYS312) if PY_MSYS312.is_file() else sys.executable
    cmd = [py, str(V9_REPO / "circuits" / "check.py"), str(circ_txt)]
    # check.py expects matrix in parent folder or via repo structure; fallback to xorflux9.core.circuit if needed
    r = subprocess.run(cmd, cwd=str(V9_REPO), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return r.returncode == 0, r.stdout.strip()


def run_independent_verifier(
    mode: str,
    spec_path: Path,
    circuit_path: Path,
    claimed_gates: int,
    claimed_depth: int,
    claimed_and: Optional[int] = None,
    claimed_ad: Optional[int] = None,
    tamper: bool = False,
) -> Tuple[bool, str]:
    py = str(PY_VENV_ROOT) if PY_VENV_ROOT.is_file() else sys.executable
    use_spec = spec_path
    if mode != "sbox" and spec_path.is_file():
        # Strip NIST "m n" header line into a clean raw 0/1 matrix file for verify_circuit_independent.py!
        n_in, m_out, rows = parse_matrix_file(spec_path)
        raw_dir = LAB_ROOT / "bench" / "_raw_mats"
        raw_dir.mkdir(parents=True, exist_ok=True)
        raw_p = raw_dir / f"{spec_path.stem}_raw.txt"
        if not raw_p.exists():
            write_matrix_file(raw_p, n_in, rows, nist_header=False)
        use_spec = raw_p
    cmd = [
        py,
        str(INDEP_VERIFIER),
        "--mode",
        mode,
        "--spec",
        str(use_spec),
        "--circuit",
        str(circuit_path),
        "--claimed-gates",
        str(claimed_gates),
        "--claimed-depth",
        str(claimed_depth),
    ]
    if claimed_and is not None:
        cmd += ["--claimed-and", str(claimed_and)]
    if claimed_ad is not None:
        cmd += ["--claimed-ad", str(claimed_ad)]
    if tamper:
        cmd.append("--tamper-test")
    r = subprocess.run(cmd, cwd=str(ROOT), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return r.returncode == 0, r.stdout.strip()


def recommended_threads(max_busy: int = 4, max_idle: int = 20) -> Tuple[int, float]:
    """Check current CPU usage; stay gentle (2..4 threads) while other agent runs."""
    try:
        out = subprocess.check_output(
            [
                "powershell",
                "-NoProfile",
                "-Command",
                "(Get-Counter '\\Processor(_Total)\\% Processor Time').CounterSamples.CookedValue",
            ],
            text=True,
            timeout=5,
        ).strip()
        cpu = float(out.replace(",", "."))
    except Exception:
        cpu = 95.0
    if cpu > 70.0:
        return max_busy, cpu
    if cpu > 40.0:
        return max(max_busy, 8), cpu
    return max_idle, cpu
