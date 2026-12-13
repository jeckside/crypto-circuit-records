#!/usr/bin/env python3
"""
Engine 3: Parallel Exact CDCL SAT (CaDiCaL195 via python-sat) Window Resynthesizer.
Supports:
  1. g-XOR & low-depth g-XOR sliding/cone/hub windows (w -> w-1, w-2):
     Projects active basis B and targets T onto span(B) of reduced rank r <= 20,
     making CNF size independent of matrix dimension m (works on 128x128 Kuznyechik!).
  2. s-XOR (Zero-Ancilla Quantum CNOT) commutation-clustered windows (w -> w-1, w-2):
     Extracts r x r active invertible submatrix W (r <= 12) and encodes exact CNOT synthesis
     with non-cancellation and commuting-pair lexicographical symmetry breaking.
  3. Exact Base-Block SAT solver for small matrices (e.g. Camellia P8 8x8, ARIA-16 cones).
  4. Logs SAT improvements and UNSAT certificates (for Saturation Rule D).
"""
import argparse
import concurrent.futures
import json
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from pysat.solvers import Cadical195

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_slp_independent import (
    eval_gxor_matrix,
    eval_sxor_matrix,
    load_matrix,
    parse_gxor_circuit,
    parse_sxor_circuit,
)


# ---------------------------------------------------------------------------
# GF(2) Quotient / Rank Projection (reduces m=128 down to r <= 20!)
# ---------------------------------------------------------------------------
def project_to_basis(basis_vecs: List[int], target_vecs: List[int]) -> Tuple[int, List[int], List[int]]:
    """
    Finds an independent GF(2) basis of `basis_vecs` of dimension r, and expresses
    every vector in `basis_vecs` and `target_vecs` in r-bit coordinates.
    Returns (r, proj_basis, proj_targets).
    """
    # Build reduced row echelon form tracking pivot bit positions
    pivots: List[Tuple[int, int, int]] = []  # (pivot_bit, reduced_vec, coord_mask)
    for v in basis_vecs:
        cur = v
        coords = 0
        for idx, (pb, pvec, _) in enumerate(pivots):
            if (cur >> pb) & 1:
                cur ^= pvec
                coords |= (1 << idx)
        if cur != 0:
            pb = (cur & -cur).bit_length() - 1
            pivots.append((pb, cur, 1 << len(pivots)))

    r = len(pivots)

    def express(vec: int) -> Optional[int]:
        cur = vec
        coords = 0
        for idx, (pb, pvec, _) in enumerate(pivots):
            if (cur >> pb) & 1:
                cur ^= pvec
                coords |= (1 << idx)
        if cur != 0:
            return None
        return coords

    proj_b = []
    for v in basis_vecs:
        c = express(v)
        assert c is not None
        proj_b.append(c)
    proj_t = []
    for t in target_vecs:
        c = express(t)
        if c is None:
            raise ValueError("Target not in span(basis)!")
        proj_t.append(c)
    return r, proj_b, proj_t


# ---------------------------------------------------------------------------
# CNF Helpers
# ---------------------------------------------------------------------------
class VarPool:
    def __init__(self):
        self.n = 0

    def new(self) -> int:
        self.n += 1
        return self.n

    def new_arr(self, k: int) -> List[int]:
        base = self.n + 1
        self.n += k
        return list(range(base, base + k))


def add_exactly_one(clauses: List[List[int]], lits: List[int], vp: VarPool):
    # At least one
    clauses.append(list(lits))
    k = len(lits)
    if k <= 6:
        for i in range(k):
            for j in range(i + 1, k):
                clauses.append([-lits[i], -lits[j]])
    else:
        # Sinz sequential counter AMO (linear size!)
        s = vp.new_arr(k - 1)
        clauses.append([-lits[0], s[0]])
        for i in range(1, k - 1):
            clauses.append([-lits[i], s[i]])
            clauses.append([-s[i - 1], s[i]])
            clauses.append([-lits[i], -s[i - 1]])
        clauses.append([-lits[k - 1], -s[k - 2]])


def add_xor2_eq(clauses: List[List[int]], z: int, a: int, b: int):
    """z <-> (a ^ b)"""
    clauses.append([-z, -a, -b])
    clauses.append([-z, a, b])
    clauses.append([z, -a, b])
    clauses.append([z, a, -b])


# ---------------------------------------------------------------------------
# Exact SAT Solver for g-XOR Window: Can `targets` be computed from `basis` in `k` XOR2 gates?
# ---------------------------------------------------------------------------
def sat_solve_gxor_window(
    basis_vecs: List[int],
    basis_deps: List[int],
    target_vecs: List[int],
    k_gates: int,
    max_depth: Optional[int],
    timeout_sec: float = 15.0,
    target_max_deps: Optional[List[int]] = None,
) -> Tuple[str, Optional[Tuple[List[Tuple[int, int]], List[int]]]]:
    """
    Returns ("SAT", (gates, out_indices)), ("UNSAT", None), or ("TIMEOUT", None).
    Supports per-target allowed depths `target_max_deps` so middle windows strictly preserve global depth!
    """
    r, pb, pt = project_to_basis(basis_vecs, target_vecs)
    s = len(pb)
    q = len(pt)
    if r == 0 or q == 0:
        return "UNSAT", None

    vp = VarPool()
    clauses: List[List[int]] = []

    # Wire value variables V[w][d] for w in 0..(s + k_gates - 1), d in 0..r-1
    V: List[List[int]] = [vp.new_arr(r) for _ in range(s + k_gates)]
    # Fix basis wire values
    for w in range(s):
        for d in range(r):
            bit = (pb[w] >> d) & 1
            clauses.append([V[w][d] if bit else -V[w][d]])

    # Optional depth variables: dep[w][l] = True iff depth(w) <= l, for l in 0..D
    D = max_depth
    if D is None and target_max_deps is not None:
        D = max(target_max_deps)
    dep_vars: Optional[List[List[int]]] = None
    if D is not None:
        dep_vars = [vp.new_arr(D + 1) for _ in range(s + k_gates)]
        for w in range(s):
            bd = basis_deps[w]
            for l in range(D + 1):
                clauses.append([dep_vars[w][l] if bd <= l else -dep_vars[w][l]])

    # Gate selector variables L[i][j], R[i][j] for gate i in 0..k_gates-1, j in 0..(s + i - 1)
    L_vars: List[List[int]] = []
    R_vars: List[List[int]] = []

    for i in range(k_gates):
        avail = s + i
        l_arr = vp.new_arr(avail)
        r_arr = vp.new_arr(avail)
        L_vars.append(l_arr)
        R_vars.append(r_arr)

        add_exactly_one(clauses, l_arr, vp)
        add_exactly_one(clauses, r_arr, vp)

        # Strict symmetry breaking: left < right (also prevents a == b!)
        clauses.append([-r_arr[0]])
        clauses.append([-l_arr[avail - 1]])
        pref_l = vp.new_arr(avail)
        clauses.append([-l_arr[0], pref_l[0]])
        clauses.append([l_arr[0], -pref_l[0]])
        for j in range(1, avail):
            clauses.append([-pref_l[j - 1], pref_l[j]])
            clauses.append([-l_arr[j], pref_l[j]])
            clauses.append([-pref_l[j], pref_l[j - 1], l_arr[j]])
            clauses.append([-r_arr[j], pref_l[j - 1]])

        # Value selection: lv[d], rv[d]
        lv = vp.new_arr(r)
        rv = vp.new_arr(r)
        for j in range(avail):
            lj = l_arr[j]
            rj = r_arr[j]
            for d in range(r):
                clauses.append([-lj, -V[j][d], lv[d]])
                clauses.append([-lj, V[j][d], -lv[d]])
                clauses.append([-rj, -V[j][d], rv[d]])
                clauses.append([-rj, V[j][d], -rv[d]])
        # Gate XOR: V[s+i][d] <-> (lv[d] ^ rv[d])
        wi = s + i
        for d in range(r):
            add_xor2_eq(clauses, V[wi][d], lv[d], rv[d])

        # Depth propagation if D is set
        if D is not None and dep_vars is not None:
            clauses.append([-dep_vars[wi][0]])  # gate has depth >= 1
            for l in range(1, D + 1):
                clauses.append([-dep_vars[wi][l - 1], dep_vars[wi][l]])
                for j in range(avail):
                    clauses.append([-dep_vars[wi][l], -l_arr[j], dep_vars[j][l - 1]])
                    clauses.append([-dep_vars[wi][l], -r_arr[j], dep_vars[j][l - 1]])
            clauses.append([dep_vars[wi][D]])

    # Target matching: every target p must match some wire j in 0..(s + k_gates - 1) within its allowed depth!
    O_vars: List[List[int]] = []
    for p in range(q):
        o_arr = vp.new_arr(s + k_gates)
        O_vars.append(o_arr)
        clauses.append(o_arr)  # at least one wire realizes target p
        tv = pt[p]
        t_cap = target_max_deps[p] if target_max_deps is not None else D
        for j in range(s + k_gates):
            for d in range(r):
                bit = (tv >> d) & 1
                clauses.append([-o_arr[j], V[j][d] if bit else -V[j][d]])
            if D is not None and dep_vars is not None and t_cap is not None:
                eff_cap = min(D, max(0, t_cap))
                clauses.append([-o_arr[j], dep_vars[j][eff_cap]])

    # Solve with CaDiCaL195 and wall-clock interrupt timer
    with Cadical195(bootstrap_with=clauses) as solver:
        timed_out = [False]
        import threading

        def _interrupt():
            timed_out[0] = True
            solver.interrupt()

        timer = threading.Timer(timeout_sec, _interrupt)
        timer.start()
        try:
            sat = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()

        if sat is None or timed_out[0]:
            return "TIMEOUT", None
        if not sat:
            return "UNSAT", None

        model = set(solver.get_model())
        gates_out: List[Tuple[int, int]] = []
        for i in range(k_gates):
            la = next(j for j, v in enumerate(L_vars[i]) if v in model)
            ra = next(j for j, v in enumerate(R_vars[i]) if v in model)
            gates_out.append((la, ra))
        outs: List[int] = []
        for p in range(q):
            oj = next(j for j, v in enumerate(O_vars[p]) if v in model)
            outs.append(oj)
        return "SAT", (gates_out, outs)


# ---------------------------------------------------------------------------
# Exact SAT Solver for s-XOR (Zero-Ancilla CNOT) Window: r x r matrix W in k CNOTs
# ---------------------------------------------------------------------------
def sat_solve_sxor_window(
    w_rows: List[int],
    r: int,
    k_cnots: int,
    allow_perm: bool = False,
    timeout_sec: float = 15.0,
) -> Tuple[str, Optional[List[Tuple[int, int]]]]:
    """
    Encodes exact synthesis of invertible r x r matrix W (given by r-bit row masks w_rows)
    in k_cnots CNOT gates (t, c): row[t] ^= row[c].
    """
    vp = VarPool()
    clauses: List[List[int]] = []

    # State matrices S[step][row][col] for step = 0..k_cnots
    S = [[[vp.new() for _ in range(r)] for _ in range(r)] for _ in range(k_cnots + 1)]
    # Initial state = I_r
    for i in range(r):
        for j in range(r):
            clauses.append([S[0][i][j] if i == j else -S[0][i][j]])

    C_vars = []  # control one-hot per step
    A_vars = []  # target one-hot per step

    for step in range(1, k_cnots + 1):
        c_arr = vp.new_arr(r)
        a_arr = vp.new_arr(r)
        C_vars.append(c_arr)
        A_vars.append(a_arr)
        add_exactly_one(clauses, c_arr, vp)
        add_exactly_one(clauses, a_arr, vp)
        # control != target
        for i in range(r):
            clauses.append([-c_arr[i], -a_arr[i]])

        # cv[j] = bit j of control row at step-1
        cv = vp.new_arr(r)
        for c in range(r):
            for j in range(r):
                clauses.append([-c_arr[c], -S[step - 1][c][j], cv[j]])
                clauses.append([-c_arr[c], S[step - 1][c][j], -cv[j]])

        # Row transition
        for i in range(r):
            for j in range(r):
                prev = S[step - 1][i][j]
                curr = S[step][i][j]
                # If not target: curr <-> prev
                clauses.append([a_arr[i], -prev, curr])
                clauses.append([a_arr[i], prev, -curr])
                # If target: curr <-> (prev ^ cv[j])
                clauses.append([-a_arr[i], -curr, -prev, -cv[j]])
                clauses.append([-a_arr[i], -curr, prev, cv[j]])
                clauses.append([-a_arr[i], curr, -prev, cv[j]])
                clauses.append([-a_arr[i], curr, prev, -cv[j]])

        # Symmetry breaking between consecutive steps (step-1, step):
        if step >= 2:
            pc = C_vars[step - 2]
            pa = A_vars[step - 2]
            # 1) Never repeat identical gate: !(pa[t] & pc[c] & a[t] & c[c])
            for t in range(r):
                for c in range(r):
                    if t != c:
                        clauses.append([-pa[t], -pc[c], -a_arr[t], -c_arr[c]])
            # 2) If consecutive gates are on disjoint qubits (t1 != c2, t2 != c1, t1 != t2, c1 != c2),
            #    break commuting symmetry by requiring t1 < t2!
            for t1 in range(r):
                for t2 in range(t1):  # forbid t1 > t2 when commuting!
                    for c1 in range(r):
                        if c1 == t1 or c1 == t2:
                            continue
                        for c2 in range(r):
                            if c2 == t2 or c2 == t1:
                                continue
                            # t1 > t2 and t1 != c2 and t2 != c1 => they commute, forbid!
                            clauses.append([-pa[t1], -pc[c1], -a_arr[t2], -c_arr[c2]])

    # Final state S[k_cnots] == W (or P * W if allow_perm)
    if not allow_perm:
        for i in range(r):
            for j in range(r):
                bit = (w_rows[i] >> j) & 1
                clauses.append([S[k_cnots][i][j] if bit else -S[k_cnots][i][j]])
    else:
        P = [vp.new_arr(r) for _ in range(r)]  # P[i][w] = row i of W sits at wire w
        for i in range(r):
            add_exactly_one(clauses, P[i], vp)
        for w in range(r):
            add_exactly_one(clauses, [P[i][w] for i in range(r)], vp)
        for i in range(r):
            for w in range(r):
                for j in range(r):
                    bit = (w_rows[i] >> j) & 1
                    clauses.append([-P[i][w], S[k_cnots][w][j] if bit else -S[k_cnots][w][j]])

    with Cadical195(bootstrap_with=clauses) as solver:
        timed_out = [False]
        import threading

        def _interrupt():
            timed_out[0] = True
            solver.interrupt()

        timer = threading.Timer(timeout_sec, _interrupt)
        timer.start()
        try:
            sat = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()

        if sat is None or timed_out[0]:
            return "TIMEOUT", None
        if not sat:
            return "UNSAT", None

        model = set(solver.get_model())
        cnots = []
        for step in range(k_cnots):
            c = next(i for i, v in enumerate(C_vars[step]) if v in model)
            t = next(i for i, v in enumerate(A_vars[step]) if v in model)
            cnots.append((t, c))
        return "SAT", cnots


# ---------------------------------------------------------------------------
# Parallel Window Sweep Drivers
# ---------------------------------------------------------------------------
def _gxor_window_worker(args):
    idx, win_gates_indices, basis_vecs, basis_deps, target_vecs, max_depth, target_max_deps, timeout = args
    w = len(win_gates_indices)
    status, sol = sat_solve_gxor_window(basis_vecs, basis_deps, target_vecs, w - 1, max_depth, timeout, target_max_deps)
    if status == "SAT" and sol is not None:
        # Try w - 2 too!
        st2, sol2 = sat_solve_gxor_window(basis_vecs, basis_deps, target_vecs, w - 2, max_depth, timeout, target_max_deps)
        if st2 == "SAT" and sol2 is not None:
            return (idx, "SAT-2", sol2)
        return (idx, "SAT-1", sol)
    return (idx, status, None)


def _sxor_window_worker(args):
    idx, seq_snapshot, a, b, active_qubits, w_rows, allow_perm, timeout = args
    w = b - a
    r = len(active_qubits)
    status, sol = sat_solve_sxor_window(w_rows, r, w - 1, allow_perm, timeout)
    if status == "SAT" and sol is not None:
        st2, sol2 = sat_solve_sxor_window(w_rows, r, w - 2, allow_perm, timeout)
        if st2 == "SAT" and sol2 is not None:
            return (idx, seq_snapshot, a, b, active_qubits, "SAT-2", sol2)
        return (idx, seq_snapshot, a, b, active_qubits, "SAT-1", sol)
    return (idx, seq_snapshot, a, b, active_qubits, status, None)


def random_topological_reorder_gxor(n: int, gates: List[Tuple[int, int]], outputs: List[int], rng: random.Random):
    """Randomized Kahn's topological sort preserving exact semantics and depth."""
    g = len(gates)
    if g <= 2:
        return list(gates), list(outputs)
    succs = [[] for _ in range(g)]
    indeg = [0] * g
    for k, (a, b) in enumerate(gates):
        if a >= n:
            succs[a - n].append(k)
            indeg[k] += 1
        if b >= n and b != a:
            succs[b - n].append(k)
            indeg[k] += 1
    ready = [k for k in range(g) if indeg[k] == 0]
    old2new = {i: i for i in range(n)}
    new_gates = []
    while ready:
        pos = rng.randrange(len(ready))
        k = ready[pos]
        ready[pos] = ready[-1]
        ready.pop()
        a, b = gates[k]
        na, nb = old2new[a], old2new[b]
        old2new[n + k] = n + len(new_gates)
        new_gates.append((na, nb) if na < nb else (nb, na))
        for nx in succs[k]:
            indeg[nx] -= 1
            if indeg[nx] == 0:
                ready.append(nx)
    new_outs = [old2new[o] for o in outputs]
    return new_gates, new_outs


def compute_allowed_depths_gxor(n: int, gates: List[Tuple[int, int]], max_depth: Optional[int]) -> Optional[List[int]]:
    if max_depth is None:
        return None
    g = len(gates)
    allow = [max_depth] * (n + g)
    for k in range(g - 1, -1, -1):
        lim = max(0, allow[n + k] - 1)
        a, b = gates[k]
        if lim < allow[a]:
            allow[a] = lim
        if lim < allow[b]:
            allow[b] = lim
    return allow


def cnots_commute_py(g1: Tuple[int, int], g2: Tuple[int, int]) -> bool:
    return g1[0] != g2[1] and g2[0] != g1[1]


def cluster_sxor_window(cnots: List[Tuple[int, int]], n: int, start: int, win_size: int, max_q: int, rng: random.Random):
    """Bidirectionally bubbles non-active commuting CNOTs out of [start..span_end] to pack win_size gates onto <= max_q qubits!"""
    seq = list(cnots)
    length = len(seq)
    span_end = min(length, start + int(win_size * 1.6))
    active = set()
    for idx in range(start, span_end):
        t, c = seq[idx]
        if len(active) < max_q:
            active.add(t)
        if len(active) < max_q:
            active.add(c)
    # Bubble non-active LEFT
    left_end = start
    for idx in range(start, span_end):
        t, c = seq[idx]
        if t not in active and c not in active:
            cur = idx
            while cur > left_end and cnots_commute_py(seq[cur - 1], seq[cur]):
                seq[cur - 1], seq[cur] = seq[cur], seq[cur - 1]
                cur -= 1
            if cur == left_end:
                left_end += 1
    # Bubble non-active RIGHT
    right_start = span_end
    for idx in range(span_end - 1, left_end - 1, -1):
        t, c = seq[idx]
        if t not in active and c not in active:
            cur = idx
            while cur + 1 < right_start and cnots_commute_py(seq[cur], seq[cur + 1]):
                seq[cur], seq[cur + 1] = seq[cur + 1], seq[cur]
                cur += 1
            if cur + 1 == right_start:
                right_start -= 1
    a = left_end
    b = min(right_start, a + win_size)
    return seq, a, b


def extract_gxor_windows(
    n: int,
    gates: List[Tuple[int, int]],
    outputs: List[int],
    win_size: int,
    max_windows: int,
    max_depth: Optional[int] = None,
    seed: int = 42,
):
    """Extracts contiguous & cone windows of size `win_size` with minimal active basis and exact per-target allowed depths."""
    vals = [1 << i for i in range(n)]
    deps = [0] * n
    for a, b in gates:
        vals.append(vals[a] ^ vals[b])
        deps.append(1 + max(deps[a], deps[b]))
    allow = compute_allowed_depths_gxor(n, gates, max_depth)

    g = len(gates)
    windows = []
    step = max(1, (g - win_size) // max(1, max_windows)) if g > win_size else 1
    starts = list(range(0, max(1, g - win_size + 1), step))
    rng = random.Random(seed)
    rng.shuffle(starts)

    for start in starts[:max_windows]:
        end = min(g, start + win_size)
        if end - start < 4:
            continue
        win_wires = set(range(n + start, n + end))
        # Boundary outputs: wires in win_wires used by gates >= end OR in `outputs`
        needed_wires = set()
        for k in range(end, g):
            a, b = gates[k]
            if a in win_wires:
                needed_wires.add(a)
            if b in win_wires:
                needed_wires.add(b)
        for o in outputs:
            if o in win_wires:
                needed_wires.add(o)
        if not needed_wires:
            continue
        needed_list = sorted(needed_wires)

        # Active inputs: wires < n + start used by gates in [start..end)
        used_in = set()
        for k in range(start, end):
            a, b = gates[k]
            if a < n + start:
                used_in.add(a)
            if b < n + start:
                used_in.add(b)
        basis_wires = sorted(used_in)
        if len(basis_wires) > 22:
            continue
        t_max_deps = [allow[w] for w in needed_list] if allow is not None else None
        windows.append((
            start,
            end,
            basis_wires,
            needed_list,
            [vals[w] for w in basis_wires],
            [deps[w] for w in basis_wires],
            [vals[w] for w in needed_list],
            t_max_deps,
        ))
    return windows


def save_gxor_slp(path: Path, mat_name: str, n: int, gates: List[Tuple[int, int]], outputs: List[int]):
    _, depth = eval_gxor_matrix(n, gates, outputs)
    lines = [
        "# mode: gxor",
        f"# matrix: {mat_name}",
        f"# gates: {len(gates)}",
        f"# depth: {depth}",
    ]
    wname = lambda w: f"x{w}" if w < n else f"t{w - n}"
    for k, (a, b) in enumerate(gates):
        lines.append(f"t{k} = {wname(a)} ^ {wname(b)}")
    for i, o in enumerate(outputs):
        lines.append(f"y{i} = {wname(o)}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def save_sxor_slp(path: Path, mat_name: str, n: int, cnots: List[Tuple[int, int]], perm: List[int]):
    _, dag_d, qd = eval_sxor_matrix(n, cnots)
    lines = [
        "# mode: sxor",
        f"# matrix: {mat_name}",
        f"# gates: {len(cnots)}",
        f"# depth: {dag_d}",
        f"# qdepth: {qd}",
        f"# out_perm: {' '.join(map(str, perm))}",
    ]
    for t, c in cnots:
        lines.append(f"x[{t}] = x[{t}] ^ x[{c}]")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="Engine 3: Parallel CaDiCaL195 SAT Window Optimizer")
    ap.add_argument("--mode", required=True, choices=["gxor", "sxor", "exact-base"])
    ap.add_argument("--matrix", required=True, type=Path)
    ap.add_argument("--in", dest="in_path", type=Path, default=None)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--win-size", type=int, default=10)
    ap.add_argument("--max-windows", type=int, default=64)
    ap.add_argument("--max-depth", type=int, default=None)
    ap.add_argument("--allow-perm", action="store_true")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--timeout", type=float, default=12.0)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--cert-log", type=Path, default=None)
    args = ap.parse_args()

    m, n, target_rows = load_matrix(args.matrix)
    mat_name = args.matrix.stem

    if args.mode == "exact-base":
        # Exact synthesis of a small matrix (m <= 12) from scratch
        basis_vecs = [1 << i for i in range(n)]
        basis_deps = [0] * n
        for k in range(m, m * 4):
            t0 = time.time()
            st, sol = sat_solve_gxor_window(basis_vecs, basis_deps, target_rows, k, args.max_depth, args.timeout)
            print(f"  [exact-base] {mat_name} k={k} depth={args.max_depth} -> {st} ({time.time()-t0:.2f}s)")
            if st == "SAT" and sol is not None:
                gates, outs = sol
                save_gxor_slp(args.out, mat_name, n, gates, outs)
                return
        sys.exit(1)

    if args.mode == "gxor":
        gates, outputs, _ = parse_gxor_circuit(args.in_path, n, m)
        orig_g = len(gates)
        unsat_cnt = 0
        to_cnt = 0
        sat_cnt = 0

        for rd in range(args.rounds):
            # Alternate original topological order (rd=0) and randomized topological reorderings (rd>=1)
            # so sliding windows cut arbitrary connected sub-DAGs across the entire circuit!
            if rd > 0:
                gates, outputs = random_topological_reorder_gxor(n, gates, outputs, random.Random(300 + rd))
            wins = extract_gxor_windows(n, gates, outputs, args.win_size, args.max_windows, args.max_depth, seed=100 + rd)
            if not wins:
                break
            tasks = []
            for idx, (start, end, bw, nl, bv, bd, tv, tmd) in enumerate(wins):
                tasks.append((idx, list(range(start, end)), bv, bd, tv, args.max_depth, tmd, args.timeout))

            improved_this_round = False
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
                for idx, status, sol in ex.map(_gxor_window_worker, tasks):
                    if status == "UNSAT":
                        unsat_cnt += 1
                    elif status == "TIMEOUT":
                        to_cnt += 1
                    elif status.startswith("SAT") and sol is not None and not improved_this_round:
                        sat_cnt += 1
                        start, end, bw, nl, bv, bd, tv, tmd = wins[idx]
                        new_sub_gates, new_sub_outs = sol
                        # Splice replacement into full circuit!
                        prefix = gates[:start]
                        suffix = gates[end:]
                        s_len = len(bw)
                        k_new = len(new_sub_gates)

                        def map_local(u: int) -> int:
                            return bw[u] if u < s_len else (n + start + (u - s_len))

                        spliced_sub = [(map_local(a), map_local(b)) for (a, b) in new_sub_gates]
                        old_to_new: Dict[int, int] = {}
                        for i in range(n + start):
                            old_to_new[i] = i
                        for o_wire, loc_out in zip(nl, new_sub_outs):
                            old_to_new[o_wire] = map_local(loc_out)
                        delta = (end - start) - k_new
                        for k_old in range(end, len(gates)):
                            old_to_new[n + k_old] = n + k_old - delta

                        new_suffix = [(old_to_new[a], old_to_new[b]) for (a, b) in suffix]
                        new_gates = prefix + spliced_sub + new_suffix
                        new_outputs = [old_to_new[o] for o in outputs]
                        ev_rows, ev_d = eval_gxor_matrix(n, new_gates, new_outputs)
                        if ev_rows == target_rows and (args.max_depth is None or ev_d <= args.max_depth):
                            gates = new_gates
                            outputs = new_outputs
                            improved_this_round = True
                            print(f"  [SAT-gxor] rd={rd} window=[{start}:{end}] -> {status} | gates={len(gates)} depth={ev_d}")
                            break
            if not improved_this_round:
                break

        save_gxor_slp(args.out, mat_name, n, gates, outputs)
        _, final_d = eval_gxor_matrix(n, gates, outputs)
        summary = {"matrix": mat_name, "mode": "gxor", "orig_gates": orig_g, "final_gates": len(gates), "depth": final_d, "sat": sat_cnt, "unsat": unsat_cnt, "timeout": to_cnt}
        print(f"[SAT-gxor DONE] {mat_name} | {orig_g} -> {len(gates)}@{final_d} | SAT={sat_cnt} UNSAT={unsat_cnt} TO={to_cnt}")
        if args.cert_log:
            args.cert_log.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    else:
        cnots, perm, _ = parse_sxor_circuit(args.in_path, n)
        orig_g = len(cnots)
        unsat_cnt = 0
        to_cnt = 0
        sat_cnt = 0

        for rd in range(args.rounds):
            length = len(cnots)
            w = min(args.win_size, length)
            step = max(1, (length - w) // max(1, args.max_windows)) if length > w else 1
            starts = list(range(0, max(1, length - w + 1), step))
            rng_rd = random.Random(200 + rd)
            rng_rd.shuffle(starts)
            tasks = []
            for idx, a0 in enumerate(starts[:args.max_windows]):
                if rd % 2 == 0:
                    seq_use = cnots
                    a = a0
                    b = min(length, a + w)
                else:
                    # Bidirectional commutation-clustered window packing w gates onto <= 10 qubits!
                    seq_use, a, b = cluster_sxor_window(cnots, n, a0, w, 10, rng_rd)
                if b - a < 4:
                    continue
                win = seq_use[a:b]
                aq = sorted({q for tc in win for q in tc})
                if len(aq) > 12 or len(aq) < 2:
                    continue
                q2l = {q: i for i, q in enumerate(aq)}
                r = len(aq)
                w_rows = [1 << i for i in range(r)]
                for t, c in win:
                    w_rows[q2l[t]] ^= w_rows[q2l[c]]
                is_tail = (b == length) and args.allow_perm
                tasks.append((idx, seq_use, a, b, aq, w_rows, is_tail, args.timeout))

            improved = False
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
                for idx, seq_use, a, b, aq, status, sol in ex.map(_sxor_window_worker, tasks):
                    if status == "UNSAT":
                        unsat_cnt += 1
                    elif status == "TIMEOUT":
                        to_cnt += 1
                    elif status.startswith("SAT") and sol is not None and not improved:
                        sat_cnt += 1
                        rep_global = [(aq[t], aq[c]) for (t, c) in sol]
                        cand = seq_use[:a] + rep_global + seq_use[b:]
                        wm, _, qd = eval_sxor_matrix(n, cand)
                        # Verify match
                        v2w = {v: i for i, v in enumerate(wm)}
                        if args.allow_perm and all(tr in v2w for tr in target_rows):
                            cnots = cand
                            perm = [v2w[tr] for tr in target_rows]
                            improved = True
                            print(f"  [SAT-sxor] rd={rd} window=[{a}:{b}] (r={len(aq)}) -> {status} | CNOT={len(cnots)} qdepth={qd}")
                            break
                        elif (not args.allow_perm) and wm == target_rows:
                            cnots = cand
                            perm = list(range(n))
                            improved = True
                            print(f"  [SAT-sxor] rd={rd} window=[{a}:{b}] (r={len(aq)}) -> {status} | CNOT={len(cnots)} qdepth={qd}")
                            break
            if not improved:
                break

        if perm is None:
            wm, _, _ = eval_sxor_matrix(n, cnots)
            v2w = {v: i for i, v in enumerate(wm)}
            perm = [v2w[tr] for tr in target_rows]
        save_sxor_slp(args.out, mat_name, n, cnots, perm)
        _, _, final_qd = eval_sxor_matrix(n, cnots)
        summary = {"matrix": mat_name, "mode": "sxor", "orig_gates": orig_g, "final_gates": len(cnots), "qdepth": final_qd, "sat": sat_cnt, "unsat": unsat_cnt, "timeout": to_cnt}
        print(f"[SAT-sxor DONE] {mat_name} | {orig_g} -> {len(cnots)}@{final_qd} | SAT={sat_cnt} UNSAT={unsat_cnt} TO={to_cnt}")
        if args.cert_log:
            args.cert_log.write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
