#!/usr/bin/env python3
"""Evaluate Joe Bachir's exact hardware/research/features.py metrics + critical-path fanout analysis.

Uses the exact pinned OpenROAD-flow-scripts Liberty files (commit 90b19ec40311152d38a3295cf21918248e7761ca)
and imports Joe's exact hardware/research/features.py and hardware/hwbench/{design,platforms,verilog}.py.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import pathlib
import sys

ROOT = pathlib.Path(r"C:\SCIENCE\crypto_circuit_record\joe_collab")
REPO = ROOT / "xor-circuit-research"
LIB_DIR = ROOT / "liberty"

sys.path.insert(0, str(REPO / "hardware"))
sys.path.insert(0, str(REPO / "hardware" / "research"))
sys.path.insert(0, str(REPO / "circuits"))

import features as FE  # noqa: E402
from boolcirc import metrics as M, ncff  # noqa: E402
from hwbench import design as D, platforms as P, verilog as V  # noqa: E402


def load_models() -> dict:
    ng_text = (LIB_DIR / "NangateOpenCellLibrary_typical.lib").read_text(encoding="utf-8", errors="replace")
    sk_text = (LIB_DIR / "sky130_fd_sc_hd__tt_025C_1v80.lib").read_text(encoding="utf-8", errors="replace")
    return {
        "nangate45": FE.lib_models(P.NANGATE45, ng_text),
        "sky130hd": FE.lib_models(P.SKY130HD, sk_text),
    }


def load_linear_design(circ_path: pathlib.Path, mat_path: pathlib.Path, mat_name: str = "aes-mixcolumns") -> D.Design:
    circ_path = circ_path.resolve()
    c = ncff.load(circ_path)
    c.validate()
    m = M.metrics(c)
    metrics = {
        "A": m.and_count, "AD": m.and_depth, "G": m.gates, "GD": m.gate_depth,
        "XOR": m.xor, "XNOR": m.xnor, "NOT": m.not_count,
    }
    sha = hashlib.sha256(circ_path.read_bytes()).hexdigest()
    rows, consts, n = D.read_matrix(mat_path)
    d = D.Design(
        circ_path, c.name, "ours", "linear", mat_name, c,
        list(range(c.n_inputs)), list(range(c.n_outputs)),
        metrics, rows=rows, consts=consts, sha256=sha,
    )
    assert n == c.n_inputs and len(rows) == c.n_outputs
    bad = D.check_linear(d)
    if bad:
        raise ValueError(f"{circ_path}: {bad}")
    return d


def detailed_cp_analysis(d: D.Design, models_by_lib: dict) -> dict:
    """Compute Joe's exact features() plus detailed critical-path (depth=GD) fanout & path metrics."""
    f = FE.features(d, models_by_lib)
    gates = [(op, o, a) for op, o, a in V.simplified_gates(d)]
    alias = {}
    for op, o, a in gates:
        if op == "BUF":
            alias[o] = a[0]

    def r(w):
        while w in alias:
            w = alias[w]
        return w

    real = [(op, o, [r(x) for x in a]) for op, o, a in gates if op in ("AND", "XOR", "XNOR", "NOT")]
    ins = list(d.circuit.inputs)
    outs = [r(w) for w in d.circuit.outputs]
    out_set = set(outs)

    # Bitmasks & dead-gate / distinct-mask check
    masks = {w: (1 << i) for i, w in enumerate(ins)}
    fan = {w: 0 for w in ins}
    users = {w: [] for w in ins}
    depth = {w: 0 for w in ins}
    preds = {}
    for op, o, a in real:
        fan[o] = 0
        users[o] = []
        preds[o] = list(a)
        for x in a:
            fan[x] += 1
            users[x].append(o)
        depth[o] = 1 + max(depth[x] for x in a)
        masks[o] = masks[a[0]] ^ masks[a[1]]
    for w in outs:
        fan[w] += 1

    # Reachability from outputs
    live = set(outs)
    stack = list(outs)
    while stack:
        u = stack.pop()
        for x in preds.get(u, []):
            if x not in live:
                live.add(x)
                stack.append(x)
    gate_names = [o for _, o, _ in real]
    dead_gates = [o for o in gate_names if o not in live]
    gate_masks = [masks[o] for o in gate_names]
    in_masks = set(masks[w] for w in ins)
    distinct_non_input_masks = len(set(gate_masks) - in_masks - {0})

    gd = max(depth[w] for w in outs)
    succ = collections.defaultdict(list)
    for _, o, a in real:
        for x in a:
            succ[x].append(o)

    alap = {}
    for _, o, a in reversed(real):
        cand = [alap[s] - 1 for s in succ.get(o, [])]
        if o in out_set or not cand:
            cand.append(gd)
        alap[o] = min(cand)

    slack = {o: alap[o] - depth[o] for o in gate_names}
    cp_gates = [o for o in gate_names if slack[o] == 0]
    off_cp_gates = [o for o in gate_names if slack[o] > 0]

    # Enumerate ALL distinct paths of length gd from primary inputs to outputs
    # Path represented as [x, g1, g2, ..., g_gd] where g_k has depth k
    cp_paths = []

    def dfs(node, path):
        if depth[node] == 0:
            cp_paths.append(list(reversed(path)))
            return
        for x in preds[node]:
            if depth[x] == depth[node] - 1:
                path.append(x)
                dfs(x, path)
                path.pop()

    for w in outs:
        if depth[w] == gd:
            dfs(w, [w])

    # Path fanout sums (over the gd gates on each depth-gd path, excluding primary input)
    path_gate_fo_sums = [sum(fan[n] for n in p[1:]) for p in cp_paths]
    path_all_fo_sums = [sum(fan[n] for n in p) for p in cp_paths]
    path_gate_fo_maxes = [max(fan[n] for n in p[1:]) for p in cp_paths]
    cp_in_nodes = sorted({p[0] for p in cp_paths})

    # Also compute exact STA path for Nangate45
    ng_model = models_by_lib["nangate45"]["XOR"]
    _, c_in_ng, t0_ng, k_ng = ng_model
    c_out_ng = FE.OUT_LOAD_FF["nangate45"]
    load_ng = {w: c_in_ng * len(users[w]) + c_out_ng * outs.count(w) for w in fan}
    arr_ng = {w: 0.0 for w in ins}
    prev_ng = {}
    for _, o, a in real:
        src = max(a, key=lambda x: arr_ng[x])
        arr_ng[o] = arr_ng[src] + t0_ng + k_ng * load_ng[o]
        prev_ng[o] = src
    worst_out_ng = max(outs, key=lambda w: arr_ng[w])
    sta_path_ng = []
    cur = worst_out_ng
    while cur in prev_ng:
        sta_path_ng.append((cur, depth[cur], fan[cur], round(load_ng[cur], 4)))
        cur = prev_ng[cur]
    sta_path_ng.append((cur, 0, fan[cur], round(load_ng[cur], 4)))
    sta_path_ng.reverse()

    cp_fo_hist = dict(sorted(collections.Counter(fan[o] for o in cp_gates).items()))
    off_cp_fo_hist = dict(sorted(collections.Counter(fan[o] for o in off_cp_gates).items()))
    all_gate_fo_hist = dict(sorted(collections.Counter(fan[o] for o in gate_names).items()))

    return {
        "name": d.name,
        "sha256": d.sha256,
        "G": f["G"],
        "GD": f["GD"],
        "dead_gates": len(dead_gates),
        "distinct_non_input_masks": distinct_non_input_masks,
        "sta_nangate45_ns": f["sta_nangate45"],
        "sta_sky130hd_ns": f["sta_sky130hd"],
        "sta_crit_nangate45": f["sta_crit_nangate45"],
        "sta_crit_sky130hd": f["sta_crit_sky130hd"],
        "area_nangate45": f["area_nangate45"],
        "pwr_nangate45": f["pwr_nangate45"],
        "area_sky130hd": f["area_sky130hd"],
        "pwr_sky130hd": f["pwr_sky130hd"],
        "max_cp_gate_fanout": max(fan[o] for o in cp_gates) if cp_gates else 0,
        "max_cp_internal_fanout": max((fan[o] for o in cp_gates if depth[o] < gd), default=0),
        "off_cp_max_fanout": max(fan[o] for o in off_cp_gates) if off_cp_gates else 0,
        "max_depth4_path_gate_fo_sum": max(path_gate_fo_sums) if path_gate_fo_sums else 0,
        "min_depth4_path_gate_fo_sum": min(path_gate_fo_sums) if path_gate_fo_sums else 0,
        "mean_depth4_path_gate_fo_sum": sum(path_gate_fo_sums) / len(path_gate_fo_sums) if path_gate_fo_sums else 0.0,
        "sum_cp_gate_fanout": sum(fan[o] for o in cp_gates),
        "sum_off_cp_gate_fanout": sum(fan[o] for o in off_cp_gates),
        "max_depth4_path_all_fo_sum": max(path_all_fo_sums) if path_all_fo_sums else 0,
        "num_depth4_critical_paths": len(cp_paths),
        "out_at_max": f["out_at_max"],
        "zero_slack_gates": len(cp_gates),
        "off_cp_gates": len(off_cp_gates),
        "cp_input_max_fanout": max(fan[w] for w in cp_in_nodes) if cp_in_nodes else 0,
        "fo_max": f["fo_max"],
        "fo_mean": f["fo_mean"],
        "fo_sd": f["fo_sd"],
        "fo_ge3": f["fo_ge3"],
        "fo_ge5": f["fo_ge5"],
        "fo_sumsq": f["fo_sumsq"],
        "in_fo_max": f["in_fo_max"],
        "in_fo_sum": f["in_fo_sum"],
        "cp_gate_fanout_hist": cp_fo_hist,
        "off_cp_gate_fanout_hist": off_cp_fo_hist,
        "all_gate_fanout_hist": all_gate_fo_hist,
        "worst_sta_path_nangate45": sta_path_ng,
    }


def calibrate():
    models = load_models()
    mat_joe = REPO / "circuits" / "aes-mixcolumns" / "aes-mixcolumns.mat.txt"
    mat_loc = pathlib.Path(r"C:\SCIENCE\crypto_circuit_record\data\benchmarks\aes_mixcolumns.mat.txt")

    # Compare matrices row by row
    rows_j, consts_j, n_j = D.read_matrix(mat_joe)
    loc_lines = [l.strip() for l in mat_loc.read_text(encoding="utf-8").splitlines() if l.strip()]
    r_l, c_l = map(int, loc_lines[0].split())
    rows_l = [sum(int(ch) << j for j, ch in enumerate(line)) for line in loc_lines[1:]]
    assert (r_l, c_l) == (32, 32) and n_j == 32 and rows_j == rows_l and all(c == 0 for c in consts_j), \
        "AES MixColumns matrix mismatch between Joe and local!"
    print("MATRIX CHECK: Joe vs Local aes-mixcolumns 32x32 IDENTICAL (32/32 rows, 0 consts)")

    mc89 = REPO / "circuits" / "aes-mixcolumns" / "aes-mixcolumns-xor89-depth4.circ.txt"
    d89 = load_linear_design(mc89, mat_joe)
    res89 = detailed_cp_analysis(d89, models)
    exp_ng = 0.1904558579410173
    exp_sk = 0.7043136149885502
    diff_ng = abs(res89["sta_nangate45_ns"] - exp_ng)
    diff_sk = abs(res89["sta_sky130hd_ns"] - exp_sk)
    print(f"CALIBRATION 89@4 sta_nangate45 = {res89['sta_nangate45_ns']:.16f} (expected {exp_ng:.16f}, diff={diff_ng:.3e})")
    print(f"CALIBRATION 89@4 sta_sky130hd  = {res89['sta_sky130hd_ns']:.16f} (expected {exp_sk:.16f}, diff={diff_sk:.3e})")
    assert diff_ng < 1e-12, f"Nangate45 calibration mismatch: {diff_ng}"
    assert diff_sk < 1e-12, f"SKY130HD calibration mismatch: {diff_sk}"

    xor_models = {
        "nangate45": {
            "area": models["nangate45"]["XOR"][0],
            "cap_ff": models["nangate45"]["XOR"][1],
            "t0_ns": models["nangate45"]["XOR"][2],
            "slope_ns_per_ff": models["nangate45"]["XOR"][3],
            "out_load_ff": FE.OUT_LOAD_FF["nangate45"],
        },
        "sky130hd": {
            "area": models["sky130hd"]["XOR"][0],
            "cap_ff": models["sky130hd"]["XOR"][1],
            "t0_ns": models["sky130hd"]["XOR"][2],
            "slope_ns_per_ff": models["sky130hd"]["XOR"][3],
            "out_load_ff": FE.OUT_LOAD_FF["sky130hd"],
        },
    }
    out_p = LIB_DIR / "xor2_models.json"
    out_p.write_text(json.dumps(xor_models, indent=2), encoding="utf-8")
    print(f"Saved calibrated XOR2 models to {out_p}")
    print(json.dumps(xor_models, indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("circuits", nargs="*")
    args = ap.parse_args()
    if args.calibrate or not args.circuits:
        calibrate()
        return
    models = load_models()
    mat_joe = REPO / "circuits" / "aes-mixcolumns" / "aes-mixcolumns.mat.txt"
    results = []
    for cp in args.circuits:
        d = load_linear_design(pathlib.Path(cp), mat_joe)
        results.append(detailed_cp_analysis(d, models))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
