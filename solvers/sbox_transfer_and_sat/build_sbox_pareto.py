#!/usr/bin/env python3
"""Build exact unified live Dec-11-2026 Pareto frontier for AES S-Box & InvS-Box
combining usnistgov/Circuits + Joe-b-20/xor-circuit-research + mizopl/we-star.
"""
import json
import re
from pathlib import Path

ROOT = Path(r"c:\SCIENCE\crypto_circuit_record")
NAME_RE = re.compile(r"a(\d+)-ad(\d+)-g(\d+)-gd(\d+)-(xxn|xx)(\d+)-(\d+)(?:-(\d+))?")


def parse_name(name: str, src: str):
    m = NAME_RE.search(name)
    if not m:
        return None
    a, ad, g, gd = int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))
    n_not = int(m.group(8)) if m.group(8) else 0
    return {"A": a, "AD": ad, "G": g, "GD": gd, "NOT": n_not, "name": name, "src": src}


def collect(kind: str):
    entries = []
    # 1. NIST index
    idx_file = ROOT / "data" / "sbox_and_kste" / (f"nist_{kind}_index.json")
    for item in json.loads(idx_file.read_text(encoding="utf-8")):
        p = parse_name(item["name"], "NIST")
        if p:
            entries.append(p)
    # 2. Joe-b-20 README
    joe_txt = (ROOT / "data" / "raw_sota_w3" / "joe_circuits_readme.md").read_text(encoding="utf-8")
    prefix = "aes-invsbox/" if kind == "invsbox" else "aes-sbox/"
    for m in re.finditer(re.escape(prefix) + r"(aes-(?:inv)?sbox-[^)]+\.circ\.txt)", joe_txt):
        p = parse_name(m.group(1), "Joe-b-20")
        if p:
            entries.append(p)
    # 3. mizopl README
    miz_txt = (ROOT / "data" / "raw_sota_w4" / "mizopl_readme.md").read_text(encoding="utf-8")
    m_pre = "aes-invsbox-" if kind == "invsbox" else "aes-sbox-"
    for m in re.finditer(r"`(" + re.escape(m_pre) + r"[^`]+\.circ\.txt)`", miz_txt):
        p = parse_name(m.group(1), "mizopl")
        if p:
            entries.append(p)

    # Deduplicate & compute strict 4D Pareto front (A, AD, G, GD) for BOTH all and 0-NOT
    for mode_name, flt in [("ALL (incl. NOT)", lambda e: True), ("ZERO-NOT ({AND,XOR,XNOR})", lambda e: e["NOT"] == 0)]:
        sub = [e for e in entries if flt(e)]
        pareto = []
        for e in sub:
            dom = False
            for o in sub:
                if (o["A"] <= e["A"] and o["AD"] <= e["AD"] and o["G"] <= e["G"] and o["GD"] <= e["GD"]
                        and (o["A"], o["AD"], o["G"], o["GD"]) < (e["A"], e["AD"], e["G"], e["GD"])):
                    dom = True
                    break
            if not dom:
                pareto.append(e)
        # dedup exact (A,AD,G,GD)
        uniq = {}
        for e in pareto:
            k = (e["A"], e["AD"], e["G"], e["GD"])
            if k not in uniq or (uniq[k]["NOT"] > e["NOT"]):
                uniq[k] = e
        plist = sorted(uniq.values(), key=lambda x: (x["A"], x["AD"], x["G"], x["GD"]))
        print(f"\n=== {kind.upper()} LIVE 4D PARETO [{mode_name}] ({len(plist)} points) ===")
        for e in plist:
            print(f"  A={e['A']:2d} AD={e['AD']} G={e['G']:3d} GD={e['GD']:2d} NOT={e['NOT']}  [{e['src']:8s}] {e['name']}")
    return entries


if __name__ == "__main__":
    s_all = collect("sbox")
    i_all = collect("invsbox")
    out = ROOT / "data" / "sbox_live_pareto.json"
    out.write_text(json.dumps({"sbox": s_all, "invsbox": i_all}, indent=2), encoding="utf-8")
