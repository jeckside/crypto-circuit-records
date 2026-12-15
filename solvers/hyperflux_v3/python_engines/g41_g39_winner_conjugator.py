"""G41: G39-Winner 2,040-Automorphism Exact Conjugator + G23 255-Universe + G38-v2 Zero-AD MultiZone
+ G39-C Exact 256-Bit ODC Global Hoist (`g41_g39_winner_conjugator.py`).

Takes our BRAND-NEW breakthrough nonlinear cores discovered by G39-B/C and G38 (which NO earlier
G24/G24-REVERSE hunter ever saw!):
  - `sm4-sbox 32/7/106/30` (brand-new SM4 106-gate core!)
  - `aes-sbox 33/4/105/28` (brand-new AES AD=4 105-gate core!)
  - `clefia-s1 32/7/104/25`, `31/5/111/25`, `29/4/129/26`
  - `sm4-sbox 28/5/129/29`, `aes-invsbox 28/5/126/27`, `aria-s2 29/4/130/33`, `camellia-s1 29/4/130/29`
  - PLUS any other fresh `<= 106` (32-AND), `<= 107` (AD=4), `<= 112` (31-AND), `<= 130` (28-29 AND), `<= 139` (AD=3)
    record currently in `records/sbox/*`!

Conjugates every unique core across ALL 2,040 automorphisms of GF(2^8)^{-1} onto ALL 7 AES-affine
S-boxes (prioritizing `camellia-s1` -> 4x rotation multiplier!, `aria-s2`, `aria-s2inv`, `sm4-sbox`,
`clefia-s1`, `aes-invsbox`, `aes-sbox`), ranks by Exact Tellegen Dual-Zone LB, and runs the full
G23 -> G38-v2 (4.5x faster, zero-AD!) -> G39-C ODC Hoist -> G9-H polish stack!

100% Zero-Trust triple-verified, #NOT = 0, BelowNormal CPU priority.
"""
from __future__ import annotations

import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

from circuit_core import LAB_ROOT, V9_REPO, recommended_threads
from g23_exact_255_sbox_zone_cpsat import optimize_sbox_exact_255_zones
from g38_multizone_v2 import optimize_multizone_v2_cpsat
from g39_sbox_global_odc_hoist import pass_global_associative_hoist, pass_odc_pair_collapse
from g39c_alltier_odc_hoist import pass_odc_and_killer
from g5_hyper_conjugate import (
    derive_camellia_rotations_verified,
    save_verified_sbox_record,
    splice_hyperflux_top_bottom,
)
from g5_iso_massacre import is_dominated
from g5_multizone_affine import extract_affine_skeleton
from g5_super_conjugate import (
    AES_INV_TBL,
    _synth_middle_preserving_bp,
    build_all_2040_automorphisms,
    byte_to_msb0_vec,
    find_affine_equiv_to_aes,
    mat8_apply,
    mat8_inv,
    mat8_mul,
)
from g9_all2all_cross_conjugate import load_full_current_frontier
from g9_multiand_odc_sat import run_odc_v2_polish
from sbox_core import compact_sbox, load_sbox_circuit, load_sbox_table, verify_sbox, write_sbox_slp


def tx8(mask8: int, Tin: Sequence[int]) -> int:
    out = 0
    for i in range(8):
        if (mask8 >> i) & 1:
            out ^= Tin[i]
    return out


def collect_fresh_g39_donors(eq_map: Dict[str, dict]) -> List[dict]:
    """Collect our absolute sharpest freshly discovered nonlinear cores across ALL 7 AES-affine S-boxes!"""
    sboxes = ["sm4-sbox", "aes-sbox", "clefia-s1", "aes-invsbox", "aria-s2", "camellia-s1", "aria-s2inv"]
    found: List[Tuple[int, int, str, Path]] = []
    for d_nm in sboxes:
        rdir = LAB_ROOT / "records" / "sbox" / d_nm
        if not rdir.exists():
            continue
        for cp in sorted(rdir.glob("*.circ.txt")):
            found.append((0, 0, d_nm, cp))

    donors: List[dict] = []
    seen_sig = set()
    for _, _, d_nm, cp in found:
        try:
            dtbl = eq_map[d_nm]["tbl"]
            cg, co = load_sbox_circuit(cp)
            cg, co = compact_sbox(dtbl, cg, co)
            ok, m = verify_sbox(dtbl, cg, co)
            if not ok or m["NOT"] != 0:
                continue
            # Select ONLY elite breakthrough cores!
            prio = None
            if m["A"] == 28 and m["G"] <= 126:
                prio = 0  # TOP PRIORITY: brand-new aes-sbox 28/5/124/28!!
            elif m["A"] == 32 and m["G"] <= 106:
                prio = 1
            elif m["AD"] == 4 and m["A"] <= 33 and m["G"] <= 107:
                prio = 2
            elif m["A"] in (29, 30, 31) and m["G"] <= (130 if m["A"] == 29 else 112):
                prio = 3
            elif m["A"] == 28 and m["G"] <= 129:
                prio = 4
            elif m["AD"] == 3 and m["A"] <= 35 and m["G"] <= 139:
                prio = 5
            if prio is None:
                continue
            skel = extract_affine_skeleton(dtbl, cg, co)
            sig = (m["A"], m["AD"], len(skel["and_reqs"]), tuple(sorted(la ^ lb for la, _, lb, _ in skel["and_reqs"])[:8]))
            if sig in seen_sig:
                continue
            seen_sig.add(sig)
            and_reqs = skel["and_reqs"]
            out_reqs = skel["out_reqs"]
            top_x = sorted({lm & 0xFF for la, _, lb, _ in and_reqs for lm in (la, lb) if (lm >> 8) == 0 and lm != 0})
            and_cols = []
            for k in range(m["A"]):
                col = 0
                bit = 1 << (8 + k)
                for r in range(8):
                    if out_reqs[r][0] & bit:
                        col |= (1 << r)
                if col:
                    and_cols.append(col)
            donors.append({
                "prio": prio, "donor_sbox": d_nm, "name": cp.name,
                "m": m, "cg": cg, "co": co, "out_reqs": out_reqs,
                "top_x": top_x, "and_cols": and_cols,
            })
        except Exception:
            pass
    donors.sort(key=lambda d: (d["prio"], d["m"]["G"], d["m"]["A"], d["m"]["GD"]))
    return donors[:22]


def fast_g39c_burst(tbl, cg, co, max_ad: int, secs: float = 16.0):
    rng = random.Random(41202612)
    cur_g, cur_o = list(cg), list(co)
    _, cur_m = verify_sbox(tbl, cur_g, cur_o)
    best_g, best_o, best_m = cur_g, cur_o, cur_m
    t0 = time.time()
    while time.time() - t0 < secs:
        r = pass_odc_and_killer(tbl, cur_g, cur_o, max_ad)
        if r is None:
            r = pass_odc_pair_collapse(tbl, cur_g, cur_o, max_ad, allow_equal_tunnel=False, rng=rng)
        if r is None:
            r = pass_global_associative_hoist(tbl, cur_g, cur_o, max_ad, allow_equal_hoist=False, rng=rng)
        if r is not None:
            cur_g, cur_o, _ = r
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
            if (cur_m["A"], cur_m["G"], cur_m["GD"]) < (best_m["A"], best_m["G"], best_m["GD"]):
                best_g, best_o, best_m = cur_g, cur_o, cur_m
            continue
        rt = (
            pass_odc_pair_collapse(tbl, cur_g, cur_o, max_ad, allow_equal_tunnel=True, rng=rng)
            if rng.random() < 0.55
            else pass_global_associative_hoist(tbl, cur_g, cur_o, max_ad, allow_equal_hoist=True, rng=rng)
        )
        if rt is not None:
            cur_g, cur_o, _ = rt
            _, cur_m = verify_sbox(tbl, cur_g, cur_o)
        else:
            break
    return best_g, best_o, best_m


def main() -> None:
    if os.name == "nt":
        try:
            import ctypes
            ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00004000)
        except Exception:
            pass

    aes_tbl = load_sbox_table("aes-sbox")
    auts = build_all_2040_automorphisms()
    L_aes_vals = [aes_tbl[AES_INV_TBL[w]] ^ 0x63 for w in range(256)]
    M_Laes = [0] * 8
    for j in range(8):
        img = byte_to_msb0_vec(L_aes_vals[1 << (7 - j)])
        for i in range(8):
            if (img >> i) & 1:
                M_Laes[i] |= 1 << j

    all_sboxes = ["camellia-s1", "aria-s2", "aria-s2inv", "sm4-sbox", "clefia-s1", "aes-invsbox", "aes-sbox"]
    eq_map: Dict[str, dict] = {}
    for sn in all_sboxes:
        tbl = load_sbox_table(sn)
        A_m, c_b, B_m, e_b = find_affine_equiv_to_aes(tbl)
        BL = mat8_mul(B_m, M_Laes)
        e_prime = mat8_apply(B_m, 0x63, e_b)
        eq_map[sn] = {"tbl": tbl, "A": A_m, "A_inv": mat8_inv(A_m), "c": c_b, "BL": BL, "BL_inv": mat8_inv(BL), "e": e_b, "ep": e_prime}

    donors = collect_fresh_g39_donors(eq_map)
    targets = sys.argv[1:] if len(sys.argv) > 1 else all_sboxes
    live_frontiers = load_full_current_frontier()
    tmp_p = LAB_ROOT / "bench" / f"_tmp_g41_{os.getpid()}.slp"

    print(f"=== G41 G39-WINNER CONJUGATOR (G23 + G38-v2 + G39-C): {len(donors)} elite fresh cores -> {targets} ===", flush=True)
    for d in donors:
        m = d["m"]
        print(f"  DONOR [p{d['prio']}]: {d['donor_sbox']:12s} {d['name']:44s} ({m['A']}/{m['AD']}/{m['G']}/{m['GD']})", flush=True)

    saved_all: List[dict] = []

    def try_save(tname: str, tbl, g, o, m, tag: str) -> bool:
        pt = (m["A"], m["AD"], m["G"], m["GD"])
        if is_dominated(pt, live_frontiers.get(tname, [])):
            return False
        rec = save_verified_sbox_record(tname, tbl, g, o, m, tag)
        if rec:
            live_frontiers.setdefault(tname, []).append(pt)
            saved_all.append(rec)
            if tname == "camellia-s1":
                derive_camellia_rotations_verified(g, o, live_frontiers, saved_all)
            return True
        return False

    for tname in targets:
        et = eq_map[tname]
        tbl = et["tbl"]
        hits_t = 0
        print(f"\n================ G41 TARGET: {tname} (frontier={len(live_frontiers.get(tname, []))}) ================", flush=True)
        for dn in donors:
            d_nm = dn["donor_sbox"]
            same_sbox = (d_nm == tname)
            ed = eq_map[d_nm]
            m_d = dn["m"]
            a_d, ad_d, g_d, gd_d = m_d["A"], m_d["AD"], m_d["G"], m_d["GD"]
            if is_dominated((a_d, ad_d, max(a_d, g_d - 12), 1), live_frontiers.get(tname, [])):
                continue

            # Exact Tellegen Dual-Zone LB screen across ALL 2,040 automorphisms!
            scored = []
            top_x = dn["top_x"]
            and_cols = dn["and_cols"]
            for idx, (Gin, Gout) in enumerate(auts):
                if same_sbox and idx == 0:
                    continue  # Skip trivial identity self-conjugation; test ALL 2,039 non-trivial self-auts!
                Tin = mat8_mul(mat8_mul(ed["A_inv"], Gin), et["A"])
                Tout = mat8_mul(mat8_mul(et["BL"], Gout), ed["BL_inv"])
                in_nonunit = {tx8(lm, Tin) for lm in top_x}
                lb_in = sum(1 for v in in_nonunit if v.bit_count() >= 2)
                hw_in = sum(v.bit_count() for v in in_nonunit)
                bot_nonunit = set()
                hw_out = 0
                for c8 in and_cols:
                    nc = 0
                    for r in range(8):
                        if (Tout[r] & c8).bit_count() & 1:
                            nc |= (1 << r)
                    bc = nc.bit_count()
                    hw_out += bc
                    if bc >= 2:
                        bot_nonunit.add(nc)
                scored.append((lb_in + len(bot_nonunit), len(bot_nonunit), hw_in + hw_out, idx))
            scored.sort()

            bp_cands = []
            for _, _, _, idx in scored[:90]:
                Gin, Gout = auts[idx]
                Tin = mat8_mul(mat8_mul(ed["A_inv"], Gin), et["A"])
                tin = mat8_apply(ed["A_inv"], mat8_apply(Gin, et["c"], ed["c"]), 0)
                Tout = mat8_mul(mat8_mul(et["BL"], Gout), ed["BL_inv"])
                tout = mat8_apply(Tout, ed["ep"], et["ep"])
                bg, bo, _ = _synth_middle_preserving_bp(
                    dn["cg"], dn["co"], dn["out_reqs"], Tin, byte_to_msb0_vec(tin), Tout, byte_to_msb0_vec(tout)
                )
                bg, bo = compact_sbox(tbl, bg, bo)
                ok_b, mb = verify_sbox(tbl, bg, bo)
                if ok_b and mb["NOT"] == 0:
                    bp_cands.append((mb["G"], mb["GD"], idx, bg, bo, mb))
            if not bp_cands:
                continue
            bp_cands.sort(key=lambda x: (x[0], x[1]))
            chosen = list(bp_cands[:3])
            if is_dominated((a_d, ad_d, max(a_d, chosen[0][0] - 18), max(8, chosen[0][1] - 12)), live_frontiers.get(tname, [])):
                continue

            print(
                f"  [G41 {d_nm}->{tname} {dn['name'][:36]:36s} ({a_d}/{ad_d}/{g_d}/{gd_d})] "
                f"LB={scored[0][0]} BP={chosen[0][0]}/{chosen[0][1]} -> polishing {len(chosen)} auts",
                flush=True,
            )
            thr, _ = recommended_threads(max_busy=3, max_idle=6)
            w_cp = max(2, min(thr, 4))

            for _, _, idx, bg, bo, mb in chosen:
                if try_save(tname, tbl, bg, bo, mb, f"G41-BP({d_nm}#a{idx})"):
                    hits_t += 1
                cur_g, cur_o, cur_m = bg, bo, mb
                # 1) G23 Complete 255-Universe Dual-Zone Exact CP-SAT
                for zmode in ("minG", "tight"):
                    zg, zo, _ = optimize_sbox_exact_255_zones(tname, tbl, cur_g, cur_o, mode=zmode, time_limit_s=10.0, workers=w_cp)
                    okz, mz = verify_sbox(tbl, zg, zo)
                    if okz and mz["NOT"] == 0:
                        if try_save(tname, tbl, zg, zo, mz, f"G41-255-{zmode}({d_nm}#a{idx})"):
                            hits_t += 1
                        if (mz["G"], mz["GD"]) < (cur_m["G"], cur_m["GD"]):
                            cur_g, cur_o, cur_m = zg, zo, mz
                # 2) G38-v2 Zero-AD MultiZone CP-SAT (4.5x faster!)
                write_sbox_slp(tmp_p, cur_g, cur_o, "g41_mz")
                _, _, hf_ex = splice_hyperflux_top_bottom(
                    tbl, cur_g, cur_o, hf_top_sec=0.8, hf_bot_sec=1.2, bot_cap=max(6, cur_m["GD"] // 3)
                )
                for cgd in sorted({max(12, cur_m["GD"] - 1), cur_m["GD"], cur_m["GD"] + 3}):
                    g2, o2, m2 = optimize_multizone_v2_cpsat(
                        tname, tmp_p, cap_gd=cgd, cap_ad=cur_m["AD"],
                        rounds=2, master_seconds=12.0, workers=w_cp,
                        extra_cols_per_round=80, extra_init_masks=hf_ex, verbose=False,
                    )
                    if try_save(tname, tbl, g2, o2, m2, f"G41-MZ2({d_nm}#a{idx})"):
                        hits_t += 1
                    if (m2["G"], m2["GD"]) < (cur_m["G"], cur_m["GD"]):
                        cur_g, cur_o, cur_m = g2, o2, m2
                # 3) Fast G39-C Exact 256-Bit ODC AND-Killer + Global Hoist burst!
                hg, ho, hm = fast_g39c_burst(tbl, cur_g, cur_o, cur_m["AD"], secs=16.0)
                if try_save(tname, tbl, hg, ho, hm, f"G41-G39C({d_nm}#a{idx})"):
                    hits_t += 1
                if (hm["A"], hm["G"], hm["GD"]) < (cur_m["A"], cur_m["G"], cur_m["GD"]):
                    cur_g, cur_o, cur_m = hg, ho, hm
                # 4) G9-H ODC-v2 polish if close to frontier!
                if not is_dominated((cur_m["A"], cur_m["AD"], max(cur_m["A"], cur_m["G"] - 3), max(8, cur_m["GD"] - 2)), live_frontiers.get(tname, [])):
                    write_sbox_slp(tmp_p, cur_g, cur_o, "g41_odc")
                    for omode in ("gates", "depth"):
                        og, oo, om = run_odc_v2_polish(tname, tmp_p, seconds=22.0, mode=omode, save_records=True)
                        if try_save(tname, tbl, og, oo, om, f"G41-ODC({d_nm}#a{idx})"):
                            hits_t += 1

        print(f"  [G41 DONE {tname}] +{hits_t} NEW TRIPLE-VERIFIED RECORDS!", flush=True)

    try:
        if tmp_p.exists():
            tmp_p.unlink()
    except Exception:
        pass
    print(f"\n=== G41 G39-WINNER CONJUGATOR COMPLETE: +{len(saved_all)} NEW TRIPLE-VERIFIED RECORDS ===", flush=True)


if __name__ == "__main__":
    main()
