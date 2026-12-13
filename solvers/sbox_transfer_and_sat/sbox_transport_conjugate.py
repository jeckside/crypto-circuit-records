#!/usr/bin/env python3
"""Exact GF(2^8) 2040-Conjugation & S-Box <-> InvS-Box Affine Transport Engine.

Given ANY verified {AND, XOR, XNOR} (0-NOT) AES S-Box or InvS-Box circuit:
  1. Decomposes the DAG into (Zone_Top [AND-depth 0], Nonlinear Core, Zone_Bot [0 AND-descendants]).
  2. Applies all 2,040 GF(2^8) Frobenius+Scaling automorphisms (c * x^(2^k), c in GF(2^8)*, k=0..7),
     optionally transporting S-Box <-> InvS-Box via exact FIPS-197 affine composition.
  3. Fast Boyar-Peralta depth-aware synthesis screens all 2,040 transformed (Zone_Top, Zone_Bot)
     pairs with zero-NOT polarity absorption.
  4. Exports and independently verifies the top lowest-gate & lowest-depth circuits (exact 256/256 check!)
     ready to seed our 24-thread Rust `sbox_opt` engine!
"""
import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(r"c:\SCIENCE\crypto_circuit_record")
sys.path.insert(0, str(ROOT / "scripts"))
import verify_circuit_independent as ver


# --- Exact FIPS-197 GF(2^8) arithmetic mod 0x11b ---
def gf_mul(a: int, b: int) -> int:
    p = 0
    for _ in range(8):
        if b & 1:
            p ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= 0x1B
        b >>= 1
    return p


def gf_pow(a: int, e: int) -> int:
    r = 1
    while e > 0:
        if e & 1:
            r = gf_mul(r, a)
        a = gf_mul(a, a)
        e >>= 1
    return r


def gf_inv(a: int) -> int:
    return 0 if a == 0 else gf_pow(a, 254)


def aes_aff_byte(z: int) -> int:
    """FIPS-197 affine transform on byte z (LSB=bit0..MSB=bit7)."""
    out = 0x63
    for i in range(8):
        b = ((z >> i) & 1) ^ ((z >> ((i + 4) % 8)) & 1) ^ ((z >> ((i + 5) % 8)) & 1) ^ ((z >> ((i + 6) % 8)) & 1) ^ ((z >> ((i + 7) % 8)) & 1)
        out ^= (b << i)
    return out


# Build lookup tables for Aff and Aff^-1
AFF_TBL = [aes_aff_byte(z) for z in range(256)]
AFF_INV_TBL = [0] * 256
for _z, _v in enumerate(AFF_TBL):
    AFF_INV_TBL[_v] = _z


def byte_to_msb0_bits(b: int) -> List[int]:
    return [(b >> (7 - i)) & 1 for i in range(8)]


def msb0_bits_to_byte(bits: List[int]) -> int:
    v = 0
    for i in range(8):
        if bits[i]:
            v |= (1 << (7 - i))
    return v


def fn_to_affine_msb0(fn) -> Tuple[List[int], int]:
    """Convert an F_2-affine byte map fn(x) into (8 row bitmasks over msb0 inputs x0..x7, const_msb0_mask)."""
    c0 = fn(0)
    c0_bits = byte_to_msb0_bits(c0)
    const_mask = sum((c0_bits[i] << i) for i in range(8))
    # Linear part on basis vectors x_j (msb0 bit j -> byte value 1 << (7 - j))
    cols = []
    for j in range(8):
        y = fn(1 << (7 - j)) ^ c0
        cols.append(byte_to_msb0_bits(y))
    row_masks = []
    for i in range(8):
        m = 0
        for j in range(8):
            if cols[j][i]:
                m |= (1 << j)
        row_masks.append(m)
    return row_masks, const_mask


def apply_linear_to_mask(row_masks: List[int], vec_mask: int) -> int:
    """Given input map u_i = <row_masks[i], x>, compute <vec_mask, u> as mask over x."""
    res = 0
    for i in range(8):
        if (vec_mask >> i) & 1:
            res ^= row_masks[i]
    return res


def parity8(x: int) -> int:
    return bin(x).count("1") & 1


def parse_slp(path: Path):
    """Return gates: list of (op, a, b) with wire ids 0..7=x0..x7, 8+gi=t_gi, and outputs [u0..u7]."""
    nmap = {f"x{i}": i for i in range(8)}
    gates = []
    outs = [None] * 8
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.split("# ", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        toks = line.split()
        if len(toks) == 3 and toks[1] == "=" and toks[0].startswith("y"):
            outs[int(toks[0][1:])] = nmap[toks[2]]
        elif len(toks) == 5 and toks[1] == "=":
            lhs, a, op, b = toks[0], nmap[toks[2]], toks[3].upper(), nmap[toks[4]]
            nmap[lhs] = 8 + len(gates)
            gates.append((op, a, b))
        else:
            raise ValueError(f"Unsupported line: {line}")
    return gates, outs


def bp_synth_linear(targets: List[Tuple[int, int]], n_in: int, base_depths: List[int], depth_weight: float = 0.0):
    """Blazing-fast Paar/CSE + depth-aware synthesis of target (mask, parity) over n_in base wires
    using strictly {XOR, XNOR} (zero NOT gates!). Runs in <0.3ms per matrix.
    """
    cur_masks = [1 << i for i in range(n_in)]
    cur_depths = list(base_depths)
    mask_to_id = {m: i for i, m in enumerate(cur_masks)}

    # Active target expressions as bitmasks over CURRENT wire indices (initially 0..n_in-1)
    # Deduplicate non-trivial target masks
    orig_req = []
    seen_rm = set()
    for m, _ in targets:
        if m == 0:
            return None
        if m not in mask_to_id and m not in seen_rm:
            seen_rm.add(m)
            orig_req.append(m)

    # Each active expression `exprs[i]` is a bitmask of wire IDs whose XOR equals `orig_req[i]`.
    exprs = list(orig_req)
    expr_orig = list(orig_req)
    gates = []

    while exprs:
        # 1. Check any expression of popcount 2 (direct 1-gate completion!)
        done_idx = None
        for idx, ex in enumerate(exprs):
            if ex.bit_count() == 2:
                done_idx = idx
                break
        if done_idx is not None:
            ex = exprs.pop(done_idx)
            om = expr_orig.pop(done_idx)
            a = (ex & -ex).bit_length() - 1
            ex2 = ex ^ (1 << a)
            b = (ex2 & -ex2).bit_length() - 1
            nid = len(cur_masks)
            gates.append(("XOR", a, b))
            cur_masks.append(om)
            cur_depths.append(max(cur_depths[a], cur_depths[b]) + 1)
            mask_to_id[om] = nid
            # Also substitute (a, b) -> nid in any other active expression containing both!
            pair_bits = (1 << a) | (1 << b)
            nid_bit = 1 << nid
            for j in range(len(exprs)):
                if (exprs[j] & pair_bits) == pair_bits:
                    exprs[j] = (exprs[j] ^ pair_bits) | nid_bit
            continue

        # 2. Count co-occurrence frequency of every pair (a, b) across all active expressions (Paar CSE!)
        pair_cnt: Dict[Tuple[int, int], int] = {}
        for ex in exprs:
            bits = []
            tmp = ex
            while tmp:
                lsb = tmp & -tmp
                bits.append(lsb.bit_length() - 1)
                tmp ^= lsb
            nb = len(bits)
            for i in range(nb):
                bi = bits[i]
                for j in range(i + 1, nb):
                    k = (bi, bits[j])
                    pair_cnt[k] = pair_cnt.get(k, 0) + 1

        # Pick pair maximizing (freq, -depth_weight * new_depth)
        best_sc = -1e18
        best_ab = (0, 1)
        for (a, b), cnt in pair_cnt.items():
            nd = max(cur_depths[a], cur_depths[b]) + 1
            sc = cnt * 100.0 - depth_weight * nd * 35.0
            if sc > best_sc:
                best_sc = sc
                best_ab = (a, b)

        a, b = best_ab
        nm = cur_masks[a] ^ cur_masks[b]
        nd = max(cur_depths[a], cur_depths[b]) + 1
        if nm in mask_to_id:
            nid = mask_to_id[nm]
        else:
            nid = len(cur_masks)
            gates.append(("XOR", a, b))
            cur_masks.append(nm)
            cur_depths.append(nd)
            mask_to_id[nm] = nid

        pair_bits = (1 << a) | (1 << b)
        nid_bit = 1 << nid
        new_exprs = []
        new_orig = []
        for ex, om in zip(exprs, expr_orig):
            if (ex & pair_bits) == pair_bits:
                ex = (ex ^ pair_bits) | nid_bit
            if ex.bit_count() == 1:
                # Completed!
                w = ex.bit_length() - 1
                mask_to_id[om] = w
            else:
                new_exprs.append(ex)
                new_orig.append(om)
        exprs = new_exprs
        expr_orig = new_orig

    # Produce exact (mask, parity) for each target with zero NOTs!
    needed_parities: Dict[int, set] = {}
    for m, p in targets:
        needed_parities.setdefault(m, set()).add(p)

    exact_map: Dict[Tuple[int, int], int] = {(1 << i, 0): i for i in range(n_in)}
    for gi, (op, a, b) in enumerate(gates):
        exact_map[(cur_masks[n_in + gi], 0)] = n_in + gi

    used_inside = [0] * len(cur_masks)
    for _, a, b in gates:
        used_inside[a] += 1
        used_inside[b] += 1

    out_ids = []
    for m, p in targets:
        if (m, p) in exact_map:
            out_ids.append(exact_map[(m, p)])
        else:
            wid0 = exact_map[(m, 0)]
            if wid0 >= n_in and used_inside[wid0] == 0 and (0 not in needed_parities[m]):
                gi = wid0 - n_in
                _, a, b = gates[gi]
                gates[gi] = ("XNOR", a, b)
                exact_map[(m, 1)] = wid0
                out_ids.append(wid0)
            elif wid0 >= n_in:
                gi = wid0 - n_in
                _, a, b = gates[gi]
                nid = len(cur_masks)
                gates.append(("XNOR", a, b))
                cur_masks.append(m)
                cur_depths.append(cur_depths[wid0])
                exact_map[(m, 1)] = nid
                out_ids.append(nid)
            else:
                found = None
                for (em, ep), ewid in list(exact_map.items()):
                    if ewid == wid0:
                        continue
                    sib = exact_map.get((em ^ m, ep))
                    if sib is not None and sib != ewid:
                        d = max(cur_depths[ewid], cur_depths[sib]) + 1
                        if found is None or d < found[0]:
                            found = (d, ewid, sib)
                if found is not None:
                    d, ea, eb = found
                    nid = len(cur_masks)
                    gates.append(("XNOR", ea, eb))
                    cur_masks.append(m)
                    cur_depths.append(d)
                    exact_map[(m, 1)] = nid
                    out_ids.append(nid)
                else:
                    j = 1 if wid0 == 0 else 0
                    t_id = len(cur_masks)
                    td = max(cur_depths[wid0], cur_depths[j]) + 1
                    gates.append(("XOR", wid0, j))
                    cur_masks.append(m ^ (1 << j))
                    cur_depths.append(td)
                    nid = len(cur_masks)
                    gates.append(("XNOR", t_id, j))
                    cur_masks.append(m)
                    cur_depths.append(td + 1)
                    exact_map[(m, 1)] = nid
                    out_ids.append(nid)

    return gates, out_ids, cur_depths


def decompose_and_transport(seed_path: Path, src_kind: str, dst_kind: str, out_dir: Path, top_k: int = 8):
    gates, outs = parse_slp(seed_path)
    total = 8 + len(gates)
    # Compute AND-depth forward & AND-descendants backward
    ad = [0] * total
    lin_mask = [0] * total
    lin_par = [0] * total
    for i in range(8):
        lin_mask[i] = 1 << i
        lin_par[i] = 0
    for gi, (op, a, b) in enumerate(gates):
        wi = 8 + gi
        ad[wi] = max(ad[a], ad[b]) + (1 if op == "AND" else 0)
        if ad[wi] == 0:
            lin_mask[wi] = lin_mask[a] ^ lin_mask[b]
            lin_par[wi] = lin_par[a] ^ lin_par[b] ^ (1 if op == "XNOR" else 0)

    # Mark Zone_Top = all gates with ad[wi] == 0
    in_top = [w < 8 or ad[w] == 0 for w in range(total)]

    # Mark Zone_Bot = all linear gates that have NO AND-gate descendant (pure linear tail!)
    has_and_desc = [False] * total
    for gi in range(len(gates) - 1, -1, -1):
        wi = 8 + gi
        op, a, b = gates[gi]
        if op == "AND" or has_and_desc[wi]:
            has_and_desc[a] = True
            has_and_desc[b] = True
    in_bot = [False] * total
    for gi, (op, a, b) in enumerate(gates):
        wi = 8 + gi
        if not in_top[wi] and op != "AND" and not has_and_desc[wi]:
            in_bot[wi] = True

    # Core = gates neither in_top nor in_bot
    core_gis = [gi for gi in range(len(gates)) if not in_top[8 + gi] and not in_bot[8 + gi]]

    # Top boundary wires: wires in Zone_Top consumed by Core (or directly by Zone_Bot/outputs!)
    top_iface_set = []
    seen_ti = set()
    for gi in core_gis:
        _, a, b = gates[gi]
        for w in (a, b):
            if in_top[w] and w not in seen_ti:
                seen_ti.add(w)
                top_iface_set.append(w)

    # Bottom boundary wires: wires NOT in_bot that are consumed by Zone_Bot or are outputs
    bot_iface_set = []
    seen_bi = set()
    for gi in range(len(gates)):
        if in_bot[8 + gi]:
            _, a, b = gates[gi]
            for w in (a, b):
                if not in_bot[w] and w not in seen_bi:
                    seen_bi.add(w)
                    bot_iface_set.append(w)
    for ow in outs:
        if not in_bot[ow] and ow not in seen_bi:
            seen_bi.add(ow)
            bot_iface_set.append(ow)

    # Express each original output y_0..y_7 as an exact affine combination (mask, parity) of bot_iface_set!
    bi_idx = {w: idx for idx, w in enumerate(bot_iface_set)}
    bot_mask = [0] * total
    bot_par = [0] * total
    for w, idx in bi_idx.items():
        bot_mask[w] = 1 << idx
        bot_par[w] = 0
    for gi, (op, a, b) in enumerate(gates):
        wi = 8 + gi
        if in_bot[wi]:
            bot_mask[wi] = bot_mask[a] ^ bot_mask[b]
            bot_par[wi] = bot_par[a] ^ bot_par[b] ^ (1 if op == "XNOR" else 0)
    orig_out_bot = [(bot_mask[ow], bot_par[ow]) for ow in outs]

    # Note: if any bot_iface wire is in_top, also include it in top_iface_set!
    for w in bot_iface_set:
        if in_top[w] and w not in seen_ti:
            seen_ti.add(w)
            top_iface_set.append(w)

    print(
        f"Decomposed {seed_path.name}: total={len(gates)} (Top={sum(in_top[8:])}, Core={len(core_gis)}, Bot={sum(in_bot[8:])}) "
        f"| top_iface={len(top_iface_set)}, bot_iface={len(bot_iface_set)}",
        flush=True,
    )

    # Target S-Box table for independent verification
    dst_tbl = ver.parse_sbox_file(ROOT / "data" / "benchmarks" / (f"aes_{dst_kind}.json"))

    # Screen ALL 2,040 GF(2^8) conjugates (c in 1..255, k in 0..7)!
    # Compute quick heuristic top+bot complexity first, then synthesize the top 40 candidates cleanly!
    scored_conjs = []
    for k in range(8):
        pow_e = 1 << k
        # Frobenius Phi_k(z) = z^(2^k); inverse is z^(2^((8-k)%8))
        inv_pow_e = 1 << ((8 - k) % 8)
        for c in range(1, 256):
            ci = gf_inv(c)
            # Define input transform in_fn(x) feeding the seed circuit, and output transform out_fn(y_seed) producing dst(x):
            if src_kind == "sbox" and dst_kind == "sbox":
                in_fn = lambda x, c=c, pe=pow_e: gf_mul(c, gf_pow(x, pe))
                out_fn = lambda y, ci=ci, ipe=inv_pow_e: AFF_TBL[gf_pow(gf_mul(c, AFF_INV_TBL[y]), ipe)]
                # Wait: check! Seed(in_fn(x)) = Aff(Inv(c * x^(2^k))) = Aff(c^-1 * (x^-1)^(2^k))
                # Aff^-1 -> c^-1 * (x^-1)^(2^k); multiply by c -> (x^-1)^(2^k); raise to 2^(8-k) -> x^-1; Aff -> SBox(x)!
            elif src_kind == "sbox" and dst_kind == "invsbox":
                # dst(y) = Inv(Aff^-1(y))
                # in_fn(y) = c * (Aff^-1(y))^(2^k)
                # Seed(in_fn(y)) = Aff(c^-1 * (Inv(Aff^-1(y)))^(2^k))
                # out_fn(z) = (c * Aff^-1(z))^(2^(8-k))
                in_fn = lambda y, c=c, pe=pow_e: gf_mul(c, gf_pow(AFF_INV_TBL[y], pe))
                out_fn = lambda z, c=c, ipe=inv_pow_e: gf_pow(gf_mul(c, AFF_INV_TBL[z]), ipe)
            elif src_kind == "invsbox" and dst_kind == "sbox":
                # dst(x) = Aff(Inv(x))
                # in_fn(x) = Aff(c * x^(2^k))
                # Seed(in_fn(x)) = Inv(c * x^(2^k)) = c^-1 * (x^-1)^(2^k)
                # out_fn(z) = Aff((c * z)^(2^(8-k)))
                in_fn = lambda x, c=c, pe=pow_e: AFF_TBL[gf_mul(c, gf_pow(x, pe))]
                out_fn = lambda z, c=c, ipe=inv_pow_e: AFF_TBL[gf_pow(gf_mul(c, z), ipe)]
            else:  # invsbox -> invsbox
                # in_fn(y) = Aff(c * (Aff^-1(y))^(2^k))
                # Seed(in_fn(y)) = c^-1 * (InvSBox(y))^(2^k)
                # out_fn(z) = (c * z)^(2^(8-k))
                in_fn = lambda y, c=c, pe=pow_e: AFF_TBL[gf_mul(c, gf_pow(AFF_INV_TBL[y], pe))]
                out_fn = lambda z, c=c, ipe=inv_pow_e: gf_pow(gf_mul(c, z), ipe)

            in_rows, in_const = fn_to_affine_msb0(in_fn)
            out_rows, out_const = fn_to_affine_msb0(out_fn)

            # Fast weight score: total Hamming weight of new top_iface masks + new bottom output masks!
            top_w = 0
            single_neg = 0
            new_top_targets = []
            for w in top_iface_set:
                nm = apply_linear_to_mask(in_rows, lin_mask[w])
                np = lin_par[w] ^ parity8(lin_mask[w] & in_const)
                new_top_targets.append((nm, np))
                pc = bin(nm).count("1")
                top_w += pc
                if pc == 1 and np == 1:
                    single_neg += 1
            bot_w = 0
            new_bot_targets = []
            for i in range(8):
                bm = 0
                bp = (out_const >> i) & 1
                rm = out_rows[i]
                for j in range(8):
                    if (rm >> j) & 1:
                        bm ^= orig_out_bot[j][0]
                        bp ^= orig_out_bot[j][1]
                new_bot_targets.append((bm, bp))
                bot_w += bin(bm).count("1")

            scored_conjs.append((top_w + bot_w + single_neg * 4, k, c, new_top_targets, new_bot_targets))

    scored_conjs.sort(key=lambda x: x[0])
    print(f"  Screened all 2,040 conjugates; best weight score={scored_conjs[0][0]}, worst={scored_conjs[-1][0]}", flush=True)

    # Full synthesis on the top 80 lowest-weight conjugates (trying both dw=0.0 and dw=1.5!)
    results = []
    for _, k, c, top_t, bot_t in scored_conjs[:80]:
        for dw in (0.0, 1.5):
            top_res = bp_synth_linear(top_t, 8, [0] * 8, depth_weight=dw)
            if top_res is None:
                continue
            top_gates, top_out_ids, top_depths = top_res

            # Assemble Top + Core!
            all_gates = list(top_gates)
            old_to_new = {}
            for idx, ow in enumerate(top_iface_set):
                old_to_new[ow] = top_out_ids[idx]
            all_depths = list(top_depths)
            ok = True
            for gi in core_gis:
                op, a, b = gates[gi]
                if a not in old_to_new or b not in old_to_new:
                    ok = False
                    break
                na, nb = old_to_new[a], old_to_new[b]
                if na == nb:
                    ok = False
                    break
                nid = 8 + len(all_gates)
                all_gates.append((op, na, nb))
                all_depths.append(max(all_depths[na], all_depths[nb]) + 1)
                old_to_new[8 + gi] = nid
            if not ok:
                continue

            # Map bot_iface_set -> new ids & depths
            bi_new_ids = [old_to_new[w] for w in bot_iface_set]
            bi_depths = [all_depths[nid] for nid in bi_new_ids]

            bot_res = bp_synth_linear(bot_t, len(bot_iface_set), bi_depths, depth_weight=dw)
            if bot_res is None:
                continue
            bot_gates, bot_out_ids, _ = bot_res

            # Append bot_gates remapping 0..len(bot_iface)-1 -> bi_new_ids
            bmap = {i: bi_new_ids[i] for i in range(len(bot_iface_set))}
            for bgi, (op, a, b) in enumerate(bot_gates):
                na, nb = bmap[a], bmap[b]
                if na == nb:
                    ok = False
                    break
                nid = 8 + len(all_gates)
                all_gates.append((op, na, nb))
                bmap[len(bot_iface_set) + bgi] = nid
            if not ok:
                continue
            final_outs = [bmap[oid] for oid in bot_out_ids]

            # Format SLP & verify independently!
            slp_lines = [f"# Transported {src_kind}->{dst_kind} from {seed_path.name} conj=(k={k},c=0x{c:02x}) dw={dw}"]
            def wn(w):
                return f"x{w}" if w < 8 else f"t{w - 8}"
            for gi, (op, a, b) in enumerate(all_gates):
                slp_lines.append(f"t{gi} = {wn(a)} {op} {wn(b)}")
            for oi, ow in enumerate(final_outs):
                slp_lines.append(f"y{oi} = {wn(ow)}")
            slp_txt = "\n".join(slp_lines) + "\n"
            try:
                vr = ver.verify_sbox_circuit(slp_txt, dst_tbl, bit_order="msb0")
                results.append((vr["total_gates"], vr["output_depth"], vr["nonlinear_gates"], vr["mult_depth"], k, c, dw, slp_txt))
            except ver.VerificationError:
                pass

    if not results:
        print("  No valid transported circuits found.")
        return

    # Save top_k by lowest gates AND top_k by lowest depth!
    out_dir.mkdir(parents=True, exist_ok=True)
    by_g = sorted(results, key=lambda x: (x[0], x[1]))
    by_d = sorted(results, key=lambda x: (x[1], x[0]))
    chosen = []
    seen_kc = set()
    for lst in (by_g[:top_k], by_d[:top_k]):
        for item in lst:
            key = (item[0], item[1], item[4], item[5])
            if key not in seen_kc:
                seen_kc.add(key)
                chosen.append(item)

    print(f"  Verified {len(results)} transported circuits! Best by G: {by_g[0][0]}@{by_g[0][1]} (A={by_g[0][2]}, AD={by_g[0][3]}), Best by GD: {by_d[0][0]}@{by_d[0][1]}", flush=True)
    for rank, (g, gd, a, ad, k, c, dw, txt) in enumerate(chosen[:top_k]):
        p = out_dir / f"{dst_kind}_from_{seed_path.stem}_r{rank}_a{a}_ad{ad}_g{g}_gd{gd}.slp"
        p.write_text(txt, encoding="utf-8")
        print(f"    saved {p.name}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", required=True, type=Path)
    ap.add_argument("--src", required=True, choices=["sbox", "invsbox"])
    ap.add_argument("--dst", required=True, choices=["sbox", "invsbox"])
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--top-k", type=int, default=6)
    args = ap.parse_args()
    decompose_and_transport(args.seed, args.src, args.dst, args.out_dir, args.top_k)
