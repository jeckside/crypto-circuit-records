"""G2: Exact General Automorphism Finder Aut(M) and Subgroup Lattice Discovery
for arbitrary m x n GF(2) matrices (100% general, zero hardcoded cipher knowledge).

Computes permutation automorphisms (P, Q) in S_m x S_n satisfying P M Q^{-1} = M
via 1-WL bipartite equitable partition refinement + individualization-refinement search.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

from circuit_core import matrix_path_for_map, parse_matrix_file


def _refine_bipartite(
    row_adj: List[List[int]],
    col_adj: List[List[int]],
    r_col: List[int],
    c_col: List[int],
) -> Tuple[List[int], List[int]]:
    """1-WL equitable partition refinement on bipartite adjacency graph of M."""
    m = len(row_adj)
    n = len(col_adj)
    r_col = list(r_col)
    c_col = list(c_col)
    for _ in range(m + n):
        # Refine rows by (old_color, sorted multiset of neighbor col colors)
        r_sig: Dict[Tuple, int] = {}
        new_r = [0] * m
        for i in range(m):
            sig = (r_col[i], tuple(sorted(c_col[j] for j in row_adj[i])))
            cid = r_sig.get(sig)
            if cid is None:
                cid = len(r_sig)
                r_sig[sig] = cid
            new_r[i] = cid

        c_sig: Dict[Tuple, int] = {}
        new_c = [0] * n
        for j in range(n):
            sig = (c_col[j], tuple(sorted(new_r[i] for i in col_adj[j])))
            cid = c_sig.get(sig)
            if cid is None:
                cid = len(c_sig)
                c_sig[sig] = cid
            new_c[j] = cid

        if new_r == r_col and new_c == c_col:
            break
        r_col, c_col = new_r, new_c
    return r_col, c_col


def find_automorphisms(
    n_cols: int,
    rows: Sequence[int],
    max_group_size: int = 256,
) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Find exact automorphisms (P, Q) such that row_{P[i]} has bit Q[j] == row_i bit j.
    Equivalently: Q maps input bit j -> Q[j], and P maps output row i -> P[i].
    """
    m = len(rows)
    n = n_cols
    row_adj: List[List[int]] = []
    col_adj: List[List[int]] = [[] for _ in range(n)]
    for i, mask in enumerate(rows):
        nb = []
        x = mask
        while x:
            lsb = x & -x
            j = lsb.bit_length() - 1
            nb.append(j)
            col_adj[j].append(i)
            x ^= lsb
        row_adj.append(nb)

    r0 = [len(row_adj[i]) for i in range(m)]
    c0 = [len(col_adj[j]) for j in range(n)]
    r0, c0 = _refine_bipartite(row_adj, col_adj, r0, c0)

    # Check exact isomorphism condition for a candidate (P, Q)
    row_set = set(rows)

    def _verify_pq(P: Tuple[int, ...], Q: Tuple[int, ...]) -> bool:
        for i in range(m):
            mapped = 0
            for j in row_adj[i]:
                mapped |= 1 << Q[j]
            if mapped != rows[P[i]]:
                return False
        return True

    def _cells(colors: List[int]) -> Dict[int, List[int]]:
        d: Dict[int, List[int]] = defaultdict(list)
        for idx, c in enumerate(colors):
            d[c].append(idx)
        return d

    found: List[Tuple[Tuple[int, ...], Tuple[int, ...]]] = []
    seen_q = set()

    def _search(
        ra: List[int],
        ca: List[int],
        rb: List[int],
        cb: List[int],
    ) -> None:
        if len(found) >= max_group_size:
            return
        # Check color histograms match
        ca_cells = _cells(ca)
        cb_cells = _cells(cb)
        if len(ca_cells) != len(cb_cells):
            return
        ra_cells = _cells(ra)
        rb_cells = _cells(rb)
        if len(ra_cells) != len(rb_cells):
            return
        for k, v in ra_cells.items():
            if len(rb_cells.get(k, ())) != len(v):
                return
        for k, v in ca_cells.items():
            if len(cb_cells.get(k, ())) != len(v):
                return

        # Discrete partition?
        if len(ra_cells) == m and len(ca_cells) == n:
            P = [0] * m
            for i in range(m):
                P[i] = rb_cells[ra[i]][0]
            Q = [0] * n
            for j in range(n):
                Q[j] = cb_cells[ca[j]][0]
            Pt, Qt = tuple(P), tuple(Q)
            if Qt not in seen_q and _verify_pq(Pt, Qt):
                seen_q.add(Qt)
                found.append((Pt, Qt))
            return

        # Choose smallest non-trivial cell (prefer rows then cols)
        best_kind = None
        best_c = -1
        best_sz = 10**9
        for c, verts in ra_cells.items():
            if 1 < len(verts) < best_sz:
                best_sz = len(verts)
                best_c = c
                best_kind = "r"
        for c, verts in ca_cells.items():
            if 1 < len(verts) < best_sz:
                best_sz = len(verts)
                best_c = c
                best_kind = "c"

        if best_kind == "r":
            u = ra_cells[best_c][0]
            new_col = max(ra) + 1
            ra_next = list(ra)
            ra_next[u] = new_col
            ra_next, ca_next = _refine_bipartite(row_adj, col_adj, ra_next, ca)
            # Note: need canonical color alignment! Use synchronized color-renumbering by refinement step!
            for v in rb_cells[best_c]:
                rb_next = list(rb)
                rb_next[v] = new_col
                ra2, ca2, rb2, cb2 = _sync_refine(row_adj, col_adj, ra, ca, rb, cb, "r", u, v)
                if ra2 is not None:
                    _search(ra2, ca2, rb2, cb2)
        else:
            u = ca_cells[best_c][0]
            for v in cb_cells[best_c]:
                ra2, ca2, rb2, cb2 = _sync_refine(row_adj, col_adj, ra, ca, rb, cb, "c", u, v)
                if ra2 is not None:
                    _search(ra2, ca2, rb2, cb2)

    def _sync_refine(
        row_adj: List[List[int]],
        col_adj: List[List[int]],
        ra: List[int],
        ca: List[int],
        rb: List[int],
        cb: List[int],
        kind: str,
        u: int,
        v: int,
    ):
        ra = list(ra)
        ca = list(ca)
        rb = list(rb)
        cb = list(cb)
        if kind == "r":
            nc = max(ra) + 1
            ra[u] = nc
            rb[v] = nc
        else:
            nc = max(ca) + 1
            ca[u] = nc
            cb[v] = nc

        for _ in range(m + n):
            # Shared signature dictionary across A and B so colors stay canonically aligned!
            rsig_map: Dict[Tuple, int] = {}
            nra = [0] * m
            nrb = [0] * m
            for i in range(m):
                sa = (ra[i], tuple(sorted(ca[j] for j in row_adj[i])))
                cid = rsig_map.get(sa)
                if cid is None:
                    cid = len(rsig_map)
                    rsig_map[sa] = cid
                nra[i] = cid
            for i in range(m):
                sb = (rb[i], tuple(sorted(cb[j] for j in row_adj[i])))
                cid = rsig_map.get(sb)
                if cid is None:
                    return None, None, None, None
                nrb[i] = cid
            # Check equal counts
            cnt_a = [0] * len(rsig_map)
            cnt_b = [0] * len(rsig_map)
            for x in nra:
                cnt_a[x] += 1
            for x in nrb:
                cnt_b[x] += 1
            if cnt_a != cnt_b:
                return None, None, None, None

            csig_map: Dict[Tuple, int] = {}
            nca = [0] * n
            ncb = [0] * n
            for j in range(n):
                sa = (ca[j], tuple(sorted(nra[i] for i in col_adj[j])))
                cid = csig_map.get(sa)
                if cid is None:
                    cid = len(csig_map)
                    csig_map[sa] = cid
                nca[j] = cid
            for j in range(n):
                sb = (cb[j], tuple(sorted(nrb[i] for i in col_adj[j])))
                cid = csig_map.get(sb)
                if cid is None:
                    return None, None, None, None
                ncb[j] = cid
            cc_a = [0] * len(csig_map)
            cc_b = [0] * len(csig_map)
            for x in nca:
                cc_a[x] += 1
            for x in ncb:
                cc_b[x] += 1
            if cc_a != cc_b:
                return None, None, None, None

            if nra == ra and nca == ca and nrb == rb and ncb == cb:
                break
            ra, ca, rb, cb = nra, nca, nrb, ncb
        return ra, ca, rb, cb

    _search(r0, c0, r0, c0)
    return found


def perm_compose(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    """Apply b then a: (a o b)[i] = a[b[i]]."""
    return tuple(a[b[i]] for i in range(len(a)))


def perm_order(p: Tuple[int, ...]) -> int:
    cur = p
    ident = tuple(range(len(p)))
    k = 1
    while cur != ident:
        cur = perm_compose(p, cur)
        k += 1
    return k


def apply_q_to_mask(mask: int, q: Tuple[int, ...]) -> int:
    out = 0
    x = mask
    while x:
        lsb = x & -x
        j = lsb.bit_length() - 1
        out |= 1 << q[j]
        x ^= lsb
    return out


def orbit_rep(mask: int, q_group: Sequence[Tuple[int, ...]]) -> Tuple[int, int]:
    """Return (canonical_min_rep, orbit_size) for mask under group q_group."""
    seen = set()
    best = mask
    for q in q_group:
        mv = apply_q_to_mask(mask, q)
        if mv < best:
            best = mv
        seen.add(mv)
    return best, len(seen)


if __name__ == "__main__":
    maps = [
        "khazad",
        "fox-mu8",
        "grostl",
        "whirlpool-maelstrom",
        "bkl16-8x8-gf256",
        "ls16-8x8-gf256",
        "ss17-8x8-gf256",
        "klsw17-m-8x8-gf256",
        "klsw17-m-8x8-gf256-inv",
        "jpst17-8x8-gf256-inv",
        "skop15-8x8-gf256-inv",
        "aes-mixcolumns",
        "aes-invmixcolumns",
        "aes-mc-invmc-combined",
        "aria",
    ]
    print(f"{'map':26s} {'dim':7s} {'|Aut(M)|':>8s} {'max_ord':>7s} {'in_orbs':>7s} {'out_orbs':>8s}")
    for m in maps:
        n, r, rows = parse_matrix_file(matrix_path_for_map(m))
        auts = find_automorphisms(n, rows, max_group_size=128)
        qs = [q for _, q in auts]
        max_o = max((perm_order(q) for q in qs), default=1)
        in_orbs = len({orbit_rep(1 << j, qs)[0] for j in range(n)})
        out_orbs = len({orbit_rep(row, qs)[0] for row in rows})
        print(f"{m:26s} {r:3d}x{n:<3d} {len(auts):8d} {max_o:7d} {in_orbs:7d} {out_orbs:8d}")
