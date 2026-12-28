#!/usr/bin/env python3
"""
Self-contained zero-float exact rational verifier for:
  "A Universal Finite-Order Flag-Algebra Barrier for Weighted Hypergraph Turan Densities"

Author: Chucheng Xiang <xcc2020@mail.ustc.edu.cn> (ORCID: 0009-0000-3310-5528)
License: MIT

Dependencies: Python 3 standard library only (no floating-point arithmetic is used
in any verification check, and no `assert`-only checks are used so every check
remains strictly enforced under both `python3 -I` and `python3 -O`; all checks use
exact fractions.Fraction arithmetic and exact rational pivoted LDL^T
positive-semidefiniteness certification).
"""

import itertools
import time
from fractions import Fraction


def require(cond, msg="Verification check failed"):
    """Unconditional verification check that cannot be stripped by `python3 -O`."""
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


# =============================================================================
# Exact rational linear algebra utilities (zero floating-point arithmetic)
# =============================================================================

def exact_ldlt_psd(mat):
    """Certify positive semidefiniteness of a symmetric matrix of Fractions
    via exact rational pivoted LDL^T elimination.

    Returns (is_psd, rank, pivots) where pivots is the list of strictly
    positive rational pivots encountered.
    """
    n = len(mat)
    for i in range(n):
        for j in range(i + 1, n):
            if mat[i][j] != mat[j][i]:
                raise ValueError(f"Matrix not symmetric at ({i},{j})")
    A = [row[:] for row in mat]
    pivots = []
    for k in range(n):
        piv = None
        for i in range(k, n):
            if A[i][i] < 0:
                return False, len(pivots), pivots
            if A[i][i] > 0:
                piv = i
                break
        if piv is None:
            for i in range(k, n):
                for j in range(k, n):
                    if A[i][j] != 0:
                        return False, len(pivots), pivots
            return True, len(pivots), pivots
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            for i in range(n):
                A[i][k], A[i][piv] = A[i][piv], A[i][k]
        d = A[k][k]
        pivots.append(d)
        for i in range(k + 1, n):
            aik = A[i][k]
            if aik == 0:
                continue
            fac = aik / d
            for j in range(i, n):
                akj = A[k][j]
                if akj != 0:
                    val = A[i][j] - fac * akj
                    A[i][j] = val
                    A[j][i] = val
            A[i][k] = Fraction(0)
            A[k][i] = Fraction(0)
    return True, len(pivots), pivots


def exact_solve_range(M, w):
    """Exact rational test of w in Range(M) for symmetric matrix M and vector w.

    Returns (in_range, z, w_dot_z) where M z == w if in_range is True, and
    w_dot_z = w^T z = w^T M^+ w (independent of the choice of solution z when
    M is symmetric and w in Range(M)).
    """
    n = len(M)
    aug = [M[i][:] + [w[i]] for i in range(n)]
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        if piv != row:
            aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        for j in range(col, n + 1):
            aug[row][j] /= pv
        for r in range(n):
            if r != row and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(col, n + 1):
                    aug[r][j] -= fac * aug[row][j]
        piv_cols.append((row, col))
        row += 1
    for r in range(row, n):
        if aug[r][n] != 0:
            return False, None, None
    z = [Fraction(0)] * n
    for r, c in piv_cols:
        z[c] = aug[r][n]
    # Double-check M z == w identically
    for i in range(n):
        s = sum(M[i][j] * z[j] for j in range(n))
        require(s == w[i], f"Residual at row {i}: {s} != {w[i]}")
    w_dot_z = sum(w[i] * z[i] for i in range(n))
    return True, z, w_dot_z


def fmt_frac(q, digits=8):
    """Format a Fraction with exact ratio (if compact) and rounded decimal."""
    sign = "-" if q < 0 else ""
    aq = abs(q)
    scale = 10 ** digits
    scaled = (aq.numerator * scale + aq.denominator // 2) // aq.denominator
    whole, frac = divmod(scaled, scale)
    dec = f"{sign}{whole}.{frac:0{digits}d}"
    if len(str(q.numerator)) <= 12 and len(str(q.denominator)) <= 12:
        return f"{q} ({dec})"
    return f"~{dec} (exact rational, {len(str(q.denominator))}-digit denom)"


# =============================================================================
# Suite 1: Combinatorial verification of Condition (*_k)
# =============================================================================

def verify_suite_1():
    print("=" * 78)
    print("SUITE 1: Exhaustive verification of 3-partite balance Condition (*_k)")
    print("=" * 78)

    def max_star_val(v, edges, k):
        max_val = -10**9
        for assign in itertools.product((0, 1, 2, 3), repeat=v):
            e_cross = 0
            b_rep = 0
            for a, b, c in edges:
                ca, cb, cc = assign[a], assign[b], assign[c]
                if {ca, cb, cc} == {1, 2, 3}:
                    e_cross += 1
                elif (ca == cb and ca != 0) or (ca == cc and ca != 0) or (cb == cc and cb != 0):
                    b_rep += 1
            val = e_cross - k * b_rep
            if val > max_val:
                max_val = val
        return max_val

    families = [
        ("K_4^(3)", 4, [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)], True, True),
        ("K_4^(3)-", 4, [(0, 1, 2), (0, 1, 3), (0, 2, 3)], True, True),
        ("F_5", 5, [(0, 1, 2), (0, 1, 3), (2, 3, 4)], True, True),
        ("K_5^(3)", 5, list(itertools.combinations(range(5), 3)), True, True),
        ("K_5^(3)-", 5, list(itertools.combinations(range(5), 3))[:-1], True, True),
        ("C_5^(3)", 5, [(0, 1, 2), (1, 2, 3), (2, 3, 4), (3, 4, 0), (4, 0, 1)], True, True),
        ("F_7 (Fano)", 7, [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)], True, True),
        ("F_{3,2}", 5, [(0, 1, 2), (0, 1, 3), (0, 1, 4), (2, 3, 4)], False, True),
        ("K_{1,1,2}^(3)", 4, [(0, 1, 2), (0, 1, 3)], False, False),
        ("P_2^(3)", 5, [(0, 1, 2), (2, 3, 4)], False, False),
        ("M_2^(3)", 6, [(0, 1, 2), (3, 4, 5)], False, False),
        ("C_6^(3)", 6, [(0, 1, 2), (1, 2, 3), (2, 3, 4), (3, 4, 5), (4, 5, 0), (5, 0, 1)], False, False),
    ]
    for name, v, edges, exp_k1, exp_k2 in families:
        m1 = max_star_val(v, edges, 1)
        m2 = max_star_val(v, edges, 2)
        require((m1 <= 1) == exp_k1, f"Unexpected k=1 result for {name}: {m1}")
        require((m2 <= 1) == exp_k2, f"Unexpected k=2 result for {name}: {m2}")
        print(f"  {name:15s} (v={v}, e={len(edges):2d}): max(*_1)={m1:2d} ({'PASS' if m1<=1 else 'FAIL'}), "
              f"max(*_2)={m2:2d} ({'PASS' if m2<=1 else 'FAIL'})")
    print("  [PASS] All 12 hypergraph families verified exhaustively over all 4^v assignments.\n")


# =============================================================================
# Order-5 exact rational engine for both (K_4^(3), 6) and (F_5, 5)
# =============================================================================

def build_order5_exact(problem):
    """Enumerate all non-isomorphic admissible {0,1,2}-weighted 5-vertex 3-graphs
    and build exact integer moment tensors for all 5 Order-5 blocks:
      s1_m3 (scale 30), s2_m3 (scale 120), s3_m4_c{0,1,2} (scale 120).
    """
    tri5 = list(itertools.combinations(range(5), 3))
    t5_idx = {t: i for i, t in enumerate(tri5)}
    p5 = [
        [t5_idx[tuple(sorted((p[a], p[b], p[c])))] for a, b, c in tri5]
        for p in itertools.permutations(range(5))
    ]
    if problem == "K4":
        forb = [[t5_idx[t] for t in itertools.combinations(q, 3)]
                for q in itertools.combinations(range(5), 4)]
        max_sum = 5
    elif problem == "F5":
        forb_set = set()
        for perm in itertools.permutations(range(5)):
            a, b, c, d, e = perm
            forb_set.add(tuple(sorted([
                t5_idx[tuple(sorted((a, b, c)))],
                t5_idx[tuple(sorted((a, b, d)))],
                t5_idx[tuple(sorted((c, d, e)))],
            ])))
        forb = sorted(forb_set)
        max_sum = 4
    else:
        raise ValueError(problem)

    t2f = [[] for _ in range(10)]
    for fi, ft in enumerate(forb):
        for ti in ft:
            t2f[ti].append(fi)

    seen = set()
    w = [0] * 10
    fsum = [0] * len(forb)

    def bt(i):
        if i == 10:
            seen.add(min(tuple(w[k] for k in mp) for mp in p5))
            return
        for val in (0, 1, 2):
            if all(fsum[fi] + val <= max_sum for fi in t2f[i]):
                w[i] = val
                for fi in t2f[i]:
                    fsum[fi] += val
                bt(i + 1)
                for fi in t2f[i]:
                    fsum[fi] -= val

    bt(0)
    G5 = sorted(seen)
    G5_idx = {g: i for i, g in enumerate(G5)}
    N5 = len(G5)

    # Sparse integer moment entries: for each block, list of dicts {(a,b): count} per graph
    s1_entries = []
    s2_entries = []
    for g in G5:
        d1 = {}
        for v0 in range(5):
            rem = [v for v in range(5) if v != v0]
            for S1 in itertools.combinations(rem, 2):
                S2 = tuple(v for v in rem if v not in S1)
                a = g[t5_idx[tuple(sorted((v0, S1[0], S1[1])))]]
                b = g[t5_idx[tuple(sorted((v0, S2[0], S2[1])))]]
                d1[(a, b)] = d1.get((a, b), 0) + 1
        s1_entries.append(d1)

        d2 = {}
        for v0, v1, u, v in itertools.permutations(range(5), 4):
            a = g[t5_idx[tuple(sorted((v0, v1, u)))]]
            b = g[t5_idx[tuple(sorted((v0, v1, v)))]]
            d2[(a, b)] = d2.get((a, b), 0) + 1
        s2_entries.append(d2)

    blocks = [
        ("s1_m3", 3, Fraction(30), s1_entries, 1),
        ("s2_m3", 3, Fraction(120), s2_entries, 1),
    ]
    for c in (0, 1, 2):
        fl_set = set()
        for g in G5:
            for v0, v1, v2, u, v in itertools.permutations(range(5)):
                if g[t5_idx[tuple(sorted((v0, v1, v2)))]] == c:
                    fl_set.add((
                        g[t5_idx[tuple(sorted((v0, v1, u)))]],
                        g[t5_idx[tuple(sorted((v0, v2, u)))]],
                        g[t5_idx[tuple(sorted((v1, v2, u)))]],
                    ))
        fl = sorted(fl_set)
        fi_map = {f: i for i, f in enumerate(fl)}
        f1_pos = fi_map.get((1, 1, 1), None)
        entries = []
        for g in G5:
            dc = {}
            for v0, v1, v2, u, v in itertools.permutations(range(5)):
                if g[t5_idx[tuple(sorted((v0, v1, v2)))]] != c:
                    continue
                fa = fi_map[(
                    g[t5_idx[tuple(sorted((v0, v1, u)))]],
                    g[t5_idx[tuple(sorted((v0, v2, u)))]],
                    g[t5_idx[tuple(sorted((v1, v2, u)))]],
                )]
                fb = fi_map[(
                    g[t5_idx[tuple(sorted((v0, v1, v)))]],
                    g[t5_idx[tuple(sorted((v0, v2, v)))]],
                    g[t5_idx[tuple(sorted((v1, v2, v)))]],
                )]
                dc[(fa, fb)] = dc.get((fa, fb), 0) + 1
            entries.append(dc)
        blocks.append((f"s3_m4_c{c}", len(fl), Fraction(120), entries, f1_pos))

    return tri5, t5_idx, p5, G5, G5_idx, blocks


def eval_moment_matrix_exact(dist, nf, scale, entries):
    M = [[Fraction(0)] * nf for _ in range(nf)]
    for gi, prob in dist.items():
        if prob == 0:
            continue
        w = prob / scale
        for (a, b), cnt in entries[gi].items():
            M[a][b] += w * cnt
    return M


def check_step_hypergraphon_exact(K, wf, problem):
    """Exhaustively check admissibility of a step-function hypergraphon on K parts
    over ALL K^4 (for K_4^(3)) or K^5 (for F_5) part tuples with repetition.
    """
    if problem == "K4":
        for a, b, c, d in itertools.product(range(K), repeat=4):
            s = wf(a, b, c) + wf(a, b, d) + wf(a, c, d) + wf(b, c, d)
            require(s <= 5, f"K4 violation on {(a,b,c,d)}: sum={s}")
    elif problem == "F5":
        for a, b, c, d, e in itertools.product(range(K), repeat=5):
            s = wf(a, b, c) + wf(a, b, d) + wf(c, d, e)
            require(s <= 4, f"F5 violation on {(a,b,c,d,e)}: sum={s}")
    else:
        raise ValueError(f"Unknown problem: {problem}")


def check_step_vertex_degrees_exact(n_u, e0_target, b, tau, wf):
    """Certify the exact per-vertex weight-degree identities in Theorem 1.3(c)
    for W_{F}^(b)(tau) (k = 1, w_low = 0):
      - v in D or U \\ e0: d_2(v) == 0 < d_0(v)
      - v in e0: d_2(v) == 2 * b * tau^2 <= 2 * tau^2 < 2 * tau - tau^2 <= d_0(v)
    """
    K = n_u + 1
    pw = [tau] * n_u + [Fraction(1) - n_u * tau]
    require(sum(pw) == Fraction(1), "Part weights do not sum to 1")
    require(all(w > 0 for w in pw), "Non-positive part weight")
    e0_set = set(e0_target)
    for v in range(K):
        d0 = Fraction(0)
        d2 = Fraction(0)
        for x in range(K):
            for y in range(K):
                w = wf(v, x, y)
                if w == 0:
                    d0 += pw[x] * pw[y]
                elif w == 2:
                    d2 += pw[x] * pw[y]
        if v == n_u:
            require(d2 == Fraction(0), f"Expected d2(D) == 0, got {d2}")
            require(d0 == n_u * tau * tau, f"Unexpected d0(D): {d0}")
            require(d2 < d0, f"Failed d2(D) < d0(D): {d2} vs {d0}")
        elif v not in e0_set:
            require(d2 == Fraction(0), f"Expected d2({v}) == 0, got {d2}")
            require(d0 >= 2 * tau - tau * tau, f"Unexpected d0({v}): {d0}")
            require(d2 < d0, f"Failed d2({v}) < d0({v}): {d2} vs {d0}")
        else:
            exp_d2 = Fraction(2 * b) * tau * tau
            require(d2 == exp_d2, f"Expected d2({v}) == {exp_d2} for b={b}, got {d2}")
            require(d2 <= 2 * tau * tau, f"d2({v}) > 2*tau^2")
            require(2 * tau * tau < 2 * tau - tau * tau, "Failed 2*tau^2 < 2*tau - tau^2")
            require(2 * tau - tau * tau <= d0, f"Failed 2*tau - tau^2 <= d0({v})")
            require(d2 < d0, f"Failed d2({v}) < d0({v}): {d2} vs {d0}")


def hypergraphon_dist_exact_N5(tri5, p5, G5_idx, part_weights, wf):
    """Exact rational 5-vertex subgraph distribution of a step-function hypergraphon."""
    K = len(part_weights)
    require(sum(part_weights) == Fraction(1), "Part weights must sum to 1")
    require(all(pw > 0 for pw in part_weights), "All part weights must be positive")
    dist = {}
    for tup in itertools.product(range(K), repeat=5):
        prob = Fraction(1)
        for p in tup:
            prob *= part_weights[p]
        w_vec = tuple(wf(tup[a], tup[b], tup[c]) for a, b, c in tri5)
        c_vec = min(tuple(w_vec[i] for i in mp) for mp in p5)
        gi = G5_idx[c_vec]
        dist[gi] = dist.get(gi, Fraction(0)) + prob
    require(sum(dist.values()) == Fraction(1), "Subgraph distribution must sum to 1")
    return dist


def make_theorem1_wf(n_u, e0_target, b):
    """Modified Theorem 1.1 step-function hypergraphon W_F^(b)(tau) on n_u + 1 parts:
      parts 0..n_u-1 are U (size tau each), part n_u is D (size 1 - n_u*tau).
      - Any triple repeating a part in U (even with 3rd vertex in D) has weight 0.
      - Cross triple e0_target in U has weight 2 if b == 1 else 1.
      - All other triples have weight 1.
    Valid simultaneously for ALL 3-graphs satisfying Condition (*_1), including
    both K_4^(3) and F_5!
    """
    def wf(i, j, k):
        # Repeat a part in U (parts < n_u)?
        if (i == j and i < n_u) or (i == k and i < n_u) or (j == k and j < n_u):
            return 0
        if b == 1 and tuple(sorted((i, j, k))) == e0_target:
            return 2
        return 1
    return wf


def verify_order5_theorem1(problem, suite_label):
    print("=" * 78)
    print(f"{suite_label}: Zero-float exact rational Theorem 1.1 at Order 5 for ({problem}, {'6' if problem=='K4' else '5'})")
    print("=" * 78)
    tri5, t5_idx, p5, G5, G5_idx, blocks = build_order5_exact(problem)
    N5 = len(G5)
    print(f"  Admissible 5-vertex graphs: {N5}")

    # Build x_int from Theorem 1.1 step-function hypergraphons (with w(u,u,D)=0)
    # Cover all 3 flags in F_1(s=3, m=4, c=1) AND s=1, m=3 / s=2, m=3
    tau_vals = [Fraction(1, 20), Fraction(1, 10)]
    comps = []
    for tau in tau_vals:
        for b in (0, 1):
            # Mode s=3, k0=1: 4 parts in U (0,1,2,3) + D=4
            pw4 = [tau, tau, tau, tau, Fraction(1) - 4 * tau]
            for e0 in [(0, 1, 3), (0, 2, 3), (1, 2, 3)]:
                wf = make_theorem1_wf(4, e0, b)
                if tau == tau_vals[0]:
                    check_step_hypergraphon_exact(5, wf, problem)
                check_step_vertex_degrees_exact(4, e0, b, tau, wf)
                comps.append(hypergraphon_dist_exact_N5(tri5, p5, G5_idx, pw4, wf))
            # Mode s=1, k0=2 (also covers s=2, k0=1): 3 parts in U (0,1,2) + D=3
            pw3 = [tau, tau, tau, Fraction(1) - 3 * tau]
            wf3 = make_theorem1_wf(3, (0, 1, 2), b)
            if tau == tau_vals[0]:
                check_step_hypergraphon_exact(4, wf3, problem)
            check_step_vertex_degrees_exact(3, (0, 1, 2), b, tau, wf3)
            comps.append(hypergraphon_dist_exact_N5(tri5, p5, G5_idx, pw3, wf3))

    n_comps = Fraction(len(comps))
    x_int = {}
    for comp in comps:
        for gi, prob in comp.items():
            x_int[gi] = x_int.get(gi, Fraction(0)) + prob / n_comps
    require(sum(x_int.values()) == Fraction(1), "x_int probabilities must sum to 1")

    # Verify M_02(W) - M_00(W) < 0 for every component W (used in Theorem 1.3(c) No-Go check!)
    s1_scale, s1_entries = blocks[0][2], blocks[0][3]
    for idx_c, comp in enumerate(comps):
        M1_c = eval_moment_matrix_exact(comp, 3, s1_scale, s1_entries)
        require(M1_c[0][2] - M1_c[0][0] < 0, f"Component {idx_c} failed M_02 < M_00!")

    g0_idx = G5_idx[(1,) * 10]
    g1_idx = G5_idx[(1,) * 9 + (2,)]
    gall0_idx = G5_idx[(0,) * 10]

    # Exact range inclusion w_sigma in Range(M_sigma(x_int)) and exact C_sigma
    C_max = Fraction(0)
    for nm, nf, scale, entries, f1_pos in blocks:
        M_int = eval_moment_matrix_exact(x_int, nf, scale, entries)
        ok_int, rnk_int, _ = exact_ldlt_psd(M_int)
        require(ok_int, f"x_int failed PSD on {nm}")
        if nm in ("s1_m3", "s2_m3", "s3_m4_c1"):
            P_g1 = eval_moment_matrix_exact({g1_idx: Fraction(1)}, nf, scale, entries)
            v = [P_g1[f1_pos][j] if j != f1_pos else Fraction(0) for j in range(nf)]
            w_sig = v[:]
            w_sig[f1_pos] = -sum(v)
            in_rng, _, C_sig = exact_solve_range(M_int, w_sig)
            require(in_rng, f"Range inclusion FAILED on {nm}!")
            if C_sig > C_max:
                C_max = C_sig
            print(f"  Block {nm:8s}: M_int PSD (rank {rnk_int:2d}/{nf:2d}), w_sigma in Range(M_int) EXACT, C_sigma = {fmt_frac(C_sig, 4)}")
        else:
            P_g1 = eval_moment_matrix_exact({g1_idx: Fraction(1)}, nf, scale, entries)
            ok_g1, _, _ = exact_ldlt_psd(P_g1)
            require(ok_g1, f"P[G1] not PSD on Case-1 block {nm}")
            print(f"  Block {nm:8s}: Case-1 block, M_int PSD (rank {rnk_int:2d}/{nf:2d}), P[G1] PSD EXACT")

    if problem == "K4":
        require(C_max == Fraction(132032320000, 250966707), f"Unexpected K4 C_max: {C_max}")

    # Exact Schur-complement witness x^(alpha)
    def build_xa(alpha_val):
        beta_req = Fraction(200) * C_max * alpha_val * alpha_val
        scale_den = 10**12
        beta_num = (beta_req.numerator * scale_den + beta_req.denominator - 1) // beta_req.denominator
        beta_val = Fraction(beta_num, scale_den)
        require(beta_val >= beta_req, f"beta_val {beta_val} < beta_req {beta_req}")
        dist = {}
        for gi, prob in x_int.items():
            dist[gi] = dist.get(gi, Fraction(0)) + beta_val * prob
        dist[g1_idx] = dist.get(g1_idx, Fraction(0)) + Fraction(10) * alpha_val
        dist[g0_idx] = dist.get(g0_idx, Fraction(0)) + (Fraction(1) - Fraction(10) * alpha_val - beta_val)
        require(all(v >= 0 for v in dist.values()), "Negative probability in x^(alpha)")
        require(sum(dist.values()) == Fraction(1), "x^(alpha) probabilities do not sum to 1")
        return dist, beta_val

    alpha = Fraction(1, 100000)
    xa, beta = build_xa(alpha)

    dens_xa = sum(Fraction(sum(G5[gi]), 10) * v for gi, v in xa.items())
    pA_xa = sum(Fraction(G5[gi].count(2), 10) * v for gi, v in xa.items())
    pB_xa = sum(Fraction(G5[gi].count(0), 10) * v for gi, v in xa.items())
    require(dens_xa > Fraction(1), f"Density not > 1: {dens_xa}")
    require(dens_xa == Fraction(1) + pA_xa - pB_xa, "Density identity mismatch")

    for nm, nf, scale, entries, _ in blocks:
        M_xa = eval_moment_matrix_exact(xa, nf, scale, entries)
        ok, rnk, _ = exact_ldlt_psd(M_xa)
        require(ok, f"x^(alpha) failed exact LDL^T PSD on {nm}!")

    print(f"  Explicit exact rational x^(alpha) at alpha={alpha}, beta={fmt_frac(beta, 10)}:")
    print(f"    dens(x^(alpha)) = {fmt_frac(dens_xa, 10)} > 1 (EXACT)")
    print(f"    p(w=2) = {fmt_frac(pA_xa, 10)}, p(w=0) = {fmt_frac(pB_xa, 10)}")
    print(f"    ALL 5 Order-5 blocks certified PSD via exact rational LDL^T!")

    # Linear-inequality corollary: p(B) >= c * p(A) for c = 1/2 and c = 99/100
    for c_lin, alpha_c in [(Fraction(1, 2), Fraction(1, 100000)), (Fraction(99, 100), Fraction(1, 10000000))]:
        xa_c, _ = build_xa(alpha_c)
        pA_c = sum(Fraction(G5[gi].count(2), 10) * v for gi, v in xa_c.items())
        lam = c_lin * pA_c
        require(Fraction(0) < lam < Fraction(1), f"Invalid mixing weight lambda={lam}")
        x_mix = {gi: (Fraction(1) - lam) * v for gi, v in xa_c.items()}
        x_mix[gall0_idx] = x_mix.get(gall0_idx, Fraction(0)) + lam
        require(sum(x_mix.values()) == Fraction(1), "Mixed distribution does not sum to 1")
        pA_m = sum(Fraction(G5[gi].count(2), 10) * v for gi, v in x_mix.items())
        pB_m = sum(Fraction(G5[gi].count(0), 10) * v for gi, v in x_mix.items())
        dens_m = Fraction(1) + pA_m - pB_m
        require(pB_m >= c_lin * pA_m, f"Linear bound p(B) >= {c_lin} p(A) failed!")
        require(dens_m > Fraction(1), f"Mixed density not > 1 for c={c_lin}!")
        for nm, nf, scale, entries, _ in blocks:
            M_m = eval_moment_matrix_exact(x_mix, nf, scale, entries)
            ok, _, _ = exact_ldlt_psd(M_m)
            require(ok, f"Mixed x failed PSD on {nm} for c={c_lin}!")
        print(f"    Linear-inequality corollary c={str(c_lin):>6s} (alpha={alpha_c}): dens={fmt_frac(dens_m, 10)} > 1, "
              f"p(B) >= c*p(A) EXACT, ALL 5 blocks PSD!")

    # Stationarity diagnostic confirming bare x^(alpha) has Var_v(d_w(v)) > 0
    M1_xa = eval_moment_matrix_exact(xa, 3, s1_scale, s1_entries)
    u_xa = [Fraction(j) - dens_xa for j in range(3)]
    var_dw = sum(u_xa[i] * M1_xa[i][j] * u_xa[j] for i in range(3) for j in range(3))
    require(var_dw > 0, f"Expected Var_v(d_w) > 0, got {var_dw}")
    print(f"    No-Go check: all {len(comps)} hypergraphon components satisfy exact vertex-degree bounds and M_02(W) < M_00(W), "
          f"Var_v(d_w) = {fmt_frac(var_dw, 10)} > 0.")
    print(f"  [PASS] {suite_label} 100% verified in exact rational arithmetic.\n")
    return G5, G5_idx, blocks, C_max


# =============================================================================
# Suite 4: Exact rational Order-6 blocks (s=0, m=3 and s=2, m=4 Vandermonde size 2)
# =============================================================================

def verify_suite_4():
    print("=" * 78)
    print("SUITE 4: Zero-float exact rational Order-6 blocks (s=0,m=3 and s=2,m=4)")
    print("         valid simultaneously for (K_4^(3), 6) and (F_5, 5)")
    print("=" * 78)

    # 4a: Order-6 empty type s=0, m=3 (r=3, k0=3 -> 1 Vandermonde point suffices!)
    # 3 flags: edge weight 0, 1, 2.
    # On N=6: G0 has P0[G0] = e1 e1^T; G1 has 1 weight-2 edge and 19 weight-1 edges.
    # Out of C(6,3)=20 ordered disjoint pairs of 3-sets, 2 have {w=2, w=1} -> (1,2) and (2,1) each 1/20.
    P0_G0 = [[Fraction(0), Fraction(0), Fraction(0)],
             [Fraction(0), Fraction(1), Fraction(0)],
             [Fraction(0), Fraction(0), Fraction(0)]]
    P0_G1 = [[Fraction(0), Fraction(0), Fraction(0)],
             [Fraction(0), Fraction(18, 20), Fraction(1, 20)],
             [Fraction(0), Fraction(1, 20), Fraction(0)]]
    tau0 = Fraction(1, 10)
    pw0 = [tau0, tau0, tau0, Fraction(1) - 3 * tau0]
    wf0_1 = make_theorem1_wf(3, (0, 1, 2), 1)
    wf0_0 = make_theorem1_wf(3, (0, 1, 2), 0)
    check_step_hypergraphon_exact(4, wf0_1, "K4")
    check_step_hypergraphon_exact(4, wf0_1, "F5")

    def q_s0_exact(wf):
        q = [Fraction(0), Fraction(0), Fraction(0)]
        for i, j, k in itertools.product(range(4), repeat=3):
            q[wf(i, j, k)] += pw0[i] * pw0[j] * pw0[k]
        return q

    q1, q0 = q_s0_exact(wf0_1), q_s0_exact(wf0_0)
    delta0 = [q1[i] - q0[i] for i in range(3)]
    require(delta0 == [Fraction(0), -6 * tau0**3, 6 * tau0**3], f"Unexpected delta0: {delta0}")
    M0_int = [[Fraction(1, 2) * (q1[i] * q1[j] + q0[i] * q0[j]) for j in range(3)] for i in range(3)]
    w0 = [Fraction(0), Fraction(-1, 20), Fraction(1, 20)]
    in_rng0, _, C0 = exact_solve_range(M0_int, w0)
    require(in_rng0, "Range inclusion failed for Order-6 s=0, m=3")
    require(C0 == Fraction(2500, 9), f"Unexpected C0: {C0}")
    alpha0 = Fraction(1, 1000000)
    beta0 = Fraction(2) * Fraction(20)**2 * C0 * alpha0**2
    M0_xa = [[(Fraction(1) - 20 * alpha0 - beta0) * P0_G0[i][j] + 20 * alpha0 * P0_G1[i][j] + beta0 * M0_int[i][j]
              for j in range(3)] for i in range(3)]
    ok0, rnk0, _ = exact_ldlt_psd(M0_xa)
    require(ok0, "Order-6 s=0, m=3 failed exact LDL^T PSD")
    dens_int0 = Fraction(1, 2) * sum(Fraction(w) * (q1[w] + q0[w]) for w in range(3))
    dens_xa0 = (Fraction(1) - 20 * alpha0 - beta0) + 20 * alpha0 * Fraction(21, 20) + beta0 * dens_int0
    require(dens_xa0 > Fraction(1), f"Order-6 s=0, m=3 density not > 1: {dens_xa0}")
    print(f"  Order-6 s=0, m=3: Delta = 6*tau^3*(e_2 - e_1) EXACT, C_0 = {fmt_frac(C0, 4)},")
    print(f"    M_0(x^(alpha)) PSD (rank {rnk0}/3) via exact LDL^T, dens = {fmt_frac(dens_xa0, 10)} > 1.")

    # 4b: Order-6 s=2, m=4 (r=2, k0 in {1, 2}) — explicitly verifying Vandermonde size r-k0+1 = 2!
    # Labeled vertices 0, 1; unlabeled pair {u, v}. Flag canonicalized by swapping u <-> v:
    # tuple (w(0,1,u), w(0,1,v), w(0,u,v), w(1,u,v)).
    def flag_s2m4(p0, p1, pu, pv, wf):
        a = (wf(p0, p1, pu), wf(p0, p1, pv), wf(p0, pu, pv), wf(p1, pu, pv))
        b = (wf(p0, p1, pv), wf(p0, p1, pu), wf(p0, pv, pu), wf(p1, pv, pu))
        return min(a, b)

    # All flags on 4 parts (mode k0=1: V0=0, V1=1, A1=2, D=3, e0=(0,1,2)) and 5 parts (mode k0=2: V0=0, V1=1, A1=2, A2=3, D=4, e0=(0,2,3) and (1,2,3))
    wf_k1_1 = make_theorem1_wf(3, (0, 1, 2), 1)
    wf_k1_0 = make_theorem1_wf(3, (0, 1, 2), 0)
    wf_k2a_1 = make_theorem1_wf(4, (0, 2, 3), 1)
    wf_k2a_0 = make_theorem1_wf(4, (0, 2, 3), 0)
    wf_k2b_1 = make_theorem1_wf(4, (1, 2, 3), 1)
    wf_k2b_0 = make_theorem1_wf(4, (1, 2, 3), 0)
    check_step_hypergraphon_exact(5, wf_k2a_1, "K4")
    check_step_hypergraphon_exact(5, wf_k2a_1, "F5")

    # Enumerate all flags occurring on these hypergraphons + G0 + G1
    flag_set = {(1, 1, 1, 1), (1, 2, 1, 1), (1, 1, 2, 1), (1, 1, 1, 2)}
    for K, wfs in [(4, [wf_k1_1, wf_k1_0]), (5, [wf_k2a_1, wf_k2a_0, wf_k2b_1, wf_k2b_0])]:
        for wf in wfs:
            for tup in itertools.product(range(K), repeat=4):
                flag_set.add(flag_s2m4(*tup, wf))
    flags = sorted(flag_set)
    f_idx = {f: i for i, f in enumerate(flags)}
    nf = len(flags)

    def moment_s2m4(K, pw, wf):
        M = [[Fraction(0)] * nf for _ in range(nf)]
        for p0 in range(K):
            for p1 in range(K):
                w01 = pw[p0] * pw[p1]
                q = {}
                for pu in range(K):
                    for pv in range(K):
                        fi = f_idx[flag_s2m4(p0, p1, pu, pv, wf)]
                        q[fi] = q.get(fi, Fraction(0)) + pw[pu] * pw[pv]
                for i, qi in q.items():
                    for j, qj in q.items():
                        M[i][j] += w01 * qi * qj
        return M

    # First prove that a SINGLE value tau1 = 1/20 CANNOT recover e_{(1,2,1,1)} - e_{(1,1,1,1)} (Vandermonde size 2 is NECESSARY!)
    tau1, tau2 = Fraction(1, 20), Fraction(1, 10)
    pw_k1_t1 = [tau1, tau1, tau1, Fraction(1) - 3 * tau1]
    pw_k1_t2 = [tau2, tau2, tau2, Fraction(1) - 3 * tau2]
    M_single_k1 = [[Fraction(1, 2) * (a + b) for a, b in zip(r1, r0)]
                   for r1, r0 in zip(moment_s2m4(4, pw_k1_t1, wf_k1_1), moment_s2m4(4, pw_k1_t1, wf_k1_0))]
    target_k1 = [Fraction(0)] * nf
    target_k1[f_idx[(1, 2, 1, 1)]] = Fraction(1)
    target_k1[f_idx[(1, 1, 1, 1)]] = Fraction(-1)
    in_single, _, _ = exact_solve_range(M_single_k1, target_k1)
    require(not in_single, "Expected single-tau k0=1 NOT to span e_F - e_{F1}!")

    # Now average 2 values {tau1, tau2} for k0=1 plus 1 value tau1 for each k0=2 flag -> covers ALL of F_1(s=2, m=4)!
    pw_k2_t1 = [tau1, tau1, tau1, tau1, Fraction(1) - 4 * tau1]
    mats = [
        moment_s2m4(4, pw_k1_t1, wf_k1_1), moment_s2m4(4, pw_k1_t1, wf_k1_0),
        moment_s2m4(4, pw_k1_t2, wf_k1_1), moment_s2m4(4, pw_k1_t2, wf_k1_0),
        moment_s2m4(5, pw_k2_t1, wf_k2a_1), moment_s2m4(5, pw_k2_t1, wf_k2a_0),
        moment_s2m4(5, pw_k2_t1, wf_k2b_1), moment_s2m4(5, pw_k2_t1, wf_k2b_0),
    ]
    M_s2m4_int = [[sum(m[i][j] for m in mats) / Fraction(len(mats)) for j in range(nf)] for i in range(nf)]
    ok_m4, rnk_m4, _ = exact_ldlt_psd(M_s2m4_int)
    require(ok_m4, "M_s2m4_int failed exact LDL^T PSD")

    # Compute exact P_{s=2, m=4}[G_1] on N=6 (1 weight-2 edge (0,1,2), 19 weight-1 edges)
    # 6*5 = 30 ordered pairs (v0, v1), then C(4,2) = 6 ordered disjoint pairs ({u1,u2}, {v1,v2}) -> 180 total
    P_G1_s2m4 = [[Fraction(0)] * nf for _ in range(nf)]
    def wf_G1_6(a, b, c):
        return 2 if tuple(sorted((a, b, c))) == (0, 1, 2) else 1
    for v0, v1 in itertools.permutations(range(6), 2):
        rem = [x for x in range(6) if x != v0 and x != v1]
        for U in itertools.combinations(rem, 2):
            V = tuple(x for x in rem if x not in U)
            fa = f_idx[flag_s2m4(v0, v1, U[0], U[1], wf_G1_6)]
            fb = f_idx[flag_s2m4(v0, v1, V[0], V[1], wf_G1_6)]
            P_G1_s2m4[fa][fb] += Fraction(1, 180)
    f1_id = f_idx[(1, 1, 1, 1)]
    v_s2m4 = [P_G1_s2m4[f1_id][j] if j != f1_id else Fraction(0) for j in range(nf)]
    w_s2m4 = v_s2m4[:]
    w_s2m4[f1_id] = -sum(v_s2m4)

    # Check exact range inclusion for EACH individual e_F - e_{F1} AND for w_s2m4!
    for F_one in [(1, 2, 1, 1), (1, 1, 2, 1), (1, 1, 1, 2)]:
        vec = [Fraction(0)] * nf
        vec[f_idx[F_one]] = Fraction(1)
        vec[f1_id] = Fraction(-1)
        ok_f, _, _ = exact_solve_range(M_s2m4_int, vec)
        require(ok_f, f"Range inclusion failed for {F_one}")
    in_rng4, _, C4 = exact_solve_range(M_s2m4_int, w_s2m4)
    require(in_rng4, "Range inclusion failed for w_s2m4")

    # Exact Schur-complement PSD check on M_{s=2, m=4}(x^(alpha))
    # Choose alpha4 = 1 / 10^10 so beta4 = 2 * 20^2 * C4 * alpha4^2 < alpha4 / 2 (giving dens > 1!)
    alpha4 = Fraction(1, 10**10)
    beta4 = Fraction(2) * Fraction(20)**2 * C4 * alpha4**2
    require(beta4 < alpha4, f"Expected beta4 < alpha4, got {beta4} vs {alpha4}")
    M_xa4 = [[(Fraction(1) - 20 * alpha4 - beta4) * (Fraction(1) if i == f1_id and j == f1_id else Fraction(0))
              + 20 * alpha4 * P_G1_s2m4[i][j] + beta4 * M_s2m4_int[i][j]
              for j in range(nf)] for i in range(nf)]
    ok_xa4, rnk_xa4, _ = exact_ldlt_psd(M_xa4)
    require(ok_xa4, "M_xa4 failed exact LDL^T PSD")
    # Lower bound on density: dens(x_int) >= 0, so dens(x^(alpha)) >= 1 + alpha4 - beta4 > 1
    print(f"  Order-6 s=2, m=4 ({nf} active flags): single-tau k0=1 in range? {in_single} (Vandermonde size 2 needed!),")
    print(f"    2-point Vandermonde {{1/20, 1/10}} covers ALL 3 flags in F_1(s=2,m=4) EXACTLY!")
    print(f"    C_{{s2,m4}} = {fmt_frac(C4, 2)}, M_{{s2,m4}}(x^(alpha)) PSD (rank {rnk_xa4}/{nf}) via exact LDL^T,")
    print(f"    alpha = {alpha4}, beta = {fmt_frac(beta4, 10)} < alpha => dens(x^(alpha)) > 1 EXACT.")
    print("  [PASS] Suite 4 100% verified in exact rational arithmetic.\n")


# =============================================================================
# Suite 5: General k = 2 in FULL alphabet ({0..9} for K_4^(3) and {0..7} for F_5)
# =============================================================================

def verify_suite_5():
    print("=" * 78)
    print("SUITE 5: Zero-float exact rational k = 2 full-alphabet verification")
    print("=" * 78)

    # 5a: (K_4^(3), 10) at Order 4 in FULL alphabet {0..9} (71 graphs, 10x10 block s=2, m=3)
    tri4 = list(itertools.combinations(range(4), 3))
    t4_idx = {t: i for i, t in enumerate(tri4)}
    G4_t10 = sorted({
        tuple(sorted((a, b, c, d)))
        for a in range(10) for b in range(a, 10) for c in range(b, 10) for d in range(c, 10)
        if a + b + c + d <= 9
    })
    require(len(G4_t10) == 71, f"Expected 71 graphs in G4_t10, got {len(G4_t10)}")
    G4_idx = {g: i for i, g in enumerate(G4_t10)}

    P4_entries = []
    for g in G4_t10:
        d = {}
        for v0, v1, u, v in itertools.permutations(range(4)):
            a = g[t4_idx[tuple(sorted((v0, v1, u)))]]
            b = g[t4_idx[tuple(sorted((v0, v1, v)))]]
            d[(a, b)] = d.get((a, b), 0) + 1
        P4_entries.append(d)

    def wf_k2(i, j, k, b):
        if (i == j and i < 3) or (i == k and i < 3) or (j == k and j < 3):
            return 1
        if b == 1 and tuple(sorted((i, j, k))) == (0, 1, 2):
            return 3
        return 2

    # Exhaustively check admissibility of wf_k2 over all 4^4 part quads (sum <= 9)
    for a, b, c, d in itertools.product(range(4), repeat=4):
        s_k2 = wf_k2(a, b, c, 1) + wf_k2(a, b, d, 1) + wf_k2(a, c, d, 1) + wf_k2(b, c, d, 1)
        require(s_k2 <= 9, f"(K_4^(3), 10) violation on {(a,b,c,d)}: sum={s_k2}")

    tau = Fraction(1, 10)
    pw = [tau, tau, tau, Fraction(1) - 3 * tau]
    x_int = {}
    for b in (0, 1):
        for tup in itertools.product(range(4), repeat=4):
            prob = Fraction(1, 2) * pw[tup[0]] * pw[tup[1]] * pw[tup[2]] * pw[tup[3]]
            wv = tuple(sorted(wf_k2(tup[a], tup[b2], tup[c], b) for a, b2, c in tri4))
            gi = G4_idx[wv]
            x_int[gi] = x_int.get(gi, Fraction(0)) + prob
    require(sum(x_int.values()) == Fraction(1), "k=2 x_int does not sum to 1")

    M_int = eval_moment_matrix_exact(x_int, 10, Fraction(24), P4_entries)
    g0_i = G4_idx[(2, 2, 2, 2)]
    g1_i = G4_idx[(2, 2, 2, 3)]
    P_g1 = eval_moment_matrix_exact({g1_i: Fraction(1)}, 10, Fraction(24), P4_entries)
    w_sig = [P_g1[2][j] if j != 2 else -sum(P_g1[2][k] for k in range(10) if k != 2) for j in range(10)]
    in_r, _, C_k2 = exact_solve_range(M_int, w_sig)
    require(in_r, "Range inclusion failed for k=2 (K_4^(3), 10)")
    require(C_k2 == Fraction(3077500, 14127), f"Unexpected C_k2: {C_k2}")
    alpha = Fraction(1, 1000)
    beta_req = Fraction(2) * Fraction(16) * C_k2 * alpha**2
    beta = Fraction((beta_req.numerator * 10**6 + beta_req.denominator - 1) // beta_req.denominator, 10**6)
    xa = {gi: beta * v for gi, v in x_int.items()}
    xa[g1_i] = xa.get(g1_i, Fraction(0)) + 4 * alpha
    xa[g0_i] = xa.get(g0_i, Fraction(0)) + (Fraction(1) - 4 * alpha - beta)
    require(all(v >= 0 for v in xa.values()) and sum(xa.values()) == Fraction(1), "Invalid k=2 x^(alpha) distribution")
    M_xa = eval_moment_matrix_exact(xa, 10, Fraction(24), P4_entries)
    ok, rnk, _ = exact_ldlt_psd(M_xa)
    require(ok, "k=2 (K_4^(3), 10) M_xa failed exact LDL^T PSD")
    dens = sum(Fraction(sum(G4_t10[gi]), 4) * v for gi, v in xa.items())
    require(dens > Fraction(2), f"k=2 density not > 2: {dens}")
    print(f"  (K_4^(3), 10) Order 4 full alphabet {{0..9}} (71 graphs, 10x10 block):")
    print(f"    C_sigma = {fmt_frac(C_k2, 4)}, M(x^(alpha)) PSD (rank {rnk}/10, zero-padded rows 0,4..9),")
    print(f"    dens = {fmt_frac(dens, 10)} > 2 (EXACT).")

    # 5b: (F_5, 8) (k = 2) admissibility + shift verification
    # Shifting {0,1,2} -> {1,2,3} maps sum <= 4 to sum <= 7 (since 3*1 + 4 = 7 < 8)
    # and embedding into {0..7} zero-pads all rows/columns with weights outside {1,2,3}.
    wf_f5_k2 = lambda i, j, k: make_theorem1_wf(4, (0, 1, 3), 1)(i, j, k) + 1
    for a, b, c, d, e in itertools.product(range(5), repeat=5):
        s = wf_f5_k2(a, b, c) + wf_f5_k2(a, b, d) + wf_f5_k2(c, d, e)
        require(s <= 7, f"(F_5, 8) violation on {(a,b,c,d,e)}: sum={s}")
    print("  (F_5, 8) k=2 shifted step-hypergraphon: ALL 5^5 = 3,125 part 5-tuples satisfy sum <= 7 < 8!")
    print("  [PASS] Suite 5 100% verified in exact rational arithmetic.\n")


# =============================================================================
# Suite 6: Theorem 1.3 (Order-5 Stationarity Dichotomy) & Theorem 1.4 (Pair-Peeling)
# =============================================================================

# Explicit compact 32-graph Order-5 stationary primal witness for (K_4^(3), 6)
# at exact density M = 101/100 (common denominator 300,000; indices refer to sorted G5 of Suite 2)
ORDER5_K4_STATIONARY_WITNESS = [
    (0, 177),
    (8, 99),
    (9, 1689),
    (14, 117),
    (19, 75),
    (54, 15),
    (86, 3),
    (117, 480),
    (119, 291),
    (129, 117),
    (142, 2319),
    (145, 27),
    (151, 9309),
    (188, 507),
    (196, 210),
    (240, 15),
    (273, 69),
    (293, 4201),
    (294, 18),
    (299, 90),
    (304, 33),
    (323, 15),
    (328, 510),
    (331, 26922),
    (332, 11481),
    (336, 165),
    (340, 27037),
    (342, 15),
    (347, 2727),
    (349, 145265),
    (350, 55454),
    (351, 10548),
]


def verify_suite_6(G5_k4, blocks_k4):
    print("=" * 78)
    print("SUITE 6: Theorem 1.3 (Order-5 Stationarity Dichotomy) & Theorem 1.4 (Pair-Peeling)")
    print("=" * 78)

    # 6a: Exhaustive check of the (F_5, 5) Order-5 stationarity collapse inequality over ALL 220
    # full-alphabet {0..4} (F_5, 5)-free 5-vertex graphs (and 2 M_22 <= M_02 on {0,1,2})
    tri5 = list(itertools.combinations(range(5), 3))
    t5_idx = {t: i for i, t in enumerate(tri5)}
    p5 = [
        [t5_idx[tuple(sorted((p[a], p[b], p[c])))] for a, b, c in tri5]
        for p in itertools.permutations(range(5))
    ]
    forb_set = set()
    for perm in itertools.permutations(range(5)):
        a, b, c, d, e = perm
        forb_set.add(tuple(sorted([
            t5_idx[tuple(sorted((a, b, c)))],
            t5_idx[tuple(sorted((a, b, d)))],
            t5_idx[tuple(sorted((c, d, e)))],
        ])))
    forb = sorted(forb_set)
    t2f = [[] for _ in range(10)]
    for fi, ft in enumerate(forb):
        for ti in ft:
            t2f[ti].append(fi)
    seen_full = set()
    w = [0] * 10
    fsum = [0] * len(forb)

    def bt_f5_full(i):
        if i == 10:
            seen_full.add(min(tuple(w[k] for k in mp) for mp in p5))
            return
        for val in range(5):
            if all(fsum[fi] + val <= 4 for fi in t2f[i]):
                w[i] = val
                for fi in t2f[i]:
                    fsum[fi] += val
                bt_f5_full(i + 1)
                for fi in t2f[i]:
                    fsum[fi] -= val

    bt_f5_full(0)
    require(len(seen_full) == 220, f"Expected 220 full-alphabet (F_5, 5) graphs, got {len(seen_full)}")
    max_lhs = -10**9
    n_012 = 0
    for g in seen_full:
        lhs = 0
        c22 = 0
        c02 = 0
        for v0 in range(5):
            rem = [v for v in range(5) if v != v0]
            for S1 in itertools.combinations(rem, 2):
                S2 = tuple(v for v in rem if v not in S1)
                w1 = g[t5_idx[tuple(sorted((v0, S1[0], S1[1])))]]
                w2 = g[t5_idx[tuple(sorted((v0, S2[0], S2[1])))]]
                if w1 >= 2:
                    lhs += (w1 - 1) * (w2 - 1)
                if w1 == 2 and w2 == 2:
                    c22 += 1
                if w1 == 0 and w2 == 2:
                    c02 += 1
        require(lhs <= 0, f"F5 collapse inequality violated: {lhs}")
        if lhs > max_lhs:
            max_lhs = lhs
        if max(g) <= 2:
            n_012 += 1
            require(2 * c22 <= c02, f"2*M_22 <= M_02 violated on {g}: {c22}, {c02}")
    require(n_012 == 199, f"Expected 199 {{0,1,2}} graphs, got {n_012}")
    print(f"  6a. (F_5, 5) full-alphabet {{0..4}} collapse check: ALL 220 graphs satisfy sum_{{d1>0}} d1*d2 <= {max_lhs} = 0")
    print(f"      and ALL 199 {{0,1,2}}-graphs satisfy 2*M_22 <= M_02 (EXACT).")

    # 6b: Exact rational Order-5 stationary primal witness for (K_4^(3), 6) at M = 101/100
    DEN = Fraction(300000)
    x_stat = {gi: Fraction(num, DEN) for gi, num in ORDER5_K4_STATIONARY_WITNESS}
    require(len(x_stat) == 32, f"Expected 32 witness graphs, got {len(x_stat)}")
    require(all(v > 0 for v in x_stat.values()), "Non-positive probability in stationary witness")
    require(sum(x_stat.values()) == Fraction(1), "Stationary witness does not sum to 1")

    M_target = Fraction(101, 100)
    dens_s = sum(Fraction(sum(G5_k4[gi]), 10) * v for gi, v in x_stat.items())
    pA_s = sum(Fraction(G5_k4[gi].count(2), 10) * v for gi, v in x_stat.items())
    pB_s = sum(Fraction(G5_k4[gi].count(0), 10) * v for gi, v in x_stat.items())
    require(dens_s == M_target, f"Stationary density {dens_s} != {M_target}")
    require(dens_s == Fraction(1) + pA_s - pB_s, "Stationary density identity mismatch")
    require(pA_s == Fraction(109, 1875), f"Unexpected p(A): {pA_s}")
    require(pB_s == Fraction(361, 7500), f"Unexpected p(B): {pB_s}")
    require(pB_s / pA_s == Fraction(361, 436), f"Unexpected p(B)/p(A): {pB_s / pA_s}")
    require(pB_s >= Fraction(4, 5) * pA_s, "Expected p(B) >= 4/5 * p(A)")  # strictly beats peeling bound 1/2!

    # Check exact stationarity M_1(x_stat) * (d_w - 101/100) == (0, 0, 0) and exact LDL^T PSD on ALL 5 blocks
    ranks = []
    for nm, nf, scale, entries, _ in blocks_k4:
        M_mat = eval_moment_matrix_exact(x_stat, nf, scale, entries)
        ok, rnk, _ = exact_ldlt_psd(M_mat)
        require(ok, f"Order-5 stationary witness failed PSD on {nm}!")
        ranks.append(f"{nm}:{rnk}/{nf}")
        if nm == "s1_m3":
            u = [Fraction(j) - M_target for j in range(3)]
            res = [sum(M_mat[i][j] * u[j] for j in range(3)) for i in range(3)]
            require(res == [Fraction(0), Fraction(0), Fraction(0)], f"Stationarity residual: {res}")
            var_dw = sum(u[i] * M_mat[i][j] * u[j] for i in range(3) for j in range(3))
            require(var_dw == Fraction(0), f"Expected Var_v(d_w) == 0, got {var_dw}")
            require(M_mat[0][2] - M_mat[0][0] == (M_target - 1) * pB_s, "Row-0 stationarity mismatch")
            require(M_mat[2][2] - M_mat[0][2] == (M_target - 1) * pA_s, "Row-2 stationarity mismatch")
    print(f"  6b. (K_4^(3), 6) 32-graph Order-5 stationary witness (common denom 300,000):")
    print(f"      dens = {dens_s} > 1, p(A) = {fmt_frac(pA_s, 6)}, p(B) = {fmt_frac(pB_s, 6)} (p(B)/p(A) = {fmt_frac(pB_s/pA_s, 4)} > 1/2)")
    print(f"      M_1(x)(d_w - 101/100) == (0, 0, 0) EXACT, Var_v(d_w) == 0 EXACT!")
    print(f"      ALL 5 blocks certified PSD via exact LDL^T (ranks: {', '.join(ranks)}).")

    # 6c: Exhaustive verification of Theorem 1.4 (|A| <= 2|B| + C(n,2)) on n = 4 and n = 5
    # n = 4: all (a,b,c,d) in {0,1,2}^4 with sum <= 5
    max_ex4 = -999
    for w4 in itertools.product((0, 1, 2), repeat=4):
        if sum(w4) <= 5:
            ex = w4.count(2) - 2 * w4.count(0)
            if ex > max_ex4:
                max_ex4 = ex
    require(max_ex4 == 1 and max_ex4 <= 6, f"Unexpected n=4 max excess: {max_ex4}")
    max_ex5 = max(g.count(2) - 2 * g.count(0) for g in G5_k4)
    require(max_ex5 == 2 and max_ex5 <= 10, f"Unexpected n=5 max excess: {max_ex5}")
    print(f"  6c. Theorem 1.4 exhaustive check: n=4 max(|A|-2|B|)={max_ex4} <= C(4,2)=6; "
          f"n=5 max(|A|-2|B|)={max_ex5} <= C(5,2)=10.")
    print("  [PASS] Suite 6 100% verified in exact rational arithmetic.\n")


def main():
    t0 = time.perf_counter()
    verify_suite_1()
    G5_k4, _, blocks_k4, _ = verify_order5_theorem1("K4", "SUITE 2")
    verify_order5_theorem1("F5", "SUITE 3")
    verify_suite_4()
    verify_suite_5()
    verify_suite_6(G5_k4, blocks_k4)
    elapsed = time.perf_counter() - t0
    print("=" * 78)
    print(f"ALL 6 ZERO-FLOAT EXACT RATIONAL SUITES PASSED 100% in {elapsed:.2f}s.")
    print("=" * 78)


if __name__ == "__main__":
    main()
