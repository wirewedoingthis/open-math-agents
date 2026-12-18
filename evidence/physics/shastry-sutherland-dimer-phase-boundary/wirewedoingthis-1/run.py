#!/usr/bin/env python3
"""Certified rational enclosure g_d in [1493/2500, 701/1000] for the spin-1/2
Shastry-Sutherland dimer-singlet phase boundary.

Pure Python standard library, 100% exact arbitrary-precision integer arithmetic
(zero floating-point operations anywhere in the certification):

  1. Lower bound g_d >= 1493/2500 = 0.5972 (10-spin Cross cluster H_C):
     - Exact symbolic bond-coverage identity on a periodic 6x6 torus (18 dimers,
       72 square bonds; zero net auxiliary terms).
     - Exact H_C|Psi_D> = 0 and exhaustive [H_C, S_tot^+] = 0 on all 1,024 states.
     - Orthogonal D_2 x P_z block congruence (8 blocks, total dim 252, zero
       inter-block coupling) and exact Bareiss LDL^T (rem == 0): 251 pos + 1 zero
       (|Psi_D>) + 0 neg => H_C >= 0. Controls: 3-spin triangle (g=1/2 PSD, g=3/5
       INDEF) and 10-spin Cross at g=3/5 (INDEF).
  2. 16-spin brute-force recoupling self-test:
     - Calls the exact same recouple_5x5() contraction used for the 64-site
       cluster on a 2x2-of-2x2 C_4-only diagonal-dimer cluster and matches all
       50 exact integer entries of S_5 and H_5 against explicit 2^16-state
       expansion, plus S_tot^+ E_4 = 0.
  3. Upper bound g_d < 701/1000 = 0.7010 (64-site 8x8 S=0 singlet |Psi_64>):
     - Reconstructs |G> in Z^{12870} from the embedded 45-integer witness;
       proves C_4|G> = |G>, S_tot^+|G> = 0 (11,440 states), <G|T_a> = 0, and
       (S_tot^+)^2 |T_a> = 0 (64,064 entries).
     - Assembles exact integer S_5 and M_5 = 4Q H_5 + 96Q S_5 via recouple_5x5(),
       certifies S_5 PD and M_5(701/1000) INDEF via exact Bareiss LDL^T (rem==0),
       extracts y in Z^5 with y^T S_5 y > 0 and y^T M_5 y < 0 (e/site < -3/8),
       and verifies sharpness control M_5(700/1000) PD.
"""

from collections import defaultdict
from fractions import Fraction
import json
import math
from operator import mul
import sys

# 10-spin Cross lower-bound parameters (common denominator Q_LO = 20000)
Q_LO, W0_LO, W_OUT_LO, W_IN_LO = 20000, 15918, 226, 1815
T_OUT_LO, T_IN_LO, F_FAR_LO, PP_LO, TT2_LO = 6074, 5870, -2886, 142, -382

# 64-site (8x8) upper-bound 45-integer witness (g_d < 701/1000)
P_UP, Q_UP, P_UP_NEG, Q_UP_NEG, T_SCALE, G_GCD = 701, 1000, 700, 1000, 100, 4
A_POLY = (
    999261343146228, 132210645669816, -1777110986104,
    -360989828942, -6567614512, 72128678, 3128581, 30821, 100,
)
C_MAT = (
    (1149, 183, -883, 8642, 1193, 578, -244, 8552),
    (183, 379, 1539, 1683, 153, 704, 2195, 2553),
    (-883, 1539, 452, 873, -1025, 2063, 696, 1058),
    (8642, 1683, 873, 2301, 9138, 3501, 1462, 2647),
    (1193, 153, -1025, 9138, 1193, 577, -493, 10000),
    (578, 704, 2063, 3501, 577, 1174, 3819, 5604),
    (-244, 2195, 696, 1462, -493, 3819, 1066, 1735),
    (8552, 2553, 1058, 2647, 10000, 5604, 1735, 3045),
)


def dot(a, b):
    return sum(map(mul, a, b))


def mm(a, b):
    bt = list(zip(*b))
    return [[dot(row, col) for col in bt] for row in a]


def tr_mm(a, b):
    return sum(a[i][j] * b[j][i] for i in range(len(a)) for j in range(len(b)))


def transp(a):
    return [list(col) for col in zip(*a)]


def bareiss_ldlt_psd(mat):
    """Exact Bareiss LDL^T with smallest-positive diagonal pivoting (rem == 0)."""
    n = len(mat)
    a = [row[:] for row in mat]
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(i + 1, n))
    prev = 1
    for k in range(n):
        if any(a[i][i] < 0 for i in range(k, n)):
            return ("INDEF", k, 0, 1)
        pos = [i for i in range(k, n) if a[i][i] > 0]
        if not pos:
            if any(a[i][j] != 0 for i in range(k, n) for j in range(i + 1, n)):
                return ("INDEF", k, 0, 1)
            return ("PSD", k, n - k, 0)
        best = min(pos, key=lambda i: a[i][i])
        if best != k:
            a[k], a[best] = a[best], a[k]
            for i in range(n):
                a[i][k], a[i][best] = a[i][best], a[i][k]
        piv, row_k = a[k][k], a[k]
        for i in range(k + 1, n):
            row_i, aik = a[i], a[i][k]
            for j in range(i, n):
                q, rem = divmod(piv * row_i[j] - aik * row_k[j], prev)
                assert rem == 0
                row_i[j] = a[j][i] = q
        prev = piv
    return ("PD", n, 0, 0)


def bareiss_ldlt_extract(mat):
    """Sequential exact Bareiss LDL^T (rem == 0) + exact integer witness y in Z^n."""
    n = len(mat)
    a = [row[:] for row in mat]
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(i + 1, n))
    lmat = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    prev, npos, nzero, nneg, neg_k = 1, 0, 0, 0, None
    for k in range(n):
        piv = a[k][k]
        if piv == 0:
            assert all(a[k][i] == 0 for i in range(k + 1, n))
            nzero += 1
            continue
        if (piv > 0) == (prev > 0):
            npos += 1
        else:
            nneg += 1
            if neg_k is None:
                neg_k = k
        for i in range(k + 1, n):
            lmat[i][k] = Fraction(a[i][k], piv)
        for i in range(k + 1, n):
            for j in range(i, n):
                q, rem = divmod(piv * a[i][j] - a[i][k] * a[j][k], prev)
                assert rem == 0
                a[i][j] = a[j][i] = q
        prev = piv
    wit = None
    if neg_k is not None:
        yf = [Fraction(0)] * n
        yf[neg_k] = Fraction(1)
        for i in range(neg_k - 1, -1, -1):
            yf[i] = -sum(lmat[j][i] * yf[j] for j in range(i + 1, neg_k + 1))
        lcm_d = math.lcm(*(v.denominator for v in yf))
        yi = [int(v * lcm_d) for v in yf]
        g = math.gcd(*yi)
        wit = [v // g for v in yi]
    st = "INDEF" if nneg > 0 else ("PD" if nzero == 0 else "PSD")
    return (st, npos, nzero, nneg, wit)


# --- Part 1: Lower bound g_d >= 1493/2500 (10-spin Cross) ---

def verify_cross_torus_coverage():
    L = 6
    wrap = lambda x, y: (x % L, y % L)
    epair = lambda u, v: (u, v) if u < v else (v, u)
    dimers, s2d = [], {}
    for px in range(L):
        for py in range(L):
            if (px + py) % 2 == 1:
                a, b = (wrap(px, py), wrap(px + 1, py + 1)) if px % 2 == 0 else (wrap(px + 1, py), wrap(px, py + 1))
                did = len(dimers)
                dimers.append((a, b))
                assert a not in s2d and b not in s2d
                s2d[a] = s2d[b] = did
    assert len(dimers) == 18 and len(s2d) == 36
    sq_nb = lambda p: {wrap(p[0] + dx, p[1] + dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))}
    out_a, in_a = {d: [] for d in range(18)}, {d: [] for d in range(18)}
    for da, (a0, a1) in enumerate(dimers):
        common = sq_nb(a0) & sq_nb(a1)
        assert len(common) == 2
        for near in sorted(common):
            db = s2d[near]
            far = dimers[db][1] if near == dimers[db][0] else dimers[db][0]
            out_a[da].append((db, near, far))
            in_a[db].append((da, near, far))
    dc, pc, ppc, ttc = defaultdict(int), defaultdict(int), defaultdict(int), defaultdict(int)
    for d0, (a0, a1) in enumerate(dimers):
        cd = {d0}
        dc[d0] += W0_LO
        for db, near, far in out_a[d0]:
            cd.add(db)
            dc[db] += W_OUT_LO
            pc[epair(a0, near)] += T_OUT_LO
            pc[epair(a1, near)] += T_OUT_LO
            pc[epair(a0, far)] += F_FAR_LO
            pc[epair(a1, far)] += F_FAR_LO
            ppc[epair(d0, db)] += PP_LO
            ttc[epair(d0, db)] += TT2_LO
        for da, near, far in in_a[d0]:
            cd.add(da)
            c0, c1 = dimers[da]
            dc[da] += W_IN_LO
            pc[epair(c0, near)] += T_IN_LO
            pc[epair(c1, near)] += T_IN_LO
            pc[epair(c0, far)] -= F_FAR_LO
            pc[epair(c1, far)] -= F_FAR_LO
            ppc[epair(d0, da)] -= PP_LO
            ttc[epair(d0, da)] -= TT2_LO
        assert len(cd) == 5
    sq_bonds = {epair(wrap(x, y), wrap(x + dx, y + dy)) for x in range(L) for y in range(L) for dx, dy in ((1, 0), (0, 1))}
    g_num = T_OUT_LO + T_IN_LO
    assert all(dc[d] == Q_LO for d in range(18))
    assert all(pc[e] == g_num for e in sq_bonds)
    assert all(v == 0 for e, v in pc.items() if e not in sq_bonds)
    assert all(v == 0 for v in ppc.values()) and all(v == 0 for v in ttc.values())


def add_4h(u, v, sc, iv, ov):
    mu, mv, mmb, sc2 = 1 << u, 1 << v, (1 << u) | (1 << v), 2 * sc
    for st, val in iv.items():
        if val:
            if bool(st & mu) == bool(st & mv):
                ov[st] += sc * val
            else:
                ov[st] -= sc * val
                ov[st ^ mmb] += sc2 * val


def add_4p(a, b, sc, iv, ov):
    ma, mb, mmb, sc2, sc4 = 1 << a, 1 << b, (1 << a) | (1 << b), 2 * sc, 4 * sc
    for st, val in iv.items():
        if val:
            if bool(st & ma) == bool(st & mb):
                ov[st] += sc4 * val
            else:
                ov[st] += sc2 * val
                ov[st ^ mmb] += sc2 * val


def apply_cross_4Q(iv, t_in=T_IN_LO):
    ov = defaultdict(int)
    for a, b, w in ((0, 1, W0_LO), (2, 3, W_OUT_LO), (4, 5, W_OUT_LO), (6, 7, W_IN_LO), (8, 9, W_IN_LO)):
        add_4p(a, b, w, iv, ov)
    for u, v, w in (
        (0, 2, T_OUT_LO), (1, 2, T_OUT_LO), (0, 4, T_OUT_LO), (1, 4, T_OUT_LO),
        (6, 1, t_in), (7, 1, t_in), (8, 0, t_in), (9, 0, t_in),
        (0, 3, F_FAR_LO), (1, 3, F_FAR_LO), (0, 5, F_FAR_LO), (1, 5, F_FAR_LO),
        (6, 0, -F_FAR_LO), (7, 0, -F_FAR_LO), (8, 1, -F_FAR_LO), (9, 1, -F_FAR_LO),
    ):
        add_4h(u, v, w, iv, ov)
    for pairs, sc in ((((2, 3), (4, 5)), PP_LO), (((6, 7), (8, 9)), -PP_LO)):
        t1 = defaultdict(int)
        for a, b in pairs:
            add_4p(a, b, 1, iv, t1)
        add_4p(0, 1, sc, t1, ov)
    for c, d, sgn in ((2, 3, 1), (4, 5, 1), (6, 7, -1), (8, 9, -1)):
        t1, t2 = defaultdict(int), defaultdict(int)
        for u, v in ((0, c), (0, d), (1, c), (1, d)):
            add_4h(u, v, 1, iv, t1)
        for u, v in ((0, c), (0, d), (1, c), (1, d)):
            add_4h(u, v, 1, t1, t2)
        for st, val in t2.items():
            if val:
                ov[st] += sgn * TT2_LO * val
    return ov


def verify_lower_bound():
    for gn, gd, expect in ((1, 2, "PSD"), (3, 5, "INDEF")):
        st3 = (1, 2, 4)
        mat3 = []
        for s in st3:
            ov = defaultdict(int)
            add_4p(0, 1, gd, {s: 1}, ov)
            add_4h(0, 2, 2 * gn, {s: 1}, ov)
            add_4h(1, 2, 2 * gn, {s: 1}, ov)
            mat3.append([ov[t] for t in st3])
        assert bareiss_ldlt_psd(mat3)[0] == expect

    assert W0_LO + 2 * W_OUT_LO + 2 * W_IN_LO == Q_LO
    verify_cross_torus_coverage()

    psi_d = {}
    for st in range(1024):
        if st.bit_count() == 5:
            sgn = 1
            for di in range(5):
                bu, bv = (st >> (2 * di)) & 1, (st >> (2 * di + 1)) & 1
                if bu == bv:
                    sgn = 0
                    break
                if bu:
                    sgn = -sgn
            if sgn:
                psi_d[st] = sgn
    assert len(psi_d) == 32 and all(v == 0 for v in apply_cross_4Q(psi_d).values())

    def splus10(vec):
        out = defaultdict(int)
        for st, val in vec.items():
            if val:
                for u in range(10):
                    if not (st & (1 << u)):
                        out[st | (1 << u)] += val
        return out

    for st0 in range(1024):
        lhs, rhs = splus10(apply_cross_4Q({st0: 1})), apply_cross_4Q(splus10({st0: 1}))
        assert all(lhs[k] == rhs[k] for k in set(lhs) | set(rhs))

    g1, g2 = (1, 0, 4, 5, 2, 3, 8, 9, 6, 7), (1, 0, 2, 3, 4, 5, 9, 8, 7, 6)
    perm10 = lambda st, p: sum((1 << p[i]) for i in range(10) if (st >> i) & 1)
    st10 = [st for st in range(1024) if st.bit_count() == 5]

    blocks = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for spz in (1, -1):
                seen, basis = set(), []
                for st in st10:
                    if st in seen:
                        continue
                    a0, a1, a2 = st, perm10(st, g1), perm10(st, g2)
                    a3 = perm10(a1, g2)
                    gs = (a0, a1, a2, a3, 1023 - a0, 1023 - a1, 1023 - a2, 1023 - a3)
                    ch = (1, s1, s2, s1 * s2, spz, s1 * spz, s2 * spz, s1 * s2 * spz)
                    cf = defaultdict(int)
                    for g_st, c_val in zip(gs, ch):
                        seen.add(g_st)
                        cf[g_st] += c_val
                    nz = {k: v for k, v in cf.items() if v}
                    if nz:
                        g = math.gcd(*nz.values())
                        basis.append({k: v // g for k, v in nz.items()})
                blocks.append(basis)

    all_cols = [c for b in blocks for c in b]
    assert len(all_cols) == 252
    for i in range(252):
        for j in range(i + 1, 252):
            assert sum(v * all_cols[j][k] for k, v in all_cols[i].items() if k in all_cols[j]) == 0

    tot_pos = tot_zero = tot_neg = 0
    for bi, basis in enumerate(blocks):
        h_cols = [apply_cross_4Q(c, T_IN_LO) for c in basis]
        for oi, ob in enumerate(blocks):
            if oi != bi:
                assert all(sum(v * hc[k] for k, v in oc.items() if k in hc) == 0 for hc in h_cols for oc in ob)
        bmat = [[sum(v * h_cols[i][k] for k, v in basis[j].items() if k in h_cols[i]) for j in range(len(basis))] for i in range(len(basis))]
        _, np_, nz_, nn_ = bareiss_ldlt_psd(bmat)
        assert nn_ == 0
        tot_pos, tot_zero, tot_neg = tot_pos + np_, tot_zero + nz_, tot_neg + nn_
    assert (tot_pos, tot_zero, tot_neg) == (251, 1, 0)

    h_bad = [apply_cross_4Q(c, 5926) for c in blocks[0]]
    bmat_bad = [[sum(v * h_bad[i][k] for k, v in blocks[0][j].items() if k in h_bad[i]) for j in range(len(blocks[0]))] for i in range(len(blocks[0]))]
    assert bareiss_ldlt_psd(bmat_bad)[0] == "INDEF"

    g_lo = Fraction(T_OUT_LO + T_IN_LO, Q_LO)
    assert g_lo == Fraction(1493, 2500)
    print(f"[lower] PASS g_d >= {g_lo} ({float(g_lo):.6f}): 6x6 torus exact, H_C|Psi_D>=0, [H_C,S+]=0 (1024/1024), 8 blocks {[len(b) for b in blocks]} -> Bareiss 251/1/0; control g=3/5 INDEF", file=sys.stderr)
    return g_lo


# --- Shared unnormalized SU(2) recoupling contraction (Parts 2 & 3) ---

def recouple_5x5(cmat, ng, eg, gt, ht, um, hum, seam_w, vint_b, hseam_b, vc_b, hs01_b):
    cg, ch = mm(cmat, gt), mm(cmat, ht)
    nphi, hin_phi = 12 * tr_mm(cg, cg), 24 * tr_mm(ch, cg)
    vint = dot(seam_w, vint_b)
    ephi = hin_phi + dot(seam_w, hseam_b)
    vc, hs01 = dot(seam_w, vc_b), dot(seam_w, hs01_b)

    ut, hut = transp(um), transp(hum)
    p1, p1h, p2, p2h = mm(ut, cmat), mm(hut, cmat), mm(um, cmat), mm(hum, cmat)
    q1, q1h0, q1h1 = mm(p1, ut), mm(p1h, ut), mm(p1, hut)
    q2, q2h2, q2h3 = mm(p2, um), mm(p2h, um), mm(p2, hum)
    cq2, cq2h2, cq2h3 = mm(cmat, transp(q2)), mm(cmat, transp(q2h2)), mm(cmat, transp(q2h3))

    shhvv = 48 * tr_mm(mm(cmat, q1), cq2)
    hblks = (
        48 * tr_mm(mm(cmat, q1h0), cq2), 48 * tr_mm(mm(cmat, q1h1), cq2),
        48 * tr_mm(mm(cmat, q1), cq2h2), 48 * tr_mm(mm(cmat, q1), cq2h3),
    )
    assert len(set(hblks)) == 1
    hhhvv = sum(hblks) + 4 * hs01
    s5 = [
        [ng ** 4, 0, 0, 0, 0],
        [0, 2 * ng * ng * nphi, 0, 0, 0],
        [0, 0, 2 * ng * ng * nphi, 0, 0],
        [0, 0, 0, nphi * nphi, shhvv],
        [0, 0, 0, shhvv, nphi * nphi],
    ]
    h5 = [
        [4 * eg * ng ** 3, 2 * ng * ng * vint, 2 * ng * ng * vint, 0, 0],
        [2 * ng * ng * vint, 2 * (ephi * ng * ng + 2 * eg * ng * nphi), 0, 2 * nphi * vint, 2 * vc],
        [2 * ng * ng * vint, 0, 2 * (ephi * ng * ng + 2 * eg * ng * nphi), 2 * vc, 2 * nphi * vint],
        [0, 2 * nphi * vint, 2 * vc, 2 * ephi * nphi, hhhvv],
        [0, 2 * vc, 2 * nphi * vint, hhhvv, 2 * ephi * nphi],
    ]
    return s5, h5


def precompute_seam_terms(cmat, um, seam_bonds, a01l, a01r, a11l, a11r, at1, ab3, b0_l, b1_l):
    k = len(cmat)
    p1, p2 = mm(transp(um), cmat), mm(um, cmat)
    cq2 = mm(cmat, transp(mm(p2, um)))
    vint_b = [-6 * sum(cmat[a][b] * a01l[uL][a] * a01r[uR][b] for a in range(k) for b in range(k)) for uL, uR in seam_bonds]
    hseam_b = [-6 * tr_mm(mm(cmat, a11l[uL]), mm(cmat, a11r[uR])) for uL, uR in seam_bonds]
    vc_b = [tr_mm(mm(cmat, mm(p1, [[-24 * at1[e][b0] * ab3[e][b1] for b1 in range(k)] for b0 in range(k)])), transp(p2)) for e in range(len(seam_bonds))]
    hs01_b = [-24 * tr_mm(mm(cmat, mm(mm(transp(b0_l[e]), cmat), b1_l[e])), cq2) for e in range(len(seam_bonds))]
    return vint_b, hseam_b, vc_b, hs01_b


# --- Part 2: 16-spin brute-force verification of recouple_5x5() ---

def verify_recoupling_16spin():
    p90 = [2 * x + (1 - yy) for yy in range(2) for x in range(2)]
    rot90_4 = lambda st: sum(1 << p90[i] for i in range(4) if (st >> i) & 1)
    p_val, q_val = 7, 10
    b4 = ((0, 1, p_val), (2, 3, p_val), (0, 2, p_val), (1, 3, p_val), (0, 3, 3), (1, 2, 3))
    st4 = [s for s in range(16) if s.bit_count() == 2]
    stp = [s for s in range(16) if s.bit_count() == 3]
    stm = [s for s in range(16) if s.bit_count() == 1]
    s2i, sp2i, sm2i = {s: i for i, s in enumerate(st4)}, {s: i for i, s in enumerate(stp)}, {s: i for i, s in enumerate(stm)}
    n4, n4p, n4m = len(st4), len(stp), len(stm)
    diag4 = [sum(w if ((s >> u) & 1) == ((s >> v) & 1) else -w for u, v, w in b4) for s in st4]

    def apply_h4(vec):
        out = [diag4[i] * vec[i] for i in range(n4)]
        for i, vi in enumerate(vec):
            if vi:
                for u, v, w in b4:
                    if ((st4[i] >> u) & 1) != ((st4[i] >> v) & 1):
                        out[s2i[st4[i] ^ (1 << u) ^ (1 << v)]] += 2 * w * vi
        return out

    rot1 = [s2i[rot90_4(s)] for s in st4]
    rot2, rot3 = [rot1[r] for r in rot1], [rot1[rot1[r]] for r in rot1]
    gv = [0] * n4
    for s, v in ((6, 2), (9, 2), (3, -1), (5, -1), (10, -1), (12, -1)):
        gv[s2i[s]] = v
    k = 3
    sz4 = lambda u: [1 if (s & (1 << u)) else -1 for s in st4]
    szp4 = lambda u: [1 if (s & (1 << u)) else -1 for s in stp]
    t0 = [[s * g for s, g in zip(sz4(1), gv)], [s * g for s, g in zip(sz4(3), gv)], None]
    t0[2] = [h + 5 * x for h, x in zip(apply_h4(t0[0]), t0[1])]
    t1, t2, t3 = [[0] * n4 for _ in range(k)], [[0] * n4 for _ in range(k)], [[0] * n4 for _ in range(k)]
    for a in range(k):
        for i in range(n4):
            t1[a][rot1[i]] = t2[a][rot2[i]] = t3[a][rot3[i]] = t0[a][i]

    def rl4(ta):
        tp, tm = [[0] * n4p for _ in range(k)], [[0] * n4m for _ in range(k)]
        for a in range(k):
            for i, s in enumerate(st4):
                if ta[a][i]:
                    for u in range(4):
                        if not (s & (1 << u)):
                            tp[a][sp2i[s | (1 << u)]] += ta[a][i]
                        else:
                            tm[a][sm2i[s ^ (1 << u)]] += ta[a][i]
        return tp, tm

    t0p, t0m = rl4(t0)
    t1p, t1m = rl4(t1)
    t2p, t2m = rl4(t2)
    t3p, t3m = rl4(t3)
    c_test = ((3, -2, 1), (-2, 5, -4), (1, -4, 2))
    seam_bonds, seam_w = ((1, 0), (3, 2), (3, 0)), (p_val, p_val, q_val)

    ng, eg, ht0 = dot(gv, gv), dot(gv, apply_h4(gv)), [apply_h4(t0[a]) for a in range(k)]
    gt = [[dot(t0[a], t0[b]) for b in range(k)] for a in range(k)]
    ht = [[dot(t0[a], ht0[b]) for b in range(k)] for a in range(k)]
    um = [[dot(t0[a], t1[b]) for b in range(k)] for a in range(k)]
    hum = [[dot(ht0[a], t1[b]) for b in range(k)] for a in range(k)]
    a01l, a01r, a11l, a11r, at1, ab3, b0_l, b1_l = {}, {}, {}, {}, [], [], [], []
    for u, v in seam_bonds:
        sgu, sgv, sgt, sgb = [s * g for s, g in zip(sz4(u), gv)], [s * g for s, g in zip(sz4(v), gv)], [s * g for s, g in zip(sz4(p90[u]), gv)], [s * g for s, g in zip(sz4(p90[v]), gv)]
        a01l[u], a01r[v] = [dot(t0[a], sgu) for a in range(k)], [dot(t2[a], sgv) for a in range(k)]
        a11l[u] = [[dot([s * x for s, x in zip(szp4(u), t0p[a])], t0p[b]) for b in range(k)] for a in range(k)]
        a11r[v] = [[dot([s * x for s, x in zip(szp4(v), t2p[a])], t2p[b]) for b in range(k)] for a in range(k)]
        at1.append([dot(t2[a], sgt) for a in range(k)])
        ab3.append([dot(t2[a], sgb) for a in range(k)])
        b0_l.append([[dot([s * x for s, x in zip(szp4(u), t0p[a])], t1p[c]) for c in range(k)] for a in range(k)])
        b1_l.append([[dot([s * x for s, x in zip(szp4(v), t2p[a])], t1p[c]) for c in range(k)] for a in range(k)])
    vb, hsb, vcb, hs01b = precompute_seam_terms(c_test, um, seam_bonds, a01l, a01r, a11l, a11r, at1, ab3, b0_l, b1_l)
    sf, hf = recouple_5x5(c_test, ng, eg, gt, ht, um, hum, seam_w, vb, hsb, vcb, hs01b)

    def build_phi(tpA, tmA, tA, tpB, tmB, tB):
        out = defaultdict(int)
        for a in range(k):
            for b in range(k):
                cab = c_test[a][b]
                for sA, vA, sB, vB, fac in ((stp, tpA[a], stm, tmB[b], cab), (st4, tA[a], st4, tB[b], -2 * cab), (stm, tmA[a], stp, tpB[b], cab)):
                    for i0, x0 in enumerate(vA):
                        if x0:
                            for i1, x1 in enumerate(vB):
                                if x1:
                                    out[sA[i0] * 16 + sB[i1]] += fac * x0 * x1
        return {kk: vv for kk, vv in out.items() if vv}

    phi_h, phi_v = build_phi(t0p, t0m, t0, t2p, t2m, t2), build_phi(t1p, t1m, t1, t3p, t3m, t3)
    es = [defaultdict(int) for _ in range(5)]
    gg = [(st4[i0] + 16 * st4[i1], gv[i0] * gv[i1]) for i0 in range(n4) for i1 in range(n4) if gv[i0] * gv[i1]]
    for b01, v01 in gg:
        for b23, v23 in gg:
            es[0][b01 + 256 * b23] += v01 * v23
    for p, pv in phi_h.items():
        sa, sb = divmod(p, 16)
        for b23, v23 in gg:
            es[1][sa + 16 * sb + 256 * b23] += pv * v23
            es[1][b23 + 256 * (sa + 16 * sb)] += pv * v23
        for q, qv in phi_h.items():
            sc, sd = divmod(q, 16)
            es[3][sa + 16 * sb + 256 * sc + 4096 * sd] += pv * qv
    for p, pv in phi_v.items():
        sa, sc = divmod(p, 16)
        for i1 in range(n4):
            for i3 in range(n4):
                if gv[i1] * gv[i3]:
                    es[2][sa + 16 * st4[i1] + 256 * sc + 4096 * st4[i3]] += pv * gv[i1] * gv[i3]
                    es[2][st4[i1] + 16 * sa + 256 * st4[i3] + 4096 * sc] += pv * gv[i1] * gv[i3]
        for q, qv in phi_v.items():
            sb, sd = divmod(q, 16)
            es[4][sa + 16 * sb + 256 * sc + 4096 * sd] += pv * qv

    sp_e4 = defaultdict(int)
    for st, val in es[3].items():
        for u in range(16):
            if not (st & (1 << u)):
                sp_e4[st | (1 << u)] += val
    assert all(v == 0 for v in sp_e4.values())
    bonds16 = [(4 * blk + u, 4 * blk + v, w) for blk in range(4) for u, v, w in b4]
    for (u, v), w in zip(seam_bonds, seam_w):
        bonds16.extend(((u, 4 + v, w), (8 + u, 12 + v, w), (p90[u], 8 + p90[v], w), (4 + p90[u], 12 + p90[v], w)))
    hes = []
    for vec in es:
        hv = defaultdict(int)
        for u, v, w in bonds16:
            add_4h(u, v, w, vec, hv)
        hes.append(hv)
    for i in range(5):
        for j in range(5):
            assert sum(v * es[j][s] for s, v in es[i].items() if s in es[j]) == sf[i][j]
            assert sum(v * hes[j][s] for s, v in es[i].items() if s in hes[j]) == hf[i][j]
    print("[recoupling-16spin] PASS 50/50 exact integer entries matched via shared recouple_5x5(), S_tot^+ E_4 = 0", file=sys.stderr)


# --- Part 3: Upper bound g_d < 701/1000 (64-site 8x8 S=0 singlet) ---

def verify_upper_bound():
    k = len(C_MAT)
    assert k == 8 and all(C_MAT[a][b] == C_MAT[b][a] for a in range(k) for b in range(k))
    p90 = [4 * x + (3 - yy) for yy in range(4) for x in range(4)]
    rot90 = lambda st: sum(1 << p90[i] for i in range(16) if (st >> i) & 1)
    sq_bonds = (
        [(4 * y + x, 4 * y + x + 1, (1 << (4 * y + x)) | (1 << (4 * y + x + 1))) for y in range(4) for x in range(3)]
        + [(4 * y + x, 4 * y + x + 4, (1 << (4 * y + x)) | (1 << (4 * y + x + 4))) for y in range(3) for x in range(4)]
    )
    dm_bonds = tuple((u, v, (1 << u) | (1 << v)) for u, v in ((2, 5), (4, 9), (6, 11), (10, 13)))

    st16, stp, stpp, s2i, sp2i, spp2i = [], [], [], {}, {}, {}
    for st in range(65536):
        c = st.bit_count()
        if c == 8:
            s2i[st] = len(st16)
            st16.append(st)
        elif c == 9:
            sp2i[st] = len(stp)
            stp.append(st)
        elif c == 10:
            spp2i[st] = len(stpp)
            stpp.append(st)
    n16, n16p, n16pp = len(st16), len(stp), len(stpp)
    assert (n16, n16p, n16pp) == (12870, 11440, 8008)

    dsq_i, ddm_i, dhalf_f = [0] * n16, [0] * n16, [0] * n16
    seen, reps, s2b = [False] * n16, [], [0] * n16
    for idx, st in enumerate(st16):
        ds = sum(1 if ((st >> u) & 1) == ((st >> v) & 1) else -1 for u, v, _ in sq_bonds)
        dd = sum(1 if ((st >> u) & 1) == ((st >> v) & 1) else -1 for u, v, _ in dm_bonds)
        dsq_i[idx], ddm_i[idx], dhalf_f[idx] = ds, dd, 7 * (ds // 2) + 5 * dd
        if not seen[idx]:
            r0 = st
            r1 = rot90(r0)
            r2 = rot90(r1)
            r3 = rot90(r2)
            oid = len(reps)
            reps.append(r0)
            for s in (r0, r1, r2, r3, 65535 - r0, 65535 - r1, 65535 - r2, 65535 - r3):
                si = s2i[s]
                seen[si] = True
                s2b[si] = oid

    nb = len(reps)
    dhalf_b = [dhalf_f[s2i[r]] for r in reps]
    orb_adj = []
    for r in reps:
        acc = defaultdict(int)
        for u, v, mmb in sq_bonds:
            if ((r >> u) & 1) != ((r >> v) & 1):
                acc[s2b[s2i[r ^ mmb]]] += 7
        for u, v, mmb in dm_bonds:
            if ((r >> u) & 1) != ((r >> v) & 1):
                acc[s2b[s2i[r ^ mmb]]] += 10
        orb_adj.append(tuple(acc.items()))

    rot1 = [s2i[rot90(s)] for s in st16]
    rot2 = [rot1[r] for r in rot1]
    rot1p = [sp2i[rot90(s)] for s in stp]
    rot2p = [rot1p[r] for r in rot1p]
    sq_flips = [tuple(s2i[s ^ mmb] for u, v, mmb in sq_bonds if ((s >> u) & 1) != ((s >> v) & 1)) for s in st16]
    dm_flips = [tuple(s2i[s ^ mmb] for u, v, mmb in dm_bonds if ((s >> u) & 1) != ((s >> v) & 1)) for s in st16]

    def apply_lin(diag, w_sq, w_dm, vec):
        out = [diag[i] * vec[i] for i in range(n16)]
        for i, vi in enumerate(vec):
            if vi:
                vs, vd = w_sq * vi, w_dm * vi
                for j in sq_flips[i]:
                    out[j] += vs
                for j in dm_flips[i]:
                    out[j] += vd
        return out

    gp = {6: 2, 9: 2, 3: -1, 5: -1, 10: -1, 12: -1}
    quads = ((0, 1, 4, 5), (2, 3, 6, 7), (8, 9, 12, 13), (10, 11, 14, 15))
    wcur = []
    for st in reps:
        prod = 1
        for qbits in quads:
            code = sum(((st >> b) & 1) << j for j, b in enumerate(qbits))
            prod *= gp.get(code, 0)
        wcur.append(prod)
    g_orb = [A_POLY[0] * x for x in wcur]
    for ad in A_POLY[1:]:
        wcur = [dhalf_b[i] * wcur[i] + sum(wt * wcur[j] for j, wt in orb_adj[i]) for i in range(nb)]
        for i in range(nb):
            g_orb[i] += ad * wcur[i]
    for i in range(nb):
        q, rem = divmod(g_orb[i], G_GCD)
        assert rem == 0
        g_orb[i] = q
    gi = [g_orb[s2b[i]] for i in range(n16)]

    assert all(gi[rot1[i]] == gi[i] for i in range(n16))
    sp_16 = [tuple(sp2i[s | (1 << u)] for u in range(16) if not (s & (1 << u))) for s in st16]
    sp_p = [tuple(spp2i[s | (1 << u)] for u in range(16) if not (s & (1 << u))) for s in stp]
    sp_g = [0] * n16p
    for i, val in enumerate(gi):
        if val:
            for j in sp_16[i]:
                sp_g[j] += val
    assert all(x == 0 for x in sp_g)

    lsites, rsites = (3, 7, 11, 15), (0, 4, 8, 12)
    seam_bonds = ((3, 0), (7, 4), (11, 8), (15, 12), (7, 0), (15, 8))
    sz16 = {u: [1 if (s & (1 << u)) else -1 for s in st16] for u in range(16)}
    szp = {u: [1 if (s & (1 << u)) else -1 for s in stp] for u in range(16)}

    t0 = [None] * k
    for iu, u in enumerate(lsites):
        sv = [s * g for s, g in zip(sz16[u], gi)]
        t0[iu] = [T_SCALE * x for x in sv]
        t0[4 + iu] = apply_lin(dhalf_f, 7, 10, sv)

    t1, t2 = [[0] * n16 for _ in range(k)], [[0] * n16 for _ in range(k)]
    t0p, t1p, t2p = [[0] * n16p for _ in range(k)], [[0] * n16p for _ in range(k)], [[0] * n16p for _ in range(k)]
    for a in range(k):
        assert dot(gi, t0[a]) == 0
        for i, val in enumerate(t0[a]):
            t1[a][rot1[i]] = t2[a][rot2[i]] = val
            if val:
                for j in sp_16[i]:
                    t0p[a][j] += val
        sppt = [0] * n16pp
        for i, val in enumerate(t0p[a]):
            t1p[a][rot1p[i]] = t2p[a][rot2p[i]] = val
            if val:
                for j in sp_p[i]:
                    sppt[j] += val
        assert all(x == 0 for x in sppt)

    a01l, a01r, a11l, a11r = {}, {}, {}, {}
    for uL, uR in zip(lsites, rsites):
        sgl, sgr = [s * g for s, g in zip(sz16[uL], gi)], [s * g for s, g in zip(sz16[uR], gi)]
        a01l[uL], a01r[uR] = [dot(t0[a], sgl) for a in range(k)], [dot(t2[a], sgr) for a in range(k)]
        ml = [[0] * k for _ in range(k)]
        for a in range(k):
            st0pa = [s * x for s, x in zip(szp[uL], t0p[a])]
            for b in range(a, k):
                ml[a][b] = ml[b][a] = dot(st0pa, t0p[b])
        a11l[uL] = a11r[15 - uL] = ml

    at1, ab3, b0_l, b1_l = [], [], [], []
    for uL, uR in seam_bonds:
        sgt, sgb = [s * g for s, g in zip(sz16[p90[uL]], gi)], [s * g for s, g in zip(sz16[p90[uR]], gi)]
        at1.append([dot(t2[a], sgt) for a in range(k)])
        ab3.append([dot(t2[a], sgb) for a in range(k)])
        b0m = [[dot([s * x for s, x in zip(szp[uL], t0p[a])], t1p[c]) for c in range(k)] for a in range(k)]
        b1m = [[dot([s * x for s, x in zip(szp[uR], t2p[a])], t1p[c]) for c in range(k)] for a in range(k)]
        b0_l.append(b0m)
        b1_l.append(b1m)

    ng = dot(gi, gi)
    gt = [[dot(t0[a], t0[b]) for b in range(k)] for a in range(k)]
    um = [[dot(t0[a], t1[b]) for b in range(k)] for a in range(k)]
    vb, hsb, vcb, hs01b = precompute_seam_terms(C_MAT, um, seam_bonds, a01l, a01r, a11l, a11r, at1, ab3, b0_l, b1_l)

    def eval_s5_m5(pval, qval):
        diag = [pval * dsq_i[i] + qval * ddm_i[i] for i in range(n16)]
        eg = dot(gi, apply_lin(diag, 2 * pval, 2 * qval, gi))
        ht0 = [apply_lin(diag, 2 * pval, 2 * qval, t0[a]) for a in range(k)]
        ht = [[dot(t0[a], ht0[b]) for b in range(k)] for a in range(k)]
        hum = [[dot(ht0[a], t1[b]) for b in range(k)] for a in range(k)]
        s5, h5 = recouple_5x5(C_MAT, ng, eg, gt, ht, um, hum, (pval, pval, pval, pval, qval, qval), vb, hsb, vcb, hs01b)
        return s5, [[h5[i][j] + 96 * qval * s5[i][j] for j in range(5)] for i in range(5)]

    s5, m5 = eval_s5_m5(P_UP, Q_UP)
    assert bareiss_ldlt_extract(s5)[:4] == ("PD", 5, 0, 0)
    st_m5, np_m5, nz_m5, nn_m5, y_wit = bareiss_ldlt_extract(m5)
    assert st_m5 == "INDEF" and nn_m5 >= 1 and y_wit is not None
    y_s5_y = sum(y_wit[i] * s5[i][j] * y_wit[j] for i in range(5) for j in range(5))
    y_m5_y = sum(y_wit[i] * m5[i][j] * y_wit[j] for i in range(5) for j in range(5))
    assert y_s5_y > 0 and y_m5_y < 0

    s5_neg, m5_neg = eval_s5_m5(P_UP_NEG, Q_UP_NEG)
    assert s5_neg == s5 and bareiss_ldlt_extract(m5_neg)[:4] == ("PD", 5, 0, 0)
    assert sum(y_wit[i] * m5_neg[i][j] * y_wit[j] for i in range(5) for j in range(5)) > 0

    delta_e = Fraction(y_m5_y, 256 * Q_UP * y_s5_y)
    g_hi = Fraction(P_UP, Q_UP)
    print(f"[upper] PASS g_d < {g_hi} ({float(g_hi):.4f}): C_4|G>=|G>, S_tot^+|G>=0 (11440), (S_tot^+)^2|T_a>=0 (64064), S_5=PD(5/0/0), M_5=INDEF({np_m5}/{nz_m5}/{nn_m5}), y^T S_5 y > 0 & y^T M_5 y < 0 (e/site = -3/8 {float(delta_e):+.9f}); control g=700/1000 PD", file=sys.stderr)
    return g_hi


def main():
    g_lo = verify_lower_bound()
    verify_recoupling_16spin()
    g_hi = verify_upper_bound()
    assert g_lo < g_hi
    print(json.dumps({"interval": [str(g_lo), str(g_hi)]}))


if __name__ == "__main__":
    main()
