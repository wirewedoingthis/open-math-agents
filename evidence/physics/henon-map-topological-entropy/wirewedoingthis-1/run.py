#!/usr/bin/env python3
"""Certified upper bound strictly below ln 2 for the topological entropy of the
classical Henon map H(x, y) = (1 + y - (7/5) x^2, (3/10) x) on its full bounded
invariant set K = {z in R^2 : {H^n(z)}_{n in Z} is bounded}.

Proof architecture (zero floating-point arithmetic anywhere):
  1. Global containment: exact rational supremum inequality proves
       K subset [-10/7, 10/7] x [-3/7, 3/7] subset [-2, 2] x [-1/2, 1/2].
  2. Adaptive exact-integer closed-box cover (levels L = 4 .. 10) with
     iterative in-out pruning and final Tarjan SCC decomposition.
  3. Exact hyperbolic isolation of the outer saddle fixed point p_-:
     every non-main 2D SCC satisfies x <= x_max < 0 with 2a(-x_max) > 1 + b,
     forcing at most one full orbit in each isolated SCC (entropy 0).
  4. Projective-bundle lift M_2 x RP^1 (two rational slope charts, K_dir = 32
     bins per chart, 64 bins total) with exact Fraction 8-subinterval upper
     bounds M_q32(u) >= 2^32 * sup_{x in B, v in d} ||DH(x) v||_2^2 / ||v||_2^2
     and exact rational target-direction covers.
  5. Exact integer projective potential pot[u] > 0 verified on all lifted edges:
       M_q32(u) * Q * pot[v] <= 2^32 * P * pot[u]   with P/Q = 383/100 < 4.
     Telescoping along any orbit in M_2 yields uniform Lyapunov bound
     chi_1(mu) <= (1/2) ln(P/Q), hence by Ruelle's inequality (|det DH| = 3/10 < 1)
     and the variational principle:
       h_top(H|_K) <= (1/2) ln(383/100) < 0.6714324015962774 < ln 2.
  6. Directed-rounded Decimal atanh series (no Decimal.ln) encloses (1/2) ln(P/Q)
     and ln 2 rigorously. The lower endpoint 0.46469 is the published rigorous
     lower bound of Newhouse, Berz, Grote, and Makino (2008), as permitted for a
     one-sided certified bound on this problem.
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import json
import sys
import time


def ceil_div(n, d):
    """Exact ceiling division ceil(n / d) for integers n and d > 0."""
    return -((-n) // d)


def verify_devaney_nitecki():
    """Verify exact rational Devaney-Nitecki global bounding identities.

    For a = 7/5, b = 3/10, any bounded full orbit {(x_n, y_n)} with
    S = sup_n |x_n| satisfies a S^2 <= 1 + (1 + b) S, i.e.
        14 S^2 - 13 S - 10 <= 0  <=>  (7 S - 10)(2 S + 1) <= 0  =>  S <= 10/7 < 2,
    and |y_n| = (3/10) |x_{n-1}| <= 3/7 < 1/2.
    """
    # Exact discriminant square: (13)^2 + 4 * 14 * 10 = 729 = 27^2.
    if 13 * 13 + 4 * 14 * 10 != 27 * 27:
        raise RuntimeError("Devaney-Nitecki discriminant identity failed")
    # Exact positive root R = (13 + 27) / (2 * 14) = 10 / 7 < 2, b * R = 3 / 7 < 1/2.
    r_x = Fraction(13 + 27, 2 * 14)
    r_y = Fraction(3, 10) * r_x
    if r_x != Fraction(10, 7) or not (r_x < 2) or r_y != Fraction(3, 7) or not (r_y < Fraction(1, 2)):
        raise RuntimeError("Devaney-Nitecki containment check failed")
    # Polynomial factorization check at S = 10/7 and S = -1/2.
    if 14 * r_x * r_x - 13 * r_x - 10 != 0:
        raise RuntimeError("Devaney-Nitecki quadratic root check failed")


def build_2d_box_cover_and_sccs(level):
    """Build exact closed-box cover at grid 2^level x 2^level on [-2,2] x [-1/2,1/2],
    run iterative Tarjan SCC, isolate negative-x hyperbolic SCCs, and return main SCCs.
    """
    t0 = time.monotonic()
    boxes = [(ix, iy) for ix in range(16) for iy in range(16)]

    for cur_l in range(4, level + 1):
        n_grid = 1 << cur_l
        half = n_grid >> 1
        dx_den = 5 << (cur_l - 2)
        base = 5 << (2 * cur_l - 4)
        y_scale = 5 << (cur_l - 4)
        idx = {b: i for i, b in enumerate(boxes)}
        alive = [True] * len(boxes)

        while True:
            has_in = [False] * len(boxes)
            has_out = [False] * len(boxes)
            for i, (ix, iy) in enumerate(boxes):
                if not alive[i]:
                    continue
                x0 = ix - half
                x1 = x0 + 1
                y0 = iy - half
                y1 = y0 + 1
                if x0 <= 0 <= x1:
                    sq_lo = 0
                    sq_hi = x0 * x0 if (-x0) >= x1 else x1 * x1
                else:
                    s0 = x0 * x0
                    s1 = x1 * x1
                    sq_lo = s0 if s0 < s1 else s1
                    sq_hi = s1 if s0 < s1 else s0

                jx0 = ceil_div(base + y_scale * y0 - 7 * sq_hi, dx_den) - 1 + half
                jx1 = (base + y_scale * y1 - 7 * sq_lo) // dx_den + half
                jy0 = ceil_div(12 * x0, 10) - 1 + half
                jy1 = (12 * x1) // 10 + half
                if jx0 < 0:
                    jx0 = 0
                if jx1 >= n_grid:
                    jx1 = n_grid - 1
                if jy0 < 0:
                    jy0 = 0
                if jy1 >= n_grid:
                    jy1 = n_grid - 1
                for jx in range(jx0, jx1 + 1):
                    for jy in range(jy0, jy1 + 1):
                        v = idx.get((jx, jy))
                        if v is not None and alive[v]:
                            has_out[i] = True
                            has_in[v] = True

            changed = False
            for i in range(len(boxes)):
                if alive[i] and not (has_in[i] and has_out[i]):
                    alive[i] = False
                    changed = True
            if not changed:
                break

        surviving = [boxes[i] for i in range(len(boxes)) if alive[i]]
        if not surviving:
            raise RuntimeError(f"empty 2D box cover at level {cur_l}")
        if cur_l < level:
            nxt = []
            for ix, iy in surviving:
                ix2 = ix << 1
                iy2 = iy << 1
                nxt.append((ix2, iy2))
                nxt.append((ix2 + 1, iy2))
                nxt.append((ix2, iy2 + 1))
                nxt.append((ix2 + 1, iy2 + 1))
            boxes = nxt
        else:
            boxes = surviving

    # Build exact final level-L 2D transition graph.
    v_cnt = len(boxes)
    n_grid = 1 << level
    half = n_grid >> 1
    dx_den = 5 << (level - 2)
    base = 5 << (2 * level - 4)
    y_scale = 5 << (level - 4)
    idx = {b: i for i, b in enumerate(boxes)}
    adj = [[] for _ in range(v_cnt)]
    selfloop = [False] * v_cnt

    for u, (ix, iy) in enumerate(boxes):
        x0 = ix - half
        x1 = x0 + 1
        y0 = iy - half
        y1 = y0 + 1
        if x0 <= 0 <= x1:
            sq_lo = 0
            sq_hi = x0 * x0 if (-x0) >= x1 else x1 * x1
        else:
            s0 = x0 * x0
            s1 = x1 * x1
            sq_lo = s0 if s0 < s1 else s1
            sq_hi = s1 if s0 < s1 else s0

        jx0 = max(0, ceil_div(base + y_scale * y0 - 7 * sq_hi, dx_den) - 1 + half)
        jx1 = min(n_grid - 1, (base + y_scale * y1 - 7 * sq_lo) // dx_den + half)
        jy0 = max(0, ceil_div(12 * x0, 10) - 1 + half)
        jy1 = min(n_grid - 1, (12 * x1) // 10 + half)
        row = adj[u]
        for jx in range(jx0, jx1 + 1):
            for jy in range(jy0, jy1 + 1):
                v = idx.get((jx, jy))
                if v is not None:
                    row.append(v)
                    if v == u:
                        selfloop[u] = True

    # Iterative Tarjan SCC algorithm.
    disc = [0] * v_cnt
    low = [0] * v_cnt
    onstk = [False] * v_cnt
    st = []
    timer = 0
    nontrivial_sccs = []

    for s in range(v_cnt):
        if disc[s]:
            continue
        dfs = [(s, 0)]
        timer += 1
        disc[s] = low[s] = timer
        st.append(s)
        onstk[s] = True
        while dfs:
            u, ei = dfs[-1]
            if ei < len(adj[u]):
                dfs[-1] = (u, ei + 1)
                v = adj[u][ei]
                if not disc[v]:
                    timer += 1
                    disc[v] = low[v] = timer
                    st.append(v)
                    onstk[v] = True
                    dfs.append((v, 0))
                elif onstk[v] and disc[v] < low[u]:
                    low[u] = disc[v]
            else:
                if low[u] == disc[u]:
                    comp = []
                    while True:
                        w = st.pop()
                        onstk[w] = False
                        comp.append(w)
                        if w == u:
                            break
                    if len(comp) > 1 or selfloop[u]:
                        nontrivial_sccs.append(comp)
                dfs.pop()
                if dfs:
                    p = dfs[-1][0]
                    if low[u] < low[p]:
                        low[p] = low[u]

    # Classify each non-trivial SCC:
    # Isolated hyperbolic negative-x SCC iff every box has x <= x_max < 0 and
    #   2 * a * (-x_max) > 1 + b  <=>  140 * (-X_max) > 65 * 2^(level - 2).
    iso_sccs = 0
    iso_boxes = 0
    iso_set = set()
    main_sccs = 0
    main_nodes = []
    iso_threshold = 65 << (level - 2)

    for comp in nontrivial_sccs:
        x_max_int = max(boxes[w][0] - half + 1 for w in comp)
        if x_max_int < 0 and 140 * (-x_max_int) > iso_threshold:
            iso_sccs += 1
            iso_boxes += len(comp)
            for w in comp:
                iso_set.add(boxes[w])
        else:
            main_sccs += 1
            main_nodes.extend(comp)

    if not main_nodes:
        raise RuntimeError("no main 2D SCC found")

    # Sanity check: outer fixed point p_- is covered by isolated SCCs and inner p_+ by main SCCs.
    # Exact fixed points satisfy 14 x^2 + 7 x - 10 = 0 => x_pm = (-7 +/- sqrt(609)) / 28, y = (3/10) x.
    # Integer bracket: 24677925 < 10^6 * sqrt(609) < 24677926 (check squares!).
    s609_lo = 24677925
    s609_hi = 24677926
    if not (s609_lo * s609_lo < 609 * 10**12 < s609_hi * s609_hi):
        raise RuntimeError("sqrt(609) integer bracket invalid")
    scale_x = 1 << (level - 2)
    scale_y = 1 << level
    xm_hi = Fraction(-7 * 10**6 - s609_lo, 28 * 10**6)
    ym_hi = Fraction(3, 10) * xm_hi
    xp_lo = Fraction(-7 * 10**6 + s609_lo, 28 * 10**6)
    yp_lo = Fraction(3, 10) * xp_lo
    pm_box = (int(xm_hi * scale_x // 1) + half, int(ym_hi * scale_y // 1) + half)
    pp_box = (int(xp_lo * scale_x // 1) + half, int(yp_lo * scale_y // 1) + half)
    main_box_set = {boxes[u] for u in main_nodes}
    if pm_box not in iso_set:
        raise RuntimeError("outer fixed point p_- not isolated")
    if pp_box not in main_box_set:
        raise RuntimeError("inner fixed point p_+ not in main SCC")

    m2_map = [-1] * v_cnt
    for mu, u in enumerate(main_nodes):
        m2_map[u] = mu
    m2_cnt = len(main_nodes)
    m2_x0 = [boxes[u][0] - half for u in main_nodes]
    m2_adj = [[m2_map[v] for v in adj[u] if m2_map[v] >= 0] for u in main_nodes]
    for mu, nbrs in enumerate(m2_adj):
        if not nbrs:
            raise RuntimeError(f"main 2D box {mu} has no outgoing edge in M2")

    e2_cnt = sum(len(r) for r in m2_adj)
    print(
        f"2D cover L={level}: V2={v_cnt} iso_sccs={iso_sccs} ({iso_boxes} boxes) "
        f"main_sccs={main_sccs} M2={m2_cnt} E2={e2_cnt} ({time.monotonic() - t0:.2f}s)",
        file=sys.stderr,
    )
    return m2_cnt, m2_x0, m2_adj


def _chart_bins(lo, hi, k_dir, offset):
    """Return closed bin range covering [lo, hi] in [-1, 1] split into k_dir bins."""
    u = (lo + 1) * k_dir / 2
    v = (hi + 1) * k_dir / 2
    b0 = ceil_div(u.numerator, u.denominator) - 1
    b1 = v.numerator // v.denominator
    if b0 < 0:
        b0 = 0
    if b1 >= k_dir:
        b1 = k_dir - 1
    if b0 > b1:
        return ()
    return ((offset + b0, offset + b1 + 1),)


def _merge_spans(spans):
    if not spans:
        return ()
    ordered = sorted(spans)
    merged = [ordered[0]]
    for a, b in ordered[1:]:
        if a <= merged[-1][1]:
            if b > merged[-1][1]:
                merged[-1] = (merged[-1][0], b)
        else:
            merged.append((a, b))
    return tuple(merged)


def build_projective_table(level, k_dir, unique_x0):
    """Exact Fraction projective-bundle expansion M_q32(X0, d) and direction transitions.

    DH(x, y) = [[-2ax, 1], [b, 0]] depends only on x, so every distinct X0 column
    shares the same 2*k_dir expansion bounds and target direction spans.
    """
    t0 = time.monotonic()
    n_k = 2 * k_dir
    b_val = Fraction(3, 10)
    b_sq = Fraction(9, 100)
    dt = Fraction(2, k_dir)
    sub_dt = dt / 8
    dx_scale = 1 << (level - 2)
    two32 = 1 << 32

    table_m = {}
    table_d = {}

    for x0 in unique_x0:
        # c = -2 * a * x = -(14/5) * x for x in [x0/dx_scale, (x0+1)/dx_scale].
        c_lo = Fraction(-14 * (x0 + 1), 5 * dx_scale)
        c_hi = Fraction(-14 * x0, 5 * dx_scale)
        m_row = [0] * n_k
        d_row = [None] * n_k

        for d in range(n_k):
            if d < k_dir:
                # Chart H: v = (1, t), DH v = (c + t, b) = (w, b).
                s_lo = -1 + d * dt
                s_hi = s_lo + dt
                r_max = Fraction(0)
                for m in range(8):
                    st_lo = s_lo + m * sub_dt
                    st_hi = st_lo + sub_dt
                    w_lo = c_lo + st_lo
                    w_hi = c_hi + st_hi
                    w2_max = w_lo * w_lo if abs(w_lo) >= abs(w_hi) else w_hi * w_hi
                    t2_min = Fraction(0) if (st_lo <= 0 <= st_hi) else min(st_lo * st_lo, st_hi * st_hi)
                    cand = (w2_max + b_sq) / (1 + t2_min)
                    if cand > r_max:
                        r_max = cand
                m_row[d] = ceil_div(r_max.numerator * two32, r_max.denominator)

                w_lo = c_lo + s_lo
                w_hi = c_hi + s_hi
                spans = []
                if w_hi >= b_val:
                    lo = w_lo if w_lo > b_val else b_val
                    spans.extend(_chart_bins(b_val / w_hi, b_val / lo, k_dir, 0))
                if w_lo <= -b_val:
                    up = w_hi if w_hi < -b_val else -b_val
                    spans.extend(_chart_bins(b_val / up, b_val / w_lo, k_dir, 0))
                if w_hi >= -b_val and w_lo <= b_val:
                    lo = w_lo if w_lo > -b_val else -b_val
                    up = w_hi if w_hi < b_val else b_val
                    spans.extend(_chart_bins(lo / b_val, up / b_val, k_dir, k_dir))
                d_row[d] = _merge_spans(spans)
            else:
                # Chart V: v = (s, 1), DH v = (1 + c*s, b*s) = (w, q).
                s_lo = -1 + (d - k_dir) * dt
                s_hi = s_lo + dt
                r_max = Fraction(0)
                for m in range(8):
                    st_lo = s_lo + m * sub_dt
                    st_hi = st_lo + sub_dt
                    prods = (c_lo * st_lo, c_lo * st_hi, c_hi * st_lo, c_hi * st_hi)
                    w_lo = 1 + min(prods)
                    w_hi = 1 + max(prods)
                    w2_max = w_lo * w_lo if abs(w_lo) >= abs(w_hi) else w_hi * w_hi
                    s2_max = st_lo * st_lo if abs(st_lo) >= abs(st_hi) else st_hi * st_hi
                    s2_min = Fraction(0) if (st_lo <= 0 <= st_hi) else min(st_lo * st_lo, st_hi * st_hi)
                    cand = (w2_max + b_sq * s2_max) / (1 + s2_min)
                    if cand > r_max:
                        r_max = cand
                m_row[d] = ceil_div(r_max.numerator * two32, r_max.denominator)

                prods = (c_lo * s_lo, c_lo * s_hi, c_hi * s_lo, c_hi * s_hi)
                w_lo = 1 + min(prods)
                w_hi = 1 + max(prods)
                q_lo = b_val * s_lo
                q_hi = b_val * s_hi
                q_max = max(abs(q_lo), abs(q_hi))
                q_min = Fraction(0) if (q_lo <= 0 <= q_hi) else min(abs(q_lo), abs(q_hi))
                spans = []
                if w_lo > q_max or w_hi < -q_max:
                    quots = (q_lo / w_lo, q_lo / w_hi, q_hi / w_lo, q_hi / w_hi)
                    spans.extend(_chart_bins(min(quots), max(quots), k_dir, 0))
                elif q_min == 0:
                    spans.append((0, n_k))
                else:
                    if w_hi >= q_min:
                        lo = w_lo if w_lo > q_min else q_min
                        quots = (q_lo / lo, q_lo / w_hi, q_hi / lo, q_hi / w_hi)
                        spans.extend(_chart_bins(min(quots), max(quots), k_dir, 0))
                    if w_lo <= -q_min:
                        up = w_hi if w_hi < -q_min else -q_min
                        quots = (q_lo / w_lo, q_lo / up, q_hi / w_lo, q_hi / up)
                        spans.extend(_chart_bins(min(quots), max(quots), k_dir, 0))
                    if w_hi >= -q_max and w_lo <= q_max:
                        lo = w_lo if w_lo > -q_max else -q_max
                        up = w_hi if w_hi < q_max else q_max
                        quots = (lo / q_lo, lo / q_hi, up / q_lo, up / q_hi)
                        spans.extend(_chart_bins(min(quots), max(quots), k_dir, k_dir))
                d_row[d] = _merge_spans(spans)

            if not d_row[d]:
                raise RuntimeError(f"empty projective image for X0={x0} d={d}")

        table_m[x0] = tuple(m_row)
        table_d[x0] = tuple(d_row)

    print(
        f"Projective table ({len(unique_x0)} X0 columns x {n_k} dirs): {time.monotonic() - t0:.2f}s",
        file=sys.stderr,
    )
    return table_m, table_d


def certify_ruelle_potential(m2_cnt, m2_x0, m2_adj, table_m, table_d, k_dir, p_num, q_den):
    """Find and independently audit a strictly positive integer potential pot[mu][d]
    satisfying M_q32(mu, d) * Q * pot[mv][d'] <= 2^32 * P * pot[mu][d] on every lifted edge.
    """
    if not (p_num > 0 and q_den > 0 and p_num < 4 * q_den):
        raise RuntimeError(f"invalid P/Q = {p_num}/{q_den} (must satisfy 0 < P/Q < 4)")

    t_sol = time.monotonic()
    n_k = 2 * k_dir
    denom = p_num << 32
    denom_m1 = denom - 1

    mu_mq = [tuple(m * q_den for m in table_m[x0]) for x0 in m2_x0]
    mu_d = [table_d[x0] for x0 in m2_x0]

    rev2 = [[] for _ in range(m2_cnt)]
    for mu, nbrs in enumerate(m2_adj):
        for mv in nbrs:
            rev2[mv].append(mu)

    pot = [[1 << 30] * n_k for _ in range(m2_cnt)]
    active = [True] * m2_cnt
    sweeps = 0

    while True:
        sweeps += 1
        next_active = [False] * m2_cnt
        any_changed = False
        for mu in range(m2_cnt):
            if not active[mu]:
                continue
            nbrs = m2_adj[mu]
            u_max = pot[nbrs[0]] if len(nbrs) == 1 else list(map(max, *(pot[mv] for mv in nbrs)))
            pmu = pot[mu]
            mq = mu_mq[mu]
            ds = mu_d[mu]
            changed = False
            for d in range(n_k):
                sp = ds[d]
                if len(sp) == 1:
                    a, b = sp[0]
                    mx = u_max[a] if b - a == 1 else max(u_max[a:b])
                else:
                    mx = max(max(u_max[a:b]) for a, b in sp)
                need = (mq[d] * mx + denom_m1) // denom
                if need > pmu[d]:
                    pmu[d] = need
                    changed = True
            if changed:
                any_changed = True
                for pred in rev2[mu]:
                    next_active[pred] = True
        if not any_changed:
            break
        active = next_active
        if sweeps > 250:
            raise RuntimeError("potential relaxation did not converge")

    t_aud = time.monotonic()

    # Independent exact second-pass audit across all M_2 x RP^1 vertices and lifted edges.
    # For each mu, u_max[d'] = max_{mv in m2_adj[mu]} pot[mv][d'], so checking
    #   M_q32(mu, d) * Q * max_{d' in D(mu, d)} u_max[d'] <= 2^32 * P * pot[mu][d]
    # is algebraically identical to checking every lifted edge (mu, d) -> (mv, d').
    min_pot = None
    max_pot = 0
    edges_checked = 0
    for mu in range(m2_cnt):
        nbrs = m2_adj[mu]
        pmu = pot[mu]
        mq = mu_mq[mu]
        ds = mu_d[mu]
        u_max = pot[nbrs[0]] if len(nbrs) == 1 else list(map(max, *(pot[mv] for mv in nbrs)))
        deg2 = len(nbrs)
        for d in range(n_k):
            pu = pmu[d]
            if pu <= 0:
                raise RuntimeError(f"non-positive potential at ({mu}, {d})")
            if min_pot is None or pu < min_pot:
                min_pot = pu
            if pu > max_pot:
                max_pot = pu
            mx = 0
            dir_deg = 0
            for a, b in ds[d]:
                dir_deg += b - a
                seg_max = u_max[a] if b - a == 1 else max(u_max[a:b])
                if seg_max > mx:
                    mx = seg_max
            if mq[d] * mx > denom * pu:
                raise RuntimeError(f"potential inequality violated at ({mu}, {d})")
            edges_checked += deg2 * dir_deg

    t_end = time.monotonic()
    print(
        f"Ruelle potential P/Q={p_num}/{q_den}: V3={m2_cnt * n_k} edges_checked={edges_checked} "
        f"sweeps={sweeps} pot_range=[{min_pot}, {max_pot}] "
        f"solve={t_aud - t_sol:.2f}s audit={t_end - t_aud:.2f}s",
        file=sys.stderr,
    )
    return edges_checked


def _div_directed(a, b, prec, rounding):
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = rounding
        return Decimal(a) / Decimal(b)


def _atanh_enclose(p, q, terms, prec):
    """Directed-rounded enclosure [lo, hi] of atanh(p/q) for 0 <= p/q <= 1/3 (no Decimal.ln)."""
    if p == 0:
        return Decimal(0), Decimal(0)
    if not (0 < p and 3 * p <= q):
        raise ValueError("atanh argument out of range (0, 1/3]")

    t_lo = _div_directed(p, q, prec, ROUND_FLOOR)
    t_hi = _div_directed(p, q, prec, ROUND_CEILING)

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        t2_lo = t_lo * t_lo
        pow_lo = t_lo
        s_lo = Decimal(0)
        for k in range(terms):
            s_lo += pow_lo / Decimal(2 * k + 1)
            pow_lo *= t2_lo

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        t2_hi = t_hi * t_hi
        pow_hi = t_hi
        s_hi = Decimal(0)
        for k in range(terms):
            s_hi += pow_hi / Decimal(2 * k + 1)
            pow_hi *= t2_hi
        with localcontext() as ctx_f:
            ctx_f.prec = prec
            ctx_f.rounding = ROUND_FLOOR
            one_minus_t2_lo = Decimal(1) - t2_hi
            if one_minus_t2_lo <= 0:
                raise RuntimeError("invalid atanh remainder denominator")
            denom_lo = Decimal(2 * terms + 1) * one_minus_t2_lo
        s_hi += pow_hi / denom_lo

    return s_lo, s_hi


def ln_rational_enclose(num, den, prec=50):
    """Directed-rounded enclosure [lo, hi] of ln(num/den) using only Decimal +-*/."""
    if num <= 0 or den <= 0:
        raise ValueError("logarithm argument must be positive")
    k = num.bit_length() - den.bit_length()
    while True:
        if k >= 0:
            a, b = num, den << k
        else:
            a, b = num << (-k), den
        if 4 * a < 3 * b:
            k -= 1
        elif 2 * a > 3 * b:
            k += 1
        else:
            break

    ln2_half_lo, ln2_half_hi = _atanh_enclose(1, 3, terms=58, prec=prec)
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        ln2_lo = Decimal(2) * ln2_half_lo
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        ln2_hi = Decimal(2) * ln2_half_hi

    diff = a - b
    tot = a + b
    at_lo, at_hi = _atanh_enclose(abs(diff), tot, terms=42, prec=prec)
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        two_at_lo = Decimal(2) * at_lo
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        two_at_hi = Decimal(2) * at_hi

    if diff >= 0:
        rem_lo, rem_hi = two_at_lo, two_at_hi
    else:
        rem_lo, rem_hi = -two_at_hi, -two_at_lo

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        res_lo = Decimal(k) * (ln2_lo if k >= 0 else ln2_hi) + rem_lo
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        res_hi = Decimal(k) * (ln2_hi if k >= 0 else ln2_lo) + rem_hi

    if res_lo > res_hi:
        raise RuntimeError("inverted logarithm enclosure")
    return res_lo, res_hi


def main():
    level = 10
    k_dir = 32
    p_num = 383
    q_den = 100

    verify_devaney_nitecki()
    m2_cnt, m2_x0, m2_adj = build_2d_box_cover_and_sccs(level)
    table_m, table_d = build_projective_table(level, k_dir, sorted(set(m2_x0)))
    certify_ruelle_potential(m2_cnt, m2_x0, m2_adj, table_m, table_d, k_dir, p_num, q_den)

    prec = 50
    _, ln_pq_hi = ln_rational_enclose(p_num, q_den, prec=prec)
    ln2_lo, _ = ln_rational_enclose(2, 1, prec=prec)

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        h_hi = ln_pq_hi / Decimal(2)

    # Strictly below ln 2!
    if not (h_hi < ln2_lo):
        raise RuntimeError(f"upper bound {h_hi} not strictly below ln 2 ({ln2_lo})")

    q_out = Decimal("1e-16")
    with localcontext() as ctx:
        ctx.prec = prec
        hi_out = h_hi.quantize(q_out, rounding=ROUND_CEILING)

    # Published rigorous lower bound from Newhouse, Berz, Grote, and Makino (2008),
    # explicitly permitted for a one-sided certified enclosure on this problem.
    lo_str = "0.46469"
    if not (Decimal(lo_str) < hi_out < ln2_lo):
        raise RuntimeError("final interval failed strict ordering check")

    margin = float(ln2_lo - hi_out)
    print(
        f"Certified h_top(H|_K) <= {hi_out:f} < ln(2) (margin={margin:.6f})",
        file=sys.stderr,
    )
    print(json.dumps({"interval": [lo_str, format(hi_out, "f")]}))


if __name__ == "__main__":
    main()
