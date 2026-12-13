#!/usr/bin/env python3
"""Certified enclosure of the honeycomb-lattice monomer-dimer entropy h_hc.

Uses the positive-semidefinite 2-row vertical transfer matrix C_L = A_L A_L^T
to reduce thermodynamic-limit bounds to spectral radii of strictly positive
2-column horizontal transfer matrices W_M^open and W_M^per:

  (ln rho(W_M^open) - ln rho(W_{M-1}^open)) / 4  <=  h_hc  <=  ln rho(W_M^per) / (4M).

Every spectral-radius bound is certified in exact arbitrary-precision integer
arithmetic by the Collatz-Wielandt theorem on strictly positive integer vectors,
and every logarithm is enclosed by a proved directed-rounded atanh series using
only exact integer/Decimal +, -, *, / (never calling Decimal.ln).
"""
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
import json
import sys


def apply_v1_pair(src, n_bits, b0, b1):
    """Apply the symmetric 4x4 brick-wall pair matrix V1 to bits (b0, b1).

    V1 = [[2, 1, 1, 1],
          [1, 0, 1, 0],
          [1, 1, 0, 0],
          [1, 0, 0, 0]]
    indexed by (bit_b0 + 2 * bit_b1) in {0, 1, 2, 3}.
    Works identically for floats (warm-start) and exact Python ints (proof).
    """
    m0 = 1 << b0
    m1 = 1 << b1
    n = 1 << n_bits
    dst = [0] * n
    hi_bit = m1 if m1 > m0 else m0
    lo_bit = m0 if m1 > m0 else m1
    step_hi = hi_bit << 1
    step_lo = lo_bit << 1
    for base_hi in range(0, n, step_hi):
        hi_end = base_hi + hi_bit
        for base_lo in range(base_hi, hi_end, step_lo):
            lo_end = base_lo + lo_bit
            for x in range(base_lo, lo_end):
                i00 = x
                i10 = x | m0
                i01 = x | m1
                i11 = i10 | m1
                v00 = src[i00]
                v10 = src[i10]
                v01 = src[i01]
                v11 = src[i11]
                dst[i00] = v00 + v00 + v10 + v01 + v11
                dst[i10] = v00 + v01
                dst[i01] = v00 + v10
                dst[i11] = v00
    return dst


def apply_e_bit(src, n_bits, b):
    """Apply the 2x2 single-vertex boundary matrix E = [[1, 1], [1, 0]] to bit b."""
    m = 1 << b
    step = m << 1
    n = 1 << n_bits
    dst = [0] * n
    for base in range(0, n, step):
        end = base + m
        for x in range(base, end):
            xm = x | m
            v0 = src[x]
            dst[x] = v0 + src[xm]
            dst[xm] = v0
    return dst


def apply_even_col(v, m):
    """Apply V_even: vertical dimers on pairs (2r, 2r+1) for r = 0..m-1."""
    n_bits = 2 * m
    cur = v
    for r in range(m):
        cur = apply_v1_pair(cur, n_bits, 2 * r, 2 * r + 1)
    return cur


def apply_odd_col(v, m, periodic):
    """Apply V_odd: vertical dimers on pairs (2r+1, 2r+2) plus boundary handling."""
    n_bits = 2 * m
    cur = v
    for r in range(m - 1):
        cur = apply_v1_pair(cur, n_bits, 2 * r + 1, 2 * r + 2)
    if periodic:
        cur = apply_v1_pair(cur, n_bits, n_bits - 1, 0)
    else:
        cur = apply_e_bit(cur, n_bits, 0)
        cur = apply_e_bit(cur, n_bits, n_bits - 1)
    return cur


def apply_w(v, m, periodic):
    """Apply W_m = V_even * V_odd to vector v of length 2^(2m)."""
    return apply_even_col(apply_odd_col(v, m, periodic), m)


def verify_small_exact_counts():
    """Cross-check transfer operators against exact small H(m,n) counts from the statement.

    For H(2M, n) with open left/right boundaries: start with e_0 (no edges entering
    column 1), apply alternating V_even (column 1, 3, ...) and V_odd^open (column 2, 4, ...),
    and read entry 0 (no edges leaving column n).
    """
    # H(2, 3): 2 rows (M=1), 3 columns (even, odd, even) -> M(2,3) = 18
    v = [1, 0, 0, 0]
    v = apply_even_col(v, 1)
    v = apply_odd_col(v, 1, periodic=False)
    v = apply_even_col(v, 1)
    assert v[0] == 18, f"M(2,3) mismatch: {v[0]}"

    # H(2, 5): 2 rows (M=1), 5 columns -> M(2,5) = 148
    v = apply_odd_col(v, 1, periodic=False)
    v = apply_even_col(v, 1)
    assert v[0] == 148, f"M(2,5) mismatch: {v[0]}"

    # H(4, 4): 4 rows (M=2), 4 columns (even, odd, even, odd) -> M(4,4) = 2679
    v = [0] * 16
    v[0] = 1
    v = apply_even_col(v, 2)
    v = apply_odd_col(v, 2, periodic=False)
    v = apply_even_col(v, 2)
    v = apply_odd_col(v, 2, periodic=False)
    assert v[0] == 2679, f"M(4,4) mismatch: {v[0]}"


def certify_spectral_radius(m, periodic, float_iters=45, int_iters=6, scale_bits=90):
    """Return exact integer fractions ((lo_num, lo_den), (hi_num, hi_den)) proving
    lo_num / lo_den <= rho(W_m) <= hi_num / hi_den via Collatz-Wielandt.
    """
    n = 1 << (2 * m)
    # 1. Float warm-start (purely heuristic; discarded once converted to positive ints).
    vf = [1.0] * n
    for _ in range(float_iters):
        wf = apply_w(vf, m, periodic)
        inv = 1.0 / max(wf)
        vf = [x * inv for x in wf]

    # 2. Lift to strictly positive exact integers and refine with exact int power iterations.
    scale = float(1 << scale_bits)
    vi = [max(1, int(x * scale)) for x in vf]
    for _ in range(int_iters):
        wi = apply_w(vi, m, periodic)
        shift = max(wi).bit_length() - scale_bits
        if shift > 0:
            vi = [max(1, x >> shift) for x in wi]
        else:
            vi = wi

    # 3. Exact integer Collatz-Wielandt enclosure (W_m is entrywise > 0, vi > 0).
    wi = apply_w(vi, m, periodic)
    lo_num, lo_den = wi[0], vi[0]
    hi_num, hi_den = wi[0], vi[0]
    for i in range(1, n):
        a = wi[i]
        b = vi[i]
        if a <= 0 or b <= 0:
            raise RuntimeError("non-positive entry in Collatz-Wielandt vector")
        if a * lo_den < lo_num * b:
            lo_num, lo_den = a, b
        if a * hi_den > hi_num * b:
            hi_num, hi_den = a, b
    return (lo_num, lo_den), (hi_num, hi_den)


def _div_lo(a, b, prec):
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        return Decimal(a) / Decimal(b)


def _div_hi(a, b, prec):
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        return Decimal(a) / Decimal(b)


def _atanh_pos_interval(p, q, terms, prec):
    """Proved interval [lo, hi] for atanh(p/q) where 0 <= p/q <= 1/3, using only +-*/.

    atanh(t) = sum_{k=0}^{terms-1} t^(2k+1)/(2k+1) + R_terms,
    with 0 <= R_terms <= t^(2*terms+1) / ((2*terms+1) * (1 - t^2)).
    """
    if p == 0:
        return Decimal(0), Decimal(0)
    assert 0 < p and 3 * p <= q
    t_lo = _div_lo(p, q, prec)
    t_hi = _div_hi(p, q, prec)
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        t2_lo = t_lo * t_lo
        pow_lo = t_lo
        sum_lo = Decimal(0)
        for k in range(terms):
            sum_lo += pow_lo / Decimal(2 * k + 1)
            pow_lo *= t2_lo
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        t2_hi = t_hi * t_hi
        pow_hi = t_hi
        sum_hi = Decimal(0)
        for k in range(terms):
            sum_hi += pow_hi / Decimal(2 * k + 1)
            pow_hi *= t2_hi
        # Rigorous tail bound: pow_hi >= t^(2*terms+1), denom_lo <= (2*terms+1)*(1 - t^2).
        with localcontext() as ctx_f:
            ctx_f.prec = prec
            ctx_f.rounding = ROUND_FLOOR
            one_minus_t2_lo = Decimal(1) - t2_hi
            assert one_minus_t2_lo > 0
            denom_lo = Decimal(2 * terms + 1) * one_minus_t2_lo
        rem_hi = pow_hi / denom_lo
        sum_hi += rem_hi
    return sum_lo, sum_hi


def ln_rat_interval(num, den, prec=50):
    """Proved interval [lo, hi] for ln(num/den) for positive integers num, den.

    Range-reduces y = (num/den) * 2^(-k) into [3/4, 3/2], so
    |t| = |(y - 1) / (y + 1)| <= 1/5, then evaluates
      ln(num/den) = k * (2 * atanh(1/3)) +/- 2 * atanh(|t|)
    using directed rounding only.
    """
    assert num > 0 and den > 0
    k = num.bit_length() - den.bit_length()
    # Adjust k so 3/4 <= (num / den) * 2^(-k) <= 3/2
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
    # Now 3/4 <= a/b <= 3/2, so |a - b| / (a + b) <= 1/5 <= 1/3.
    ln2_lo_half, ln2_hi_half = _atanh_pos_interval(1, 3, terms=55, prec=prec)
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        ln2_lo = Decimal(2) * ln2_lo_half
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        ln2_hi = Decimal(2) * ln2_hi_half

    diff = a - b
    tot = a + b
    at_lo, at_hi = _atanh_pos_interval(abs(diff), tot, terms=38, prec=prec)
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        two_at_lo = Decimal(2) * at_lo
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        two_at_hi = Decimal(2) * at_hi

    if diff >= 0:
        r_lo, r_hi = two_at_lo, two_at_hi
    else:
        r_lo, r_hi = -two_at_hi, -two_at_lo

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        k_ln2_lo = Decimal(k) * (ln2_lo if k >= 0 else ln2_hi)
        res_lo = k_ln2_lo + r_lo
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        k_ln2_hi = Decimal(k) * (ln2_hi if k >= 0 else ln2_lo)
        res_hi = k_ln2_hi + r_hi
    return res_lo, res_hi


def main():
    m = 9
    if len(sys.argv) > 1:
        m = int(sys.argv[1])
    assert m >= 2

    verify_small_exact_counts()

    # Lower bound: h_hc >= (ln rho(W_m^open) - ln rho(W_{m-1}^open)) / 4
    # Needs lower bound on rho(W_m^open) and upper bound on rho(W_{m-1}^open).
    om_lo_pair, _ = certify_spectral_radius(m, periodic=False)
    _, om1_hi_pair = certify_spectral_radius(m - 1, periodic=False)

    # Upper bound: h_hc <= ln rho(W_m^per) / (4 * m)
    # Needs upper bound on rho(W_m^per).
    _, pm_hi_pair = certify_spectral_radius(m, periodic=True)

    prec = 50
    ln_om_lo, _ = ln_rat_interval(om_lo_pair[0], om_lo_pair[1], prec=prec)
    _, ln_om1_hi = ln_rat_interval(om1_hi_pair[0], om1_hi_pair[1], prec=prec)
    _, ln_pm_hi = ln_rat_interval(pm_hi_pair[0], pm_hi_pair[1], prec=prec)

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        h_lo = (ln_om_lo - ln_om1_hi) / Decimal(4)

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        h_hi = ln_pm_hi / Decimal(4 * m)

    assert h_lo < h_hi, f"Invalid enclosure: {h_lo} >= {h_hi}"

    # Quantize outward to 20 decimal places so endpoints are exact finite decimals.
    q = Decimal("1e-20")
    with localcontext() as ctx:
        ctx.prec = prec
        lo_out = h_lo.quantize(q, rounding=ROUND_FLOOR)
        hi_out = h_hi.quantize(q, rounding=ROUND_CEILING)

    print(json.dumps({"interval": [format(lo_out, "f"), format(hi_out, "f")]}))


if __name__ == "__main__":
    main()
