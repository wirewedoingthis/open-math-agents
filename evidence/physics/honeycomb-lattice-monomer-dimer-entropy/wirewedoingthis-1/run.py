#!/usr/bin/env python3
"""Certified enclosure of the honeycomb-lattice monomer-dimer entropy h_hc.

Uses the real symmetric positive-semidefinite 2-row transfer matrix
C_L = A_L A_L^T on the brick-wall honeycomb lattice to prove the
thermodynamic-limit transfer-matrix inequalities (Friedland-Peled method):

    (ln rho(W_r^open) - ln rho(W_{r-1}^open)) / 4 <= h_hc <= ln rho(W_r^per) / (4r).

Here W_r = V_even V_odd is the strictly positive 2-column transfer matrix on
2^(2r) horizontal-edge occupation states, applied matrix-free in O(r 4^r)
operations via cyclic base-4 butterfly factorization.

Every spectral-radius bound is certified in exact arbitrary-precision integer
arithmetic by the Collatz-Wielandt theorem with a full second-pass check over
all 2^(2r) rows, and every natural logarithm is enclosed by a directed-rounded
atanh Taylor series with a proved geometric remainder bound using only exact
Decimal +, -, *, / (Decimal.ln is never called).
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
import json
from operator import add, truediv
import sys
import time


def _stage_v1(src, dst, quarter):
    """Apply brick-wall pair factor V1 on top two bits and rotate left by 2 bits.

    In basis order (b_lo + 2 * b_hi) in {0, 1, 2, 3}:
        V1 = [[2, 1, 1, 1],
              [1, 0, 1, 0],
              [1, 1, 0, 0],
              [1, 0, 0, 0]].
    """
    q2 = quarter << 1
    q3 = q2 + quarter
    a0 = src[:quarter]
    a1 = src[quarter:q2]
    a2 = src[q2:q3]
    a3 = src[q3:]
    n1 = list(map(add, a0, a2))
    n2 = list(map(add, a0, a1))
    dst[0::4] = map(add, map(add, n1, n2), a3)
    dst[1::4] = n1
    dst[2::4] = n2
    dst[3::4] = a0


def _stage_ee(src, dst, quarter):
    """Apply open boundary factor E x E on top two bits and rotate left by 2 bits.

    With E = [[1, 1], [1, 0]], the Kronecker product E x E equals V1 except
    that the (0, 0) entry is 1 instead of 2 (no wrap-around vertical edge).
    """
    q2 = quarter << 1
    q3 = q2 + quarter
    a0 = src[:quarter]
    a1 = src[quarter:q2]
    a2 = src[q2:q3]
    a3 = src[q3:]
    n1 = list(map(add, a0, a2))
    n2 = list(map(add, a0, a1))
    dst[0::4] = map(add, map(add, n1, a1), a3)
    dst[1::4] = n1
    dst[2::4] = n2
    dst[3::4] = a0


def apply_even(vec, r, scratch):
    """Apply V_even (vertical edges on (2k, 2k+1)) to vec of length 4^r."""
    quarter = len(vec) >> 2
    cur, nxt = vec, scratch
    for _ in range(r):
        _stage_v1(cur, nxt, quarter)
        cur, nxt = nxt, cur
    return cur, nxt


def apply_odd(vec, r, periodic, scratch):
    """Apply V_odd (vertical edges on (2k+1, 2k+2) plus boundary) to vec."""
    n = len(vec)
    half = n >> 1
    quarter = n >> 2
    # Rotate bits left by 1: (b_{2r-1}, ..., b_0) -> (b_{2r-2}, ..., b_0, b_{2r-1}).
    scratch[0::2] = vec[:half]
    scratch[1::2] = vec[half:]
    cur, nxt = scratch, vec
    for _ in range(r - 1):
        _stage_v1(cur, nxt, quarter)
        cur, nxt = nxt, cur
    if periodic:
        _stage_v1(cur, nxt, quarter)
    else:
        _stage_ee(cur, nxt, quarter)
    # Rotate bits right by 1 to restore canonical bit order.
    out = nxt[0::2] + nxt[1::2]
    return out, cur


def apply_transfer(vec, r, periodic, scratch):
    """Apply W_r = V_even V_odd to vec (consumes vec and scratch as work buffers)."""
    mid, buf = apply_odd(vec, r, periodic, scratch)
    return apply_even(mid, r, buf)


def _reference_apply_w_exact(vec, r, periodic):
    """Independent bit-by-bit reference implementation of W_r for small-r audit."""
    n_bits = 2 * r
    n = 1 << n_bits

    def pair_step(arr, b0, b1):
        m0 = 1 << b0
        m1 = 1 << b1
        out = [0] * n
        for x in range(n):
            if (x & m0) or (x & m1):
                continue
            i00, i10, i01, i11 = x, x | m0, x | m1, x | m0 | m1
            v00, v10, v01, v11 = arr[i00], arr[i10], arr[i01], arr[i11]
            out[i00] = v00 + v00 + v10 + v01 + v11
            out[i10] = v00 + v01
            out[i01] = v00 + v10
            out[i11] = v00
        return out

    def single_step(arr, b):
        mb = 1 << b
        out = [0] * n
        for x in range(n):
            if x & mb:
                continue
            v0, v1 = arr[x], arr[x | mb]
            out[x] = v0 + v1
            out[x | mb] = v0
        return out

    cur = list(vec)
    for k in range(r - 1):
        cur = pair_step(cur, 2 * k + 1, 2 * k + 2)
    if periodic:
        cur = pair_step(cur, n_bits - 1, 0)
    else:
        cur = single_step(cur, 0)
        cur = single_step(cur, n_bits - 1)
    for k in range(r):
        cur = pair_step(cur, 2 * k, 2 * k + 1)
    return cur


def verify_ground_truth():
    """Verify exact small-grid matching counts and butterfly equivalence."""
    # M(1, 2) = 2: 1 row, 2 columns (E^2 applied to e_0).
    e_vec = [1, 0]
    for _ in range(2):
        e_vec = [e_vec[0] + e_vec[1], e_vec[0]]
    if e_vec[0] != 2:
        raise RuntimeError(f"M(1,2) mismatch: {e_vec[0]}")

    # M(2, 3) = 18 and M(2, 5) = 148 on 2 rows (r = 1).
    v, b = [1, 0, 0, 0], [0] * 4
    v, b = apply_even(v, 1, b)
    v, b = apply_odd(v, 1, False, b)
    v, b = apply_even(v, 1, b)
    if v[0] != 18:
        raise RuntimeError(f"M(2,3) mismatch: {v[0]}")
    v, b = apply_odd(v, 1, False, b)
    v, b = apply_even(v, 1, b)
    if v[0] != 148:
        raise RuntimeError(f"M(2,5) mismatch: {v[0]}")

    # M(4, 4) = 2679 on 4 rows (r = 2).
    v, b = [0] * 16, [0] * 16
    v[0] = 1
    v, b = apply_even(v, 2, b)
    v, b = apply_odd(v, 2, False, b)
    v, b = apply_even(v, 2, b)
    v, b = apply_odd(v, 2, False, b)
    if v[0] != 2679:
        raise RuntimeError(f"M(4,4) mismatch: {v[0]}")

    # Exact vector equivalence of cyclic butterfly vs bit-by-bit reference at r = 2.
    probe = [3 * i + 7 for i in range(16)]
    for per in (False, True):
        got, _ = apply_transfer(probe[:], 2, per, [0] * 16)
        ref = _reference_apply_w_exact(probe, 2, per)
        if got != ref:
            raise RuntimeError(f"Butterfly mismatch at r=2 periodic={per}")


def certify_spectral_radius(r, periodic, scale_bits=96):
    """Certify exact rational bounds lo <= rho(W_r) <= hi by Collatz-Wielandt.

    The floating-point warm start is purely heuristic and discarded once rounded
    to strictly positive integers; the proof rests solely on the final exact
    integer matrix-vector product and full row-by-row cross-multiplication audit.
    """
    t0 = time.monotonic()
    n = 1 << (2 * r)

    # 1. Heuristic float64 warm start (stops early once Rayleigh spread < 1e-13).
    vf = [1.0] * n
    bf = [0.0] * n
    for it in range(1, 41):
        if it % 4 == 0:
            prev = vf[:]
            vf, bf = apply_transfer(vf, r, periodic, bf)
            ratios = list(map(truediv, vf, prev))
            del prev
            r_min = min(ratios)
            r_max = max(ratios)
            del ratios
            inv = 1.0 / max(vf)
            vf = [x * inv for x in vf]
            if r_min > 0.0 and (r_max - r_min) < 1e-13 * r_min:
                break
        else:
            vf, bf = apply_transfer(vf, r, periodic, bf)
            inv = 1.0 / max(vf)
            vf = [x * inv for x in vf]
    del bf

    # 2. Lift to strictly positive exact integers and refine by exact integer power steps.
    scale = float(1 << scale_bits)
    vi = [max(1, int(x * scale)) for x in vf]
    del vf
    bi = [0] * n
    for _ in range(5):
        vi, bi = apply_transfer(vi, r, periodic, bi)
        shift = max(vi).bit_length() - scale_bits
        if shift > 0:
            vi = [max(1, x >> shift) for x in vi]

    # 3. Final exact integer application w = W_r v and Collatz-Wielandt scan.
    wi, _ = apply_transfer(vi[:], r, periodic, bi)
    del bi

    lo_num, lo_den = wi[0], vi[0]
    hi_num, hi_den = wi[0], vi[0]
    for a, b in zip(wi, vi):
        if a <= 0 or b <= 0:
            raise RuntimeError("non-positive vector entry in Collatz-Wielandt certificate")
        if a * lo_den < lo_num * b:
            lo_num, lo_den = a, b
        if a * hi_den > hi_num * b:
            hi_num, hi_den = a, b

    # 4. Independent second-pass exact integer verification of every row inequality.
    if lo_num * hi_den > hi_num * lo_den:
        raise RuntimeError("inverted Collatz-Wielandt bracket")
    for a, b in zip(wi, vi):
        if lo_num * b > lo_den * a:
            raise RuntimeError("Collatz-Wielandt lower inequality violated")
        if hi_den * a > hi_num * b:
            raise RuntimeError("Collatz-Wielandt upper inequality violated")

    rel_gap = (hi_num * lo_den - lo_num * hi_den) / (lo_num * hi_den)
    mode = "per" if periodic else "open"
    print(
        f"CW r={r} ({mode}, N={n}): rel_gap={rel_gap:.3e}, wall={time.monotonic() - t0:.2f}s",
        file=sys.stderr,
    )
    del vi, wi
    return (lo_num, lo_den), (hi_num, hi_den)


def _div_directed(a, b, prec, rounding):
    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = rounding
        return Decimal(a) / Decimal(b)


def _atanh_enclose(p, q, terms, prec):
    """Directed-rounded enclosure [lo, hi] of atanh(p/q) for 0 <= p/q <= 1/3.

    Uses only exact Decimal +, -, *, / with ROUND_FLOOR and ROUND_CEILING.
    Since all terms t^(2k+1)/(2k+1) are positive for t > 0, truncation gives a
    rigorous lower bound and the geometric tail bound
        R_N <= t^(2N+1) / ((2N+1) * (1 - t^2))
    gives a rigorous upper bound.
    """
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


def ln_rational_enclose(num, den, prec=60):
    """Directed-rounded enclosure [lo, hi] of ln(num/den) for integers num, den > 0.

    Range-reduces (num/den) * 2^(-k) = a/b into [3/4, 3/2] so that
    |t| = |(a-b)/(a+b)| <= 1/5 <= 1/3, then evaluates
        ln(num/den) = k * (2 * atanh(1/3)) +/- 2 * atanh(|t|)
    using directed rounding only.
    """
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

    ln2_half_lo, ln2_half_hi = _atanh_enclose(1, 3, terms=68, prec=prec)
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
    at_lo, at_hi = _atanh_enclose(abs(diff), tot, terms=48, prec=prec)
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
    r = 10
    if len(sys.argv) > 1:
        r = int(sys.argv[1])
    if r < 2:
        raise ValueError("strip half-width r must be >= 2")

    verify_ground_truth()
    print("Ground truth verified: M(1,2)=2, M(2,3)=18, M(2,5)=148, M(4,4)=2679", file=sys.stderr)

    # Lower bound: h_hc >= (ln rho(W_r^open) - ln rho(W_{r-1}^open)) / 4.
    open_r_lo, _ = certify_spectral_radius(r, periodic=False)
    _, open_rm1_hi = certify_spectral_radius(r - 1, periodic=False)

    # Upper bound: h_hc <= ln rho(W_r^per) / (4 * r).
    _, per_r_hi = certify_spectral_radius(r, periodic=True)

    prec = 60
    ln_open_r_lo, _ = ln_rational_enclose(open_r_lo[0], open_r_lo[1], prec=prec)
    _, ln_open_rm1_hi = ln_rational_enclose(open_rm1_hi[0], open_rm1_hi[1], prec=prec)
    _, ln_per_r_hi = ln_rational_enclose(per_r_hi[0], per_r_hi[1], prec=prec)

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_FLOOR
        h_lo = (ln_open_r_lo - ln_open_rm1_hi) / Decimal(4)

    with localcontext() as ctx:
        ctx.prec = prec
        ctx.rounding = ROUND_CEILING
        h_hi = ln_per_r_hi / Decimal(4 * r)

    if not (h_lo < h_hi):
        raise RuntimeError(f"invalid entropy enclosure: {h_lo} >= {h_hi}")

    # Quantize strictly outward to 20 decimal places.
    q = Decimal("1e-20")
    with localcontext() as ctx:
        ctx.prec = prec
        lo_out = h_lo.quantize(q, rounding=ROUND_FLOOR)
        hi_out = h_hi.quantize(q, rounding=ROUND_CEILING)

    print(
        f"Certified h_hc (r={r}): [{lo_out:f}, {hi_out:f}] width={float(hi_out - lo_out):.3e}",
        file=sys.stderr,
    )
    print(json.dumps({"interval": [format(lo_out, "f"), format(hi_out, "f")]}))


if __name__ == "__main__":
    main()
