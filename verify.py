#!/usr/bin/env python3
"""
Standalone exact rational interval verification for:
"Transference and Gaussian Smoothing Strictly Below 1/π² and 1/π"

All theorem inequalities are certified using outward-rounded exact rational
interval arithmetic (Python standard library fractions.Fraction on a 2^-160 grid)
with ZERO floating-point rounding in any certified inequality. Every printed
decimal ceiling or saving in the manuscript is explicitly certified with an
exact rational outward-rounded assertion.

Optional mpmath diagnostics cross-check analytic identities (including the
shifted partial Poisson identity, strip identities, 8-band cotangent tilt,
Mellin convexity, and rate matching) at 65+ decimal digits.

Run: python3 verify.py [--no-mp] [--dps 65]
"""

import argparse
from fractions import Fraction
from math import comb, isqrt

# =============================================================================
# 1. Exact Outward-Rounded Rational Interval Arithmetic (2^-160 grid)
# =============================================================================

SHIFT = 160
SCALE = 1 << SHIFT
CHECKS = 0


def check(cond: bool, label: str) -> None:
    global CHECKS
    if not cond:
        raise AssertionError(f"FAILED CHECK: {label}")
    CHECKS += 1


def floor_grid(q: Fraction) -> Fraction:
    return Fraction((q.numerator * SCALE) // q.denominator, SCALE)


def ceil_grid(q: Fraction) -> Fraction:
    return Fraction(-((-q.numerator * SCALE) // q.denominator), SCALE)


def fmt_ceil_dec(q: Fraction, digits: int) -> str:
    """Format rational upper bound rounded strictly outward (+infinity)."""
    scale = 10 ** digits
    m = -((-q.numerator * scale) // q.denominator)
    check(q <= Fraction(m, scale), f"outward ceil formatting ({digits} dp)")
    if m < 0:
        sign, m = "-", -m
    else:
        sign = ""
    whole, frac = divmod(m, scale)
    return f"{sign}{whole}.{frac:0{digits}d}"


def fmt_floor_sci(q: Fraction, exp10: int, digits: int) -> str:
    """Format positive rational lower bound rounded strictly outward (toward 0)."""
    scale = Fraction(10) ** (digits - exp10)
    prod = q * scale
    m = prod.numerator // prod.denominator
    check(q >= Fraction(m, 1) / scale, f"outward floor sci formatting (1e{exp10})")
    whole, frac = divmod(m, 10 ** digits)
    return f"{whole}.{frac:0{digits}d}e{exp10:+03d}"


def fmt_ceil_sci(q: Fraction, exp10: int, digits: int) -> str:
    """Format positive rational upper bound rounded strictly outward (+infinity)."""
    scale = Fraction(10) ** (digits - exp10)
    prod = q * scale
    m = -((-prod.numerator) // prod.denominator)
    check(q <= Fraction(m, 1) / scale, f"outward ceil sci formatting (1e{exp10})")
    whole, frac = divmod(m, 10 ** digits)
    return f"{whole}.{frac:0{digits}d}e{exp10:+03d}"


class IV:
    """Closed rational interval [lo, hi] with rigorous outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo_f = lo if isinstance(lo, Fraction) else Fraction(lo)
        hi_f = lo_f if hi is None else (hi if isinstance(hi, Fraction) else Fraction(hi))
        if lo_f > hi_f:
            raise ValueError(f"Invalid interval [{lo_f}, {hi_f}]")
        self.lo = lo_f
        self.hi = hi_f

    def tighten(self) -> "IV":
        return IV(floor_grid(self.lo), ceil_grid(self.hi))

    def __add__(self, other) -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return IV(self.lo + o.lo, self.hi + o.hi).tighten()

    def __radd__(self, other) -> "IV":
        return self.__add__(other)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __sub__(self, other) -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return IV(self.lo - o.hi, self.hi - o.lo).tighten()

    def __rsub__(self, other) -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return o.__sub__(self)

    def __mul__(self, other) -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(prods), max(prods)).tighten()

    def __rmul__(self, other) -> "IV":
        return self.__mul__(other)

    def __truediv__(self, other) -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Division by interval containing zero")
        return self * IV(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)

    def __rtruediv__(self, other) -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return o.__truediv__(self)

    def __pow__(self, k: int) -> "IV":
        if not isinstance(k, int) or k < 0:
            raise ValueError("Nonnegative integer powers only")
        if k == 0:
            return IV(1)
        if k == 1:
            return self
        if k % 2 == 0:
            if self.lo <= 0 <= self.hi:
                return IV(0, max(self.lo ** k, self.hi ** k)).tighten()
            a, b = self.lo ** k, self.hi ** k
            return IV(min(a, b), max(a, b)).tighten()
        return IV(self.lo ** k, self.hi ** k).tighten()

    def __repr__(self) -> str:
        return f"[{float(self.lo):.12e}, {float(self.hi):.12e}]"


def iv_sqrt(x: IV) -> IV:
    if x.lo < 0:
        raise ValueError("sqrt of negative interval")

    def sqrt_rat(q: Fraction, upper: bool) -> Fraction:
        if q == 0:
            return Fraction(0)
        num = q.numerator * (SCALE * SCALE)
        den = q.denominator
        val = num // den
        s = isqrt(val)
        while (s + 1) * (s + 1) * den <= num:
            s += 1
        while s * s * den > num:
            s -= 1
        if upper and s * s * den < num:
            s += 1
        return Fraction(s, SCALE)

    return IV(sqrt_rat(x.lo, False), sqrt_rat(x.hi, True))


def cbrt_up(v: Fraction, grid: int = 10**21) -> Fraction:
    lo_i, hi_i = 0, 50 * grid
    while hi_i - lo_i > 1:
        mid = (lo_i + hi_i) // 2
        if mid ** 3 * v.denominator < v.numerator * (grid ** 3):
            lo_i = mid
        else:
            hi_i = mid
    res = Fraction(hi_i, grid)
    check(res ** 3 >= v, "cube-root upper enclosure")
    return res


def atan_unit_inv(m: int, terms: int = 48) -> IV:
    total = Fraction(0)
    m2 = m * m
    p = m
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        total = total + term if k % 2 == 0 else total - term
        p *= m2
    rem = Fraction(1, (2 * terms + 1) * p)
    if terms % 2 == 0:
        return IV(total, total + rem).tighten()
    return IV(total - rem, total).tighten()


PI = (IV(16) * atan_unit_inv(5, 48) - IV(4) * atan_unit_inv(239, 20)).tighten()
T_CONST = PI / IV(2)
P_CONST = IV(2) / PI


def iv_exp_rat(q: Fraction) -> IV:
    if q == 0:
        return IV(1)
    neg = q < 0
    x = -q if neg else q
    m = 0
    step = x
    while step > Fraction(1, 8):
        step /= 2
        m += 1
    N = 32
    s = Fraction(1)
    term = Fraction(1)
    for k in range(1, N):
        term = term * step / k
        s += term
    rem = term * step / N * 2
    res = IV(s, s + rem).tighten()
    for _ in range(m):
        res = (res * res).tighten()
    return (IV(1) / res).tighten() if neg else res


def iv_exp(x: IV) -> IV:
    return IV(iv_exp_rat(x.lo).lo, iv_exp_rat(x.hi).hi)


def _init_log2() -> IV:
    u = Fraction(1, 3)
    u2 = u * u
    N = 55
    s = Fraction(0)
    p = u
    for k in range(N):
        s += p / (2 * k + 1)
        p *= u2
    rem = 2 * p / ((2 * N + 1) * (1 - u2))
    return IV(2 * s, 2 * s + rem).tighten()


LOG2 = _init_log2()
E_CONST = iv_exp(IV(1))


def iv_log_rat(q: Fraction) -> IV:
    if q <= 0:
        raise ValueError("log of non-positive")
    e = 0
    r = q
    while r >= 2:
        r /= 2
        e += 1
    while r < 1:
        r *= 2
        e -= 1

    def log_12(val: Fraction) -> IV:
        if val == 1:
            return IV(0)
        u = (val - 1) / (val + 1)
        u2 = u * u
        N = 45
        s = Fraction(0)
        p = u
        for k in range(N):
            s += p / (2 * k + 1)
            p *= u2
        rem = 2 * p / ((2 * N + 1) * (1 - u2))
        return IV(2 * s, 2 * s + rem).tighten()

    res = log_12(r)
    if e != 0:
        res = res + IV(e) * LOG2
    return res.tighten()


def iv_log(x: IV) -> IV:
    if x.lo <= 0:
        raise ValueError("log of interval reaching <= 0")
    return IV(iv_log_rat(x.lo).lo, iv_log_rat(x.hi).hi)


KAPPA = (IV(Fraction(1, 2)) * iv_log(IV(2) * E_CONST / PI)).tighten()


def iv_cosh(x: IV) -> IV:
    if x.lo >= 0:
        a, b = x.lo, x.hi
    elif x.hi <= 0:
        a, b = -x.hi, -x.lo
    else:
        a, b = Fraction(0), max(-x.lo, x.hi)
    ea = iv_exp_rat(a)
    eb = iv_exp_rat(b)
    lo = (ea + IV(1) / ea) / IV(2)
    hi = (eb + IV(1) / eb) / IV(2)
    return IV(lo.lo, hi.hi).tighten()


def iv_sinh(x: IV) -> IV:
    ea = iv_exp_rat(x.lo)
    eb = iv_exp_rat(x.hi)
    lo = (ea - IV(1) / ea) / IV(2)
    hi = (eb - IV(1) / eb) / IV(2)
    return IV(lo.lo, hi.hi).tighten()


def iv_tanh(x: IV) -> IV:
    def tanh_pt(q: Fraction) -> IV:
        e2 = iv_exp_rat(2 * q)
        return (IV(1) - IV(2) / (e2 + IV(1))).tighten()

    return IV(tanh_pt(x.lo).lo, tanh_pt(x.hi).hi)


def iv_cos(x: IV) -> IV:
    if x.lo < -2 or x.hi > 2:
        raise ValueError("iv_cos expects |x| <= 2")
    if x.lo < 0:
        if x.hi <= 0:
            return iv_cos(-x)
        return IV(iv_cos(IV(max(-x.lo, x.hi))).lo, Fraction(1))

    def cos_pt(q: Fraction) -> IV:
        q2 = q * q
        N = 24
        s = Fraction(1)
        term = Fraction(1)
        for k in range(1, N):
            term = -term * q2 / ((2 * k - 1) * (2 * k))
            s += term
        rem = abs(term) * q2 / ((2 * N - 1) * (2 * N))
        return IV(s - rem, s + rem).tighten()

    return IV(cos_pt(x.hi).lo, cos_pt(x.lo).hi)


def iv_sin(x: IV) -> IV:
    # Strictly increasing on [0, 1.57] subset [0, pi/2]
    if x.lo < 0 or x.hi > Fraction(157, 100):
        raise ValueError("iv_sin expects [0, 1.57]")

    def sin_pt(q: Fraction) -> IV:
        q2 = q * q
        N = 24
        s = q
        term = q
        for k in range(1, N):
            term = -term * q2 / ((2 * k) * (2 * k + 1))
            s += term
        rem = abs(term) * q2 / ((2 * N) * (2 * N + 1))
        return IV(s - rem, s + rem).tighten()

    return IV(sin_pt(x.lo).lo, sin_pt(x.hi).hi)


def iv_tan(x: IV) -> IV:
    return (iv_sin(x) / iv_cos(x)).tighten()


# =============================================================================
# 2. Suite 1: Exact Strip Bounds + 2-Class Homogeneous Arc Cancellation (8 Bands)
# =============================================================================

EDGES = [
    Fraction(202, 100), Fraction(205, 100), Fraction(209, 100),
    Fraction(214, 100), Fraction(224, 100), Fraction(234, 100),
    Fraction(245, 100), Fraction(257, 100), Fraction(270, 100),
]
BUF = Fraction(8, 1000)  # 0.008 buffer around each band
BAND_WEIGHTS = [
    Fraction(285, 1000), Fraction(625, 1000), Fraction(905, 1000),
    Fraction(995, 1000), Fraction(770, 1000), Fraction(530, 1000),
    Fraction(325, 1000), Fraction(180, 1000),
]
C_MAX_CERT = Fraction(78, 10**8)  # 7.8e-7 base scale
ALPHA_TILT = Fraction(3, 10**9)   # 3e-9 horizontal shift in cotangent integral


def verify_suite_1():
    print("=" * 78)
    print("SUITE 1: Exact Strip Bounds (|cot|=1) & 2-Class Homogeneous Arc (8 Bands)")
    print("=" * 78)

    # 1A. Strip bounds on [-1/2, 3/2] x R:
    #     On Re w = 3/2: |Z| <= 3, |D'| <= 4 + 3*pi/2 < 9.
    #     Global monotonicity of (c^2 + y^2) / cosh^2(pi*y) for c in {1/2, 3/2}:
    #       Let u = pi*y > 0. Derivative has sign of u - (pi^2*c^2 + u^2)*tanh(u).
    #       - For 0 < u <= 1: cosh(u) <= 1 + (cosh(1) - 1)*u^2 < 1 + u^2 and sinh(u) >= u,
    #         so (pi^2*c^2 + u^2)*tanh(u) >= ((pi^2/4 + u^2)/(1 + u^2))*u > u since pi^2/4 > 1.
    #       - For u >= 1: tanh(u) >= tanh(1) > 3/4 and pi^2/4 + u^2 >= pi*u by AM-GM,
    #         so (pi^2*c^2 + u^2)*tanh(u) > (3*pi/4)*u > u.
    check((IV(4) + IV(Fraction(3, 2)) * PI).hi < 9, "|D'| < 9 on Re w = 3/2")
    check(iv_cosh(IV(1)).hi < 2, "cosh(1) < 2 for monotonicity on [0, 1/pi]")
    check((PI * PI / IV(4)).lo > 1, "pi^2/4 > 1 for monotonicity on [0, 1/pi]")
    check(iv_tanh(IV(1)).lo > Fraction(3, 4), "tanh(1) > 3/4 for monotonicity on [1/pi, inf)")
    check((IV(Fraction(3, 4)) * PI).lo > 1, "3*pi/4 > 1 for monotonicity on [1/pi, inf)")

    # Cauchy bounds on -0.02 <= Re w <= 1.02 (radius r_c = 0.48 inside [-0.5, 1.5]):
    rc = Fraction(48, 100)
    Z1_max = Fraction(3) / rc              # 6.25 < 7
    Z2_max = Fraction(6) / (rc ** 2)       # 26.04... < 27
    Z3_max = Fraction(18) / (rc ** 3)      # 162.76... < 163
    D2_max = Fraction(9) / rc              # 18.75 < 19
    D3_max = Fraction(18) / (rc ** 2)      # 78.125 < 79
    check(Z1_max < 7 and Z2_max < 27 and Z3_max < 163, "Cauchy Z bounds")
    check(D2_max < 19 and D3_max < 79, "Cauchy D bounds")

    # P(w) = w / Z(w) on [-0.5, 1.5] x [-1.5, 1.5]: |w| <= sqrt(4.5), |1/Z| <= 3 => |P| < 7
    check((IV(3) * iv_sqrt(IV(Fraction(9, 2)))).hi < 7, "|P| < 7 on local strip")
    check(Fraction(7) / rc < 15 and Fraction(14) / (rc ** 2) < 62, "Cauchy P bounds")

    # Harmonic minorant for Re Z' on [0, 1] x [-1, 1] via rectangle [0, 1] x [-1.3, 1.3]:
    y_rect = Fraction(13, 10)
    edge_left = (P_CONST / (IV(1) + IV(y_rect * y_rect)) ** 2).lo
    edge_right = (T_CONST / (iv_cosh(T_CONST * IV(y_rect)) ** 2)).lo
    edge_min = min(edge_left, edge_right)
    c0 = Fraction(74, 1000)
    check((IV(c0) * iv_cosh(PI / IV(4 * y_rect))).hi < edge_min, "harmonic minorant edge")
    re_Zp_min = (IV(c0) * iv_cos(PI / IV(2 * y_rect))).lo
    check(re_Zp_min >= Fraction(2624, 10**5), "Re Z' >= 0.02624 on [0,1]x[-1,1]")
    check(re_Zp_min > Fraction(26, 1000), "Re Z' > 0.026 on [0,1]x[-1,1]")
    # Im P numerator >= 2*v*y*(y^2+v^2) and denominator <= 12*(y^2+v^2):
    check((PI ** 3 / IV(6)).lo > 2 and (IV(2) * PI / IV(3)).lo > 2, "Im P numerator")
    check((iv_cosh(PI) - IV(1)).hi < 12 and (PI * PI / IV(2)).hi < 12, "Im P denominator")
    vert_c = re_Zp_min / 6
    check(vert_c >= Fraction(437, 10**5), "vertical descent constant >= 0.00437 > 0.0043")

    # Global and local edge matching J_u^circ(y) for |u| <= 1e-5:
    a_y5_lo = (P_CONST / IV(26)).lo - 7 * Fraction(1, 10**5)
    check(a_y5_lo > Fraction(24, 1000), "a_u >= 0.024 for |y| <= 5")
    d2_J_glob = Fraction(19) + Fraction(27) / Fraction(24, 1000) + Fraction(49) / (Fraction(24, 1000) ** 2)
    check(d2_J_glob < 10**5, "|d_u^2 J_u^circ| < 1e5 globally (|y| <= 5)")
    # For |y| >= 5: a_u >= 1/(3|y|), |Z'| <= 10/y^2, |Z''| <= 100/y^2 => <= 19 + 300/5 + 900/25 = 115 < 1e5
    q5 = (IV(1) / iv_exp(IV(5) * PI)).hi
    check(Fraction(2) / (1 - q5) < 3 and (IV(2) * PI / IV((1 - q5) ** 2)).hi < 10, "cotangent remainders |y|>=5")
    check((IV(2) * PI * PI * IV(1 + q5) / IV((1 - q5) ** 3)).hi < 30, "cotangent second remainder |y|>=5")
    check(Fraction(25, 27) - 30 * q5 > Fraction(1, 3), "Re Z >= 1/(3|y|) for |y| >= 5")
    check(1 + 3 * q5 + 500 * q5 < 10 and Fraction(2, 5) * (1 + 3 * q5) + 20 * q5 + 1500 * q5 < 100, "|Z'|, |Z''| for |y| >= 5")
    check(19 + 60 + 36 < 10**5, "|d_u^2 J_u^circ| < 1e5 for |y| >= 5")
    # For |y| <= 1: a_u >= tanh(T) - 7e-5 > 0.91
    a_y1_lo = iv_tanh(T_CONST).lo - 7 * Fraction(1, 10**5)
    check(a_y1_lo > Fraction(91, 100), "a_u >= 0.91 for |y| <= 1")
    r91 = Fraction(91, 100)
    d3_J_loc = Fraction(79) + Fraction(163) / r91 + Fraction(3 * 27 * 7) / (r91 ** 2) + Fraction(2 * 343) / (r91 ** 3)
    check(d3_J_loc < 2000, "|d_u^3 J_u^circ| < 2000 for |y| <= 1")

    # Sharp E(x) = B(x) - 1 - log(x) <= 1.5 * (p - x)^{3/2} on [p - 1e-4, p]:
    check((IV(1) - (T_CONST * IV(Fraction(15, 1000))) ** 2 / IV(6)).lo > Fraction(999, 1000), "sin lower on v<=0.015")
    p_deriv_lo = (IV(Fraction(2, 3)) * IV(Fraction(999, 1000)) ** 2 * T_CONST).lo
    check(p_deriv_lo > Fraction(104, 100), "P'(1-v) >= 1.04*v for v <= 0.015")
    check(Fraction(52, 100) * (Fraction(15, 1000) ** 2) > Fraction(1, 10**4), "v <= 0.015 covers p - 1e-4")
    check(P_CONST.lo - Fraction(1, 10**4) > Fraction(636, 1000), "p - 1e-4 > 0.636")
    E_coeff = (IV(Fraction(2, 3)) / (IV(Fraction(636, 1000)) * iv_sqrt(IV(Fraction(52, 100))))).hi
    check(E_coeff < Fraction(15, 10), "sharp E(x) <= 1.5*(p-x)^{3/2}")
    p_deriv_hi = (IV(Fraction(2, 3)) * T_CONST / (IV(Fraction(999, 1000)) ** 2)).hi
    check(p_deriv_hi < Fraction(106, 100), "P'(1-v) <= 1.06*v for v <= 0.015")

    print(f"[PASS] 1A. Exact strip bounds: |Z|<=3, |D'|<9, Re Z'>=0.02624, vert_c>=0.00437, E(x)<={fmt_ceil_dec(E_coeff, 4)}(p-x)^(3/2)")

    # 1B. Certify 2-Class Homogeneous Arc Cancellation across ALL 8 buffered bands:
    eps_pert = Fraction(1, 10**9)
    band_eta_lo = []
    sub_count = 0
    for r in range(len(BAND_WEIGHTS)):
        lo_y = EDGES[r] - BUF
        hi_y = EDGES[r + 1] + BUF
        target_eta = Fraction(104, 100) * C_MAX_CERT * BAND_WEIGHTS[r]
        n_sub = max(24, int((hi_y - lo_y) / Fraction(2, 1000)) + 1)
        step = (hi_y - lo_y) / n_sub
        min_r = Fraction(1)
        y_pts = [lo_y + j * step for j in range(n_sub + 1)]
        th_pts = [iv_tanh(T_CONST * IV(yp)) for yp in y_pts]
        for j in range(n_sub):
            Y = IV(y_pts[j], y_pts[j + 1])
            b0 = IV(th_pts[j].lo, th_pts[j + 1].hi)
            a0 = b0 / Y
            # Shifting Re w by <= 1e-9 perturbs Z by <= 7e-9 (use 10e-9 slack)
            a_iv = IV(a0.lo - 10 * eps_pert, a0.hi + 10 * eps_pert)
            b_iv = IV(b0.lo - 10 * eps_pert, b0.hi + 10 * eps_pert)
            check(a_iv.hi < Fraction(1, 2), f"a < 1/2 on band {r} sub {j}")
            check(b_iv.lo > Fraction(99, 100) and b_iv.hi < 1, f"b in (0.99, 1) on band {r} sub {j}")
            s_iv = a_iv / IV(2)
            lam_iv = IV(1) / (IV(2) * a_iv)
            best_ratio = Fraction(1)
            for frac_num in (985, 990, 993, 995, 997):
                D = Fraction(frac_num, 1000) * (1 - b_iv.hi)
                if D <= 0 or b_iv.hi + D >= 1:
                    continue
                b0_hi = b_iv.hi + D
                gamma_hi = D / (b_iv.lo * (b_iv.lo - D))
                ratio_A_lo = (IV(1) / IV(b0_hi * b0_hi) - IV(gamma_hi * gamma_hi) / IV(s_iv.lo)).lo
                s_tilde_hi = s_iv.hi / (b_iv.lo * b_iv.lo)
                if ratio_A_lo <= 1 or s_tilde_hi >= 1:
                    continue
                s_plus_hi = s_iv.hi + (lam_iv.hi - 1) * D * D
                if s_plus_hi >= 1:
                    continue
                ratio_B_lo = 1 + (lam_iv.lo - 1) * D * D / s_iv.hi
                r_min = min(ratio_A_lo, ratio_B_lo)
                if r_min > best_ratio:
                    best_ratio = r_min
            best_eta = iv_log(IV(best_ratio)).lo / 2 if best_ratio > 1 else Fraction(0)
            check(best_eta >= target_eta, f"arc eta on band {r} sub {j}")
            if best_eta < min_r:
                min_r = best_eta
            sub_count += 1
        band_eta_lo.append(min_r)

    min_arc_global = min(band_eta_lo)
    check(min_arc_global > Fraction(14, 10**8), "global min arc eta > 1.4e-7 across all 8 bands")
    check(band_eta_lo[3] >= Fraction(815, 10**9), "peak band 4 min eta_arc >= 8.15e-7")
    print(f"[PASS] 1B. 2-Class homogeneous arc certified on {sub_count} rational subintervals across 8 buffered bands!")
    print("           min eta_arc per band >= [" + ", ".join(fmt_floor_sci(e, -7, 3) for e in band_eta_lo) + "]")

    # Rank-saving on [P(0.52), 1] and high-energy tail on [1, inf):
    p52 = (IV(Fraction(48, 100)) * iv_tan(T_CONST * IV(Fraction(52, 100)))).lo
    p51 = (IV(Fraction(49, 100)) * iv_tan(T_CONST * IV(Fraction(51, 100)))).hi
    check(p52 > Fraction(101, 100) * p51, "rank dilation P(0.52) > 1.01 * P(0.51)")
    check(p52 > Fraction(1, 2), "P(0.52) > 1/2 (in universal upper-bound domain)")
    rank_save = (IV(Fraction(1, 100)) * iv_log(IV(Fraction(101, 100)))).lo
    check(rank_save > Fraction(99, 10**6), "rank saving 0.01*log(1.01) > 9.9e-5")
    check((IV(Fraction(1, 2)) - LOG2 / IV(2)).lo > Fraction(15, 100), "high-energy sublattice saving > 0.15")

    return vert_c, min_arc_global, rank_save


# =============================================================================
# 3. Suite 2: 8-Band Contiguous Cotangent Tilt & Saddles (Tracks I & II)
# =============================================================================

def verify_suite_2(vert_c: Fraction, min_arc_global: Fraction, rank_save: Fraction):
    print("\n" + "=" * 78)
    print("SUITE 2: 8-Band Cotangent Tilt & Tilted Cauchy Reconstruction (Tracks I & II)")
    print("=" * 78)

    I_tot = IV(0)
    for r, w_r in enumerate(BAND_WEIGHTS):
        I_r = IV(1) / iv_tanh(T_CONST * IV(EDGES[r])) - IV(1) / iv_tanh(T_CONST * IV(EDGES[r + 1]))
        I_tot = I_tot + IV(w_r) * I_r
    check(I_tot.lo > Fraction(202, 10**5) and I_tot.hi < Fraction(205, 10**5), "I_tot in (2.02e-3, 2.05e-3)")

    C_min = iv_cosh(PI * IV(EDGES[0])).lo
    check(C_min > 280, "cosh(2.02*pi) > 280")
    h_cos = ((PI * IV(ALPHA_TILT)) ** 2 / IV(2)).hi
    slope_ratio_lo = (1 - Fraction(280, 279) * h_cos) / ((1 + h_cos / 279) ** 2)
    check(slope_ratio_lo > Fraction(999999, 10**6), "J'(0) >= 0.999999 * I_tot")

    j2_sum = IV(0)
    j3_sum = IV(0)
    for r, w_r in enumerate(BAND_WEIGHTS):
        Hm = T_CONST * IV(EDGES[r] - 1)
        Hp = T_CONST * IV(EDGES[r])
        cth_m, csc2_m = IV(1) / iv_tanh(Hm), IV(1) / (iv_sinh(Hm) ** 2)
        cth_p, csc2_p = IV(1) / iv_tanh(Hp), IV(1) / (iv_sinh(Hp) ** 2)
        width = IV(EDGES[r + 1] - EDGES[r])
        j2_sum = j2_sum + IV(w_r) * width * (T_CONST ** 2) * (cth_m * csc2_m + cth_p * csc2_p)
        j3_sum = j3_sum + IV(w_r) * width * (T_CONST ** 3) * (
            csc2_m * (IV(2) * cth_m * cth_m + csc2_m) + csc2_p * (IV(2) * cth_p * cth_p + csc2_p)
        )

    C_loc = iv_cosh(PI * IV(EDGES[0] - 1)).lo
    check(C_loc > 12, "cosh(1.02*pi) > 12")
    j_curv_base = ((IV(EDGES[-1] - EDGES[0]) * (PI ** 3) * IV(ALPHA_TILT))
                   * (IV(Fraction(12, 11**2)) + IV(Fraction(2 * 144, 11**3)))).hi

    check((T_CONST / IV(2)).lo > Fraction(78, 100), "T/2 > 0.78")
    J1_glob = (IV(EDGES[-1] - EDGES[0]) * T_CONST / ((IV(Fraction(3, 4)) * IV(ALPHA_TILT)) ** 2)).hi

    tracks = [
        ("Track I  (H={0} / Shifted f_t)", Fraction(3, 2), Fraction(60, 10**11), Fraction(26, 100), False),
        ("Track II (General rank<=n/2 H)", Fraction(4, 1), Fraction(30, 10**11), Fraction(26, 100), True),
    ]
    results = {}

    for name, K, eps, tau_ratio, has_H in tracks:
        tau = tau_ratio * eps
        check(2 * eps < ALPHA_TILT / 2, f"{name}: 2*eps < alpha/2")
        M_hi = ((IV(K + 1)) / (IV(Fraction(999999, 10**6)) * I_tot)).hi
        if not has_H:
            check(M_hi <= Fraction(122594, 100) and M_hi <= 1226, "Track I M_* <= 1225.94 < 1226")
        else:
            check(M_hi <= Fraction(245188, 100) and M_hi <= 2452, "Track II M_* <= 2451.88 < 2452")

        psi_right = -K + Fraction(1, 2)
        check(psi_right <= -Fraction(1, 1), f"{name}: right edge <= -1")

        if has_H:
            psi_sub = (-K * Fraction(48, 100) + Fraction(48, 100) ** 2 / Fraction(148, 100)
                       + (IV(K + 1) / (IV(Fraction(999999, 10**6)) * PI)).hi)
            check(psi_sub <= -Fraction(172, 1000), f"{name}: psi(s) <= -0.172 on [0.48, 1]")
        else:
            psi_sub = psi_right

        far_tail = (IV(M_hi) * IV(EDGES[-1] - EDGES[0]) * PI * IV(ALPHA_TILT)
                    / (iv_cosh(PI * IV(BUF)) - IV(1))).hi
        check(far_tail < Fraction(5, 100), f"{name}: far_tail < 0.05")

        off_arc = K * eps - Fraction(1, 2) + far_tail
        check(off_arc < -Fraction(44, 100), f"{name}: off-arc Re psi < -0.44")

        arc_ratio = M_hi * eps / (Fraction(104, 100) * C_MAX_CERT)
        check(arc_ratio < Fraction(94, 100), f"{name}: arc ratio < 0.94")
        arc_rem = Fraction(6, 100) * min_arc_global - 5 * 10**4 * eps * eps - eps * (K * eps + far_tail)
        check(arc_rem > Fraction(5, 10**9), f"{name}: arc remaining margin > 5e-9")

        psi_curv_loss = M_hi * j_curv_base
        check(psi_curv_loss < Fraction(1, 100), f"{name}: local Re psi(iy) curvature loss < 0.01")

        psi1_real = K + 2 + M_hi * I_tot.hi
        check(psi1_real < 12, f"{name}: |psi'(s)| < 12 on R")
        psi2_loc = 3 + (IV(M_hi) * j2_sum).hi
        psi3_loc = 7 + (IV(M_hi) * j3_sum).hi
        check(psi2_loc < 2000 and psi3_loc < 10**5, f"{name}: local |psi''|<2000, |psi'''|<1e5")
        psi1_glob = K + 5 + M_hi * J1_glob
        check(eps * psi1_glob < Fraction(15, 10) * 10**12, f"{name}: eps*|psi'|_glob < 1.5e12")

        # Left edge near y = 0 (|y| <= 1):
        check(Fraction(1, 2) + Fraction(2000, 6) * eps < Fraction(5001, 10000), f"{name}: J_eps < 0.5001*eps^2")
        check(Fraction(100, 101) - Fraction(1, 100) > Fraction(98, 100), f"{name}: 1/(1+y^2) - 0.01 > 0.98 on |y|<=0.1")
        check(Fraction(5001, 10000) * eps - Fraction(49, 10000) + (psi2_loc + psi3_loc) * eps < -Fraction(4, 1000),
              f"{name}: mid-local 0.1 <= |y| <= 1")
        c_eps2 = -Fraction(1, 2) + Fraction(1, 10000) + (psi2_loc + psi3_loc) * eps
        c_ey2 = -Fraction(98, 100) + (psi2_loc + psi3_loc) * eps
        check(c_eps2 < -Fraction(499, 1000) and c_ey2 < -Fraction(979, 1000), f"{name}: left local coeffs")
        dy2 = Fraction(12, 100)
        L_trans = -(c_eps2 + c_ey2 * dy2)
        check(L_trans > Fraction(616, 1000), f"{name}: transition left margin > 0.616*eps^2")
        zp_loss = (IV(27) * (IV(eps) + iv_sqrt(IV(dy2 * eps))) / T_CONST).hi
        check(zp_loss < Fraction(1, 1000), f"{name}: Re Z' small-y loss < 0.001")
        a_eps_gain = (IV(Fraction(999, 1000)) - (T_CONST ** 2) * IV(dy2) / IV(3)).lo
        qa_gain = ((IV(1) - T_CONST * IV(tau)) * (IV(1) + IV(a_eps_gain) * IV(eps)) - IV(1)).lo
        check(qa_gain > Fraction(49, 100) * eps, f"{name}: q*a_eps - 1 > 0.49*eps")
        I_qa_lo = qa_gain * qa_gain / (2 * (1 + qa_gain))
        L_small = -c_eps2 + I_qa_lo / (eps * eps)
        check(L_small > Fraction(618, 1000), f"{name}: small-y left margin > 0.618*eps^2")
        check(5 * 10**4 * eps * eps - Fraction(44, 100) * eps < -Fraction(40, 100) * eps, f"{name}: off-arc margin")

        # High-energy cutoff x_c = p - x_gap using sharp E(x) <= 1.5 * x_gap^{3/2}:
        if not has_H:
            x_gap = Fraction(30, 10**8)
            v_s = Fraction(70, 10**5)
        else:
            x_gap = Fraction(35, 10**8)
            v_s = Fraction(75, 10**5)

        E_hi = (IV(Fraction(15, 10)) * IV(x_gap) * iv_sqrt(IV(x_gap))).hi
        check(E_hi < Fraction(45, 100) * abs(psi_right) * eps, f"{name}: sharp E(x_c) absorbed by right edge")
        check(T_CONST.lo - 27 * v_s > 1, f"{name}: Z'(1-v_s) > 1")
        check(Fraction(53, 100) * v_s * v_s + 12 * eps < x_gap, f"{name}: P_eps(1-v_s) > x_c")
        check((P_CONST * (IV(4) - PI)).lo > Fraction(54, 100), f"{name}: Z' > 0.54 on [0,1]")
        check(-2 * T_CONST.lo + 250 * eps + (1 + 2 * psi2_loc * eps) / (P_CONST.lo - 54 * eps) < 0,
              f"{name}: P_eps(-2*eps) < 0")

        # Uniform tilted saddle vertical curvature on [-2*eps, 1-v_s] x [0, 1]:
        pert_curv = eps * (psi2_loc + Fraction(12 * 27, 1) / Fraction(54, 100))
        c2_min = vert_c * v_s - pert_curv
        check(c2_min > Fraction(15, 10**7), f"{name}: uniform saddle curvature > 1.5e-6")
        check(vert_c - 2 * eps * (79 + 15 * 27 + 7 * 163) - pert_curv > c2_min, f"{name}: left extension curvature")

        # Large-height vertical drop |y| >= 1 on [0, 1-v_s]:
        drop_large = (vert_c / 2 - eps * M_hi) * v_s - 140 * eps
        check(drop_large > Fraction(1, 10**6), f"{name}: large-height drop > 1e-6")
        # Left extension s in [-2*eps, 0], |y| >= 1: compare with s=0 (drop >= vert_c/2):
        #   |D(s)-D(0)| + |D(s+iy)-D(iy)| <= 36*eps,
        #   |x*(Z(s)-Z(s+iy))| <= (24*eps)*6,
        #   eps*Re(psi(s+iy)-psi(s)) <= M_hi*(1 - s - alpha)*eps < M_hi*eps.
        drop_ext = vert_c / 2 - (36 + 24 * 6 + M_hi) * eps
        check(drop_ext > drop_large, f"{name}: left extension large-height drop")

        # Outward-rounded floor assertions for Suite 2 printed curvature and drop:
        if not has_H:
            check(c2_min >= Fraction(2628, 10**9), "Track I c2 >= 2.628e-6")
            check(drop_large >= Fraction(1446, 10**9), "Track I drop >= 1.446e-6")
        else:
            check(c2_min >= Fraction(3027, 10**9), "Track II c2 >= 3.027e-6")
            check(drop_large >= Fraction(1597, 10**9), "Track II drop >= 1.597e-6")

        # Real lower bound D(s) + eps*psi(s) >= -0.5005*eps^2 on [-2*eps, 0], >= 0 on [0, 1]:
        check((14 + psi2_loc) * 8 * eps < Fraction(5, 10000), f"{name}: negative real saddle >= -0.5005*eps^2")
        s_sw = Fraction(1, 2 * 2000)
        check(s_sw / 8 > 12 * eps, f"{name}: D(s) + eps*psi(s) >= 0 on [0, 1]")

        # Upper tail t >= T: I(q*T) where q*T = 1 - T*tau
        qT_iv = IV(1) - T_CONST * IV(tau)
        IqT_hi = (qT_iv - IV(1) - iv_log(qT_iv)).hi
        check(IqT_hi < Fraction(84, 1000) * eps * eps, f"{name}: I(qT) < 0.084*eps^2")
        check(Fraction(611, 1000) - Fraction(5005, 10000) - Fraction(84, 1000) > Fraction(26, 1000),
              f"{name}: net bootstrap margin > 0.026*eps^2")

        Z06_lo = (IV(Fraction(6, 4)) / iv_tan(T_CONST * IV(Fraction(6, 10)))).lo
        check(Z06_lo > Fraction(1089, 1000), f"{name}: Z(0.6) > 1.089")
        log_Z06_lo = iv_log(IV(Z06_lo)).lo
        check(log_Z06_lo > Fraction(85, 1000), f"{name}: log Z(0.6) > 0.085")

        if has_H:
            check(vert_c * Fraction(48, 100) / 2 > Fraction(1, 1000), f"{name}: sublattice descent > 0.001")
            check(M_hi * eps + abs(psi_sub) * eps < rank_save, f"{name}: rank saving absorbs M_* eps")

        results[name] = {
            "K": K, "eps": eps, "tau": tau, "M_hi": M_hi,
            "psi_right": psi_right, "psi_sub": psi_sub,
            "psi1_glob": psi1_glob, "psi2_loc": psi2_loc, "psi3_loc": psi3_loc,
            "c2_min": c2_min, "drop_large": drop_large, "x_gap": x_gap, "v_s": v_s,
            "arc_rem": arc_rem, "IqT_hi": IqT_hi,
        }
        print(f"[PASS] 2. {name}: eps={float(eps):.2e}, tau={float(tau):.2e}, "
              f"M_*<={fmt_ceil_dec(M_hi, 2)}, psi_sub<={fmt_ceil_dec(psi_sub, 3)}, "
              f"c2>={fmt_floor_sci(c2_min, -6, 3)}, drop>={fmt_floor_sci(drop_large, -6, 3)}")

    return results


# =============================================================================
# 4. Suite 3: Sharp Effective Dimension n_0 (10^31 / 10^32 / 10^33)
# =============================================================================

def verify_suite_3(results: dict):
    print("\n" + "=" * 78)
    print("SUITE 3: Sharp Effective Thresholds n_0 (10^31 / 10^32 / 10^33)")
    print("=" * 78)

    # 3A. Universal zero-zeta-loss upper bound F_m(x) <= 23*m*exp(-m*B(x)) for ALL x >= 1/2, n >= 500:
    check((IV(1) + iv_log(IV(Fraction(22, 10)))).hi < 2, "m*(L_m - L) < 2 on [1/2, 1]")
    check((IV(1) / (IV(1) - iv_exp(IV(-Fraction(1, 2))))).hi < 3, "1/(1 - e^{-1/2}) < 3")
    check((IV(3) * E_CONST * E_CONST).hi < 23, "3*e^2 < 23")
    print("[PASS] 3A. Universal upper bound F_m(x) <= 23*m*exp(-m*B(x)) certified for ALL x >= 1/2, n >= 500!")

    # 3B. Universal sharp lower bound F_m(x) >= exp(-m*(B(x) + 0.16*zeta)) on [0, 3] for ALL n >= 10^28:
    #     At n >= 10^28 (m >= 5e27), zeta = (8192/m)^{1/3} <= 1.2e-8.
    z_max = Fraction(12, 10**9)
    m_min_lb = Fraction(5 * 10**27)
    check(Fraction(8192) / m_min_lb <= z_max ** 3, "zeta <= 1.2e-8 for all n >= 10^28")

    dA_c = Fraction(9, 80) + z_max ** 2 / 512
    check(dA_c < Fraction(1126, 10000), "A - 1 < 0.1126*zeta")
    check(Fraction(500) / m_min_lb < Fraction(1, 10**12) * z_max, "Stirling/pole log m / m << zeta")
    check(Fraction(80) * z_max / 8192 < Fraction(1, 10**9), "2/(mb) << zeta")

    # Sub-regime (i): x in [0, P(0.05*zeta)]
    check(iv_cos(T_CONST * IV(Fraction(5, 100) * z_max)).lo > Fraction(9999, 10000), "cos(T*0.05*zeta) > 0.9999")
    check(((P_CONST + IV(Fraction(7 * 5, 100) * z_max)) * T_CONST / IV(Fraction(9999, 10000))
           * IV(Fraction(5, 100))).hi < Fraction(51, 1000),
          "B(P(0.05*zeta)) < 0.051*zeta")

    # Sub-regime (ii): s in [0.05*zeta, 0.05]
    check(Fraction(563, 10000) + Fraction(18, 100) < Fraction(24, 100) < Fraction(25, 100), "sub-regime ii shift")
    check(Fraction(102, 100) / (8192 * Fraction(5, 100) * Fraction(18, 100) ** 2) < Fraction(1, 2), "sub-regime ii Chebyshev")
    check(Fraction(142, 10000) + Fraction(5, 100) * Fraction(49, 100) < Fraction(4, 100), "sub-regime ii loss < 0.04*zeta")

    # Sub-regime (iii): s in [0.05, 0.20]
    check(Fraction(563, 10000) + Fraction(8, 100) < Fraction(14, 100) < Fraction(15, 100), "sub-regime iii shift")
    check(Fraction(102, 100) / (8192 * Fraction(5, 100) * Fraction(8, 100) ** 2) < Fraction(1, 2), "sub-regime iii Chebyshev")
    check(Fraction(142, 10000) + Fraction(20, 100) * Fraction(29, 100) < Fraction(8, 100), "sub-regime iii loss < 0.08*zeta")

    # Sub-regime (iv): s in [0.20, 0.50]
    check(Fraction(563, 10000) + Fraction(45, 1000) < Fraction(105, 1000) < Fraction(11, 100), "sub-regime iv shift")
    check(Fraction(102, 100) / (8192 * Fraction(20, 100) * Fraction(45, 1000) ** 2) < Fraction(1, 2), "sub-regime iv Chebyshev")
    check(Fraction(142, 10000) + Fraction(50, 100) * Fraction(215, 1000) < Fraction(13, 100), "sub-regime iv loss < 0.13*zeta")

    # Sub-regime (v): s in [0.50, 1], x <= p*e^{-0.05*zeta}
    check(Fraction(102, 100) / (8192 * Fraction(50, 100) * Fraction(35, 1000) ** 2) < Fraction(1, 2), "sub-regime v Chebyshev")
    check(Fraction(142, 10000) + Fraction(45, 1000) + Fraction(563, 10000) + Fraction(35, 1000) < Fraction(16, 100),
          "sub-regime v loss < 0.16*zeta")

    # Sub-regime (vi): tail x in (p*e^{-0.05*zeta}, 3]
    #   H(1-b) - H(2+b) <= (2*log 2 - 1) + 3*b (since |H'(t)| <= 1/t^2)
    check(3 * (z_max / 40) < Fraction(1, 10**6), "3*b < 1e-6 for H(1-b)-H(2+b)")
    J_slope_hi = (IV(Fraction(1126, 10000)) / IV(2) * (IV(2) * LOG2 - IV(1) + IV(Fraction(1, 10**6)))
                  + IV((z_max ** 2) / 1024)).hi
    check(J_slope_hi < Fraction(22, 1000), "sharp J_*(zeta) <= 0.022*zeta")
    # Exact O(b) cancellation in H_0 tail:
    #   h*log h + 2*(C_A(h) - C_A(1)) - b*(1 + log p) >= -b*(b + c) = O(zeta^2).
    tail_b_loss = (IV(Fraction(1, 40)) * iv_log(IV(3) / P_CONST)).hi
    check(Fraction(10, 100) + tail_b_loss + Fraction(1, 1000) < Fraction(16, 100), "sub-regime vi loss < 0.16*zeta")
    DE_COEFF = Fraction(16, 100)
    print(f"[PASS] 3B. Universal lower bound F_m(x) >= exp(-m*(B(x) + 0.16*zeta)) & J_*(zeta) <= {fmt_ceil_dec(J_slope_hi, 5)}*zeta certified (n >= 10^28)!")

    # 3C. Certify exact effective thresholds n_0 for Track I (10^31 / 10^32) and Track II (10^33):
    def cert_n0(label: str, n0: int, track_key: str, need_Sn: bool, has_H: bool):
        r = results[track_key]
        m0 = Fraction(n0, 2)
        eps, tau = r["eps"], r["tau"]
        v = Fraction(8192) / m0
        g = 10**15
        lo_i, hi_i = 0, g
        while hi_i - lo_i > 1:
            mid = (lo_i + hi_i) // 2
            if Fraction(mid, g) ** 3 < v:
                lo_i = mid
            else:
                hi_i = mid
        z_hi = Fraction(hi_i, g)
        check(z_hi ** 3 >= v and z_hi <= z_max, f"{label}: zeta cube-root enclosure")
        logm_hi = iv_log(IV(m0)).hi
        de = DE_COEFF * z_hi
        lam_e = Fraction(1, 1000) * eps * eps

        # (1) Prefactor absorption with scaled contour shift delta_s = 1 / (2e12 * m):
        check(100 + 20 * logm_hi < m0 * lam_e, f"{label}: prefactor absorption")

        # (2) Saddle lower bound K(x) >= e^{m A_x}/m:
        v_dy = Fraction(33, 1000) / m0
        lo_i, hi_i = 0, g
        while hi_i - lo_i > 1:
            mid = (lo_i + hi_i) // 2
            if Fraction(mid, g) ** 3 <= v_dy:
                lo_i = mid
            else:
                hi_i = mid
        dy_lo = Fraction(lo_i, g)
        check(dy_lo ** 3 <= v_dy and dy_lo > 0, f"{label}: dy_lo enclosure")
        check(2 * dy_lo + Fraction(11, 10) < Fraction(12, 10), f"{label}: saddle phase < 1.2")
        drop_dy = min(r["c2_min"] * dy_lo * dy_lo / 2, r["drop_large"])
        check(m0 * drop_dy > 12 + logm_hi, f"{label}: saddle tail drop")
        check(m0 > 22000 ** 2, f"{label}: 1/(22000*sqrt(m)) > 1/m")

        # (3) Arc absorption with d_e (tightened to 0.615 * eps^2):
        check(r["arc_rem"] - de - lam_e > Fraction(615, 1000) * eps * eps, f"{label}: effective arc with d_e > 0.615*eps^2")

        # (4) High-energy absorption with d_e:
        E_hi = (IV(Fraction(15, 10)) * IV(r["x_gap"]) * iv_sqrt(IV(r["x_gap"]))).hi
        check(abs(r["psi_right"]) * eps - E_hi - de - lam_e > Fraction(1, 10) * eps, f"{label}: effective high-energy")

        # (5) Sublattice B_H absorption with d_e (Track II only):
        if has_H:
            check(abs(r["psi_sub"]) * eps - de - 2 * lam_e > Fraction(2, 100) * eps, f"{label}: effective sublattice B_H")

        # Explicit check of the effective exponent absorption chain:
        #   left (0.615) -> K-total (0.613) -> low-energy (0.611) -> Cauchy residue (-0.5005, -lam_e => 0.109)
        #   -> upper tail (-0.084, -lam_e => 0.023) -> M <= e^{-0.020 m eps^2} N
        #   -> Gaussian outside (0.018) -> back-to-F (0.014 / 0.012)
        check(Fraction(611, 1000) - Fraction(5005, 10000) - Fraction(1, 1000) > Fraction(109, 1000),
              f"{label}: Cauchy residue chain")
        check(Fraction(109, 1000) - Fraction(84, 1000) - Fraction(2, 1000) >= Fraction(23, 1000),
              f"{label}: bootstrap chain")
        check(Fraction(18, 1000) * eps * eps - 2 * lam_e > Fraction(15, 1000) * eps * eps,
              f"{label}: Gaussian-to-F chain")

        # (6) Adaptive shift a = m^{-1/3} in shift-modulation & back-to-F:
        check((Fraction(20) / lam_e) ** 6 < m0 ** 5, f"{label}: adaptive shift a=m^(-1/3) energy perturbation")
        check((Fraction(6, 10) ** 6) * n0 > 10**24, f"{label}: b*sqrt(n) > 10^4 => omega_n < e^(-10000)")
        check(Fraction(12, 1000) * m0 * eps * eps > logm_hi + 10, f"{label}: exp(-0.012 m eps^2) << sin(pi a^2)")

        # (7) Radius S_n / (sqrt(n)/pi) <= exp(J_*(zeta) + 4/(nb) + 1/sqrt(n)) + a/(sqrt(n)/pi):
        eff_r_err = Fraction(22, 1000) * z_hi + Fraction(20, 2048) * (z_hi ** 2) + Fraction(1, 10**13)
        check(eff_r_err < Fraction(1, 1000), f"{label}: radius err tiny")
        S_ratio_hi = iv_exp(IV(eff_r_err)).hi + Fraction(1, 10**14)
        q_iv = P_CONST - IV(tau)
        transf_eff_hi = (iv_sqrt(q_iv / P_CONST) * IV(S_ratio_hi) / (PI * PI)).hi
        transf_save_lo = (IV(1) / (PI * PI) - IV(transf_eff_hi)).lo
        if need_Sn:
            check(transf_save_lo > 0, f"{label}: positive effective transference saving")
        exp_save = -11 if transf_save_lo >= Fraction(1, 10**11) else -12
        exp_z = -9 if z_hi >= Fraction(1, 10**9) else -10
        exp_de = -10 if de >= Fraction(1, 10**10) else -11
        exp_se = -11 if eff_r_err >= Fraction(1, 10**11) else -12
        print(f"[PASS] 3C. {label} certified for ALL n >= 10^{len(str(n0))-1}: "
              f"zeta<={fmt_ceil_sci(z_hi, exp_z, 2)}, de<={fmt_ceil_sci(de, exp_de, 2)}, "
              f"S_err<={fmt_ceil_sci(eff_r_err, exp_se, 2)}, "
              f"transf_eff_save>={fmt_floor_sci(transf_save_lo, exp_save, 3)}")
        return z_hi, de, transf_save_lo

    t1_nosn = cert_n0("Track I  (q(D)/Hermite/Kissing/G_n/Smoothing)", 10**31, "Track I  (H={0} / Shifted f_t)", False, False)
    t1_sn   = cert_n0("Track I  (Covering/Kronecker/Shifted Count)  ", 10**32, "Track I  (H={0} / Shifted f_t)", True,  False)
    t2_all  = cert_n0("Track II (All Complementary Pairs/Minkowski) ", 10**33, "Track II (General rank<=n/2 H)", True,  True)
    return t1_nosn, t1_sn, t2_all


# =============================================================================
# 5. Suite 4: Exact Outward-Rounded Certification of All Flagship Constants
# =============================================================================

def verify_suite_4(results: dict, t1_nosn, t1_sn, t2_all):
    print("\n" + "=" * 78)
    print("SUITE 4: Exact Outward-Rounded Certification of All Flagship Constants")
    print("=" * 78)

    r1 = results["Track I  (H={0} / Shifted f_t)"]
    r2 = results["Track II (General rank<=n/2 H)"]
    tau1, eps1 = r1["tau"], r1["eps"]
    tau2, eps2 = r2["tau"], r2["eps"]
    q1 = P_CONST - IV(tau1)
    q2 = P_CONST - IV(tau2)

    # 4A. Normalized lattice gap q(D) and Hermite / Rankin constant (ALL n >= 10^31):
    hermite_save = (IV(tau1) / (IV(2) * PI)).lo
    check(tau1 == Fraction(156, 10**12), "tau_1 = 1.560e-10")
    check(hermite_save >= Fraction(2482, 10**14), "Hermite / Rankin saving >= 2.482e-11")

    # 4B. All-radii lattice point count G_n & Lattice kissing number tau_lat(n)^{1/n} (ALL n >= 10^31):
    kiss_rel_save = (IV(1) - iv_sqrt(IV(1) - T_CONST * IV(tau1))).lo
    check(kiss_rel_save >= Fraction(1225, 10**13), "Kissing / G_n relative saving >= 1.225e-10")
    check(iv_sqrt(E_CONST * q1).lo > Fraction(131, 100), "sqrt(e*q1) > 1.31 for N_D(r) = 1 + N_D^{!=0}(r)")

    # 4C. Shifted all-radii lattice point count N_{D+c}(t)^{1/n}/t (limsup AND ALL n >= 10^32):
    E_q1_hi = (IV(Fraction(15, 10)) * IV(tau1) * iv_sqrt(IV(tau1))).hi
    shift_asym_rel = (IV(1) - iv_sqrt(IV(1) - T_CONST * IV(tau1)) * iv_exp(IV(E_q1_hi / 2))).lo
    shift_eff_rel = (IV(1) - iv_sqrt(IV(1) - T_CONST * IV(tau1))
                     * iv_exp(IV((E_q1_hi + t1_sn[1]) / 2 + Fraction(1, 10**31)))).lo
    check(shift_asym_rel >= Fraction(1225, 10**13), "Shifted count asymptotic saving >= 1.225e-10")
    check(shift_eff_rel >= Fraction(7874, 10**14), "Shifted count effective (n>=10^32) saving >= 7.874e-11")

    # 4D. Gaussian smoothing (fixed/subexp AND ALL exponential regimes delta = e^{-gamma*n}, ALL n >= 10^31):
    check(Fraction(75, 10000) * eps1 * eps1 > Fraction(2, 10**21), "smoothing delta >= e^{-2e-21 n}")
    smooth_save = (IV(1) / PI - iv_sqrt(q1 / (IV(2) * PI))).lo
    check(smooth_save >= Fraction(3900, 10**14), "Smoothing saving >= 3.900e-11")
    L_old_2n = iv_sqrt((KAPPA + LOG2) / PI)
    kappa_strict = (IV(1) + iv_log(q1)) / IV(2)
    L_new_2n = iv_sqrt((kappa_strict + LOG2) / PI)
    smooth_2n_save = (L_old_2n - L_new_2n).lo
    check(smooth_2n_save >= Fraction(3514, 10**14), "Smoothing saving at delta=2^{-n} >= 3.514e-11")

    # 4E. Covering & Inhomogeneous Kronecker-Banaszczyk (limsup AND ALL n >= 10^32):
    inhom_asym_save = (IV(1) / (PI * PI) - iv_sqrt(P_CONST * q1) / (IV(2) * PI)).lo
    inhom_eff_save = t1_sn[2]
    check(inhom_asym_save >= Fraction(1241, 10**14), "Covering/Kronecker asym saving >= 1.241e-11")
    check(inhom_eff_save >= Fraction(1118, 10**14), "Covering/Kronecker eff (n>=10^32) saving >= 1.118e-11")
    check(t1_nosn[2] >= Fraction(9775, 10**15), "Covering eff (n>=10^31) saving >= 9.775e-12")

    # 4F. All Complementary Pairs & Minkowski Second Theorem Dual Product (limsup AND ALL n >= 10^33):
    full_asym_save = (IV(1) / (PI * PI) - iv_sqrt(P_CONST * q2) / (IV(2) * PI)).lo
    full_eff_save = t2_all[2]
    check(full_asym_save >= Fraction(6207, 10**15), "All-pairs/Minkowski asym saving >= 6.207e-12")
    check(full_eff_save >= Fraction(5629, 10**15), "All-pairs/Minkowski eff (n>=10^33) saving >= 5.629e-12")

    # 4G. Rankin k-dimensional invariant gamma_{n,k}^{1/k} / n (ALL fixed k >= 1, n >= 10^31 + k - 1):
    check(hermite_save >= Fraction(2482, 10**14), "Rankin fixed-k saving >= 2.482e-11")

    # 4H. Near-Euclidean Banach-Mazur stability window & l_p ball window:
    bm_all = (IV(1) / (IV(1) - PI * PI * IV(full_eff_save))).lo - 1
    bm_cov = (IV(1) / (IV(1) - PI * PI * IV(inhom_eff_save))).lo - 1
    check(bm_all >= Fraction(555, 10**13), "Banach-Mazur all-pairs window >= 1 + 5.55e-11")
    check(bm_cov >= Fraction(110, 10**12), "Banach-Mazur covering window >= 1 + 1.10e-10")
    # For l_p balls with |p-2| <= 2.2e-10 / log(n) (n >= 10^33, log(n) > 75):
    #   p >= 2 - 2.2e-10 / 75 > 1.99999999999, so |1/p - 1/2| * log(n) = |p-2|*log(n)/(2*p) <= 2.2e-10 / (2 * 1.999)
    check(iv_log(IV(10**33)).lo > 75, "log(10^33) > 75")
    lp_exp_hi = Fraction(22, 10**11) / (2 * Fraction(1999, 1000))
    check(iv_exp(IV(lp_exp_hi)).hi <= 1 + Fraction(555, 10**13), "l_p ball window |p-2| <= 2.2e-10/log(n)")

    print(f"[PASS] 4A. q(D) <= 2/pi - {fmt_floor_sci(tau1, -10, 3)};  gamma_n/n <= 1/pi^2 - {fmt_floor_sci(hermite_save, -11, 3)} (n >= 10^31)")
    print(f"[PASS] 4B. tau_lat(n)^(1/n) <= G_n <= sqrt(2e/pi)*(1 - {fmt_floor_sci(kiss_rel_save, -10, 3)}) (n >= 10^31)")
    print(f"[PASS] 4C. Shifted N_{{D+c}}(t)^(1/n)/t <= sqrt(2e/pi)*(1 - {fmt_floor_sci(shift_asym_rel, -10, 3)} asym / {fmt_floor_sci(shift_eff_rel, -11, 3)} for n>=10^32)")
    print(f"[PASS] 4D. Smoothing <= 1/pi - {fmt_floor_sci(smooth_save, -11, 3)} (fixed/subexp); at 2^-n saving >= {fmt_floor_sci(smooth_2n_save, -11, 3)} (n >= 10^31)")
    print(f"[PASS] 4E. Covering & Inhom. Kronecker <= 1/pi^2 - {fmt_floor_sci(inhom_asym_save, -11, 3)} asym / {fmt_floor_sci(inhom_eff_save, -11, 3)} (n >= 10^32)")
    print(f"[PASS] 4F. All Complementary Pairs & Minkowski <= 1/pi^2 - {fmt_floor_sci(full_asym_save, -12, 3)} asym / {fmt_floor_sci(full_eff_save, -12, 3)} (n >= 10^33)")
    print(f"[PASS] 4G. Rankin gamma_{{n,k}}^(1/k)/n <= 1/pi^2 - {fmt_floor_sci(hermite_save, -11, 3)} (all fixed k >= 1, n >= 10^31 + k - 1)")
    print(f"[PASS] 4H. Near-Euclidean d_BM(K, B_2^n) window: +{fmt_floor_sci(bm_all, -11, 2)} (all-pairs) / +{fmt_floor_sci(bm_cov, -10, 2)} (covering)")


# =============================================================================
# 6. Suite 5: Zero-Gap Finite-Rank Endpoint Bounds (ALL n >= 16384),
#             128 Rational Mellin Boxes, Ranks 1..499, and Explicit Mellin Table
# =============================================================================

def j_enclosure(z: Fraction, N: int = 36) -> IV:
    """Euler-accelerated exact rational enclosure of J_*(z)."""
    b, c, r = z / 40, (z ** 3) / 512, z / 16
    u, v = 1 + b + c + r, 2 + 3 * b + c + r
    entries = [iv_log(IV((v + i) / (u + i))) for i in range(N)]
    lo_s, hi_s = Fraction(0), Fraction(0)
    for j in range(N):
        for i in range(j + 1):
            coef = Fraction(((-1) ** i) * comb(j, i), 2 ** (j + 1))
            if coef >= 0:
                lo_s += coef * entries[i].lo
                hi_s += coef * entries[i].hi
            else:
                lo_s += coef * entries[i].hi
                hi_s += coef * entries[i].lo
    hi_s += entries[0].hi / (2 ** N)
    l0 = iv_log(IV(1 + b + c))
    logT = iv_log(T_CONST)
    return IV((l0.lo - hi_s + logT.lo) / 2, (l0.hi - lo_s + logT.hi) / 2).tighten()


def verify_suite_5():
    print("\n" + "=" * 78)
    print("SUITE 5: Zero-Gap Finite-Rank Bounds, 128 Mellin Boxes, & All-Rank Table")
    print("=" * 78)

    # 5A. Uniform Jacobi Rayleigh bound on G_n for ALL n >= n_min:
    #     Bottom-right L x L principal submatrix (indices K-L, ..., K-1) of M_K.
    rho = Fraction(605, 10000)
    ent_rho = (IV(1 + rho) * iv_log(IV(1 + rho)) - IV(rho) * iv_log(IV(rho))).tighten()

    def cert_G_unif(n_min: int, L_lo: int, n23_hi: Fraction) -> IV:
        check(L_lo ** 3 <= n_min and (n23_hi ** 3) * (n_min ** 2) >= 1, f"cube-root grid at {n_min}")
        rho_lo = rho - Fraction(1, n_min)
        mu_lo = rho_lo - n23_hi
        b_lo = iv_sqrt(IV(mu_lo) * IV(mu_lo + 1 - Fraction(2, n_min))) / IV(2 * mu_lo + 1)
        s_lo = IV(2) * b_lo * iv_cos(PI / IV(L_lo + 1))
        b_hi = iv_sqrt(IV(rho * (rho + 1))) / IV(2 * rho + 1 - Fraction(3, n_min))
        s_hi = IV(2) * b_hi
        check(s_hi.hi < Fraction(1, 2), f"s_hi < 1/2 at {n_min}")
        pref = iv_log(IV(8 * n_min) / (IV(1) - s_hi)) / IV(n_min)
        return (iv_exp(ent_rho + pref) * iv_sqrt(IV(2) * (IV(1) - s_lo))).tighten()

    G_16384 = cert_G_unif(16384, 25, Fraction(156, 100000))
    G_65536 = cert_G_unif(65536, 40, Fraction(62, 100000))
    G_1e6   = cert_G_unif(10**6, 100, Fraction(1, 10000))
    check(G_16384.hi <= Fraction(1331491, 10**6) and G_16384.hi < Fraction(13315, 10**4), "G_n <= 1.331491 < 1.3315 (n>=16384)")
    check(G_65536.hi <= Fraction(1324657, 10**6), "G_n <= 1.324657 (n>=65536)")
    check(G_1e6.hi   <= Fraction(1321041, 10**6), "G_n <= 1.321041 (n>=10^6)")
    print(f"[PASS] 5A. Uniform Jacobi Rayleigh G_n: n>=16384 <= {fmt_ceil_dec(G_16384.hi, 6)}, "
          f"n>=65536 <= {fmt_ceil_dec(G_65536.hi, 6)}, n>=10^6 <= {fmt_ceil_dec(G_1e6.hi, 6)}")

    # 5B. Single-degree harmonic bump for T_n^{end} (covering & spanning) for EVERY n >= n0:
    def cert_single_degree(n0: int, xk_c: Fraction, xb_c: Fraction, r_c: Fraction, g_c: Fraction, nw_c: int = 5):
        xk = IV(xk_c - Fraction(1, n0), xk_c)
        xb = IV(xb_c - Fraction(1, n0), xb_c)
        xa = IV(Fraction(1, 2)) - IV(2) * xb
        inv_n = IV(0, Fraction(1, n0))
        r_iv = IV(r_c)
        g_iv = IV(g_c)
        check(xa.lo > Fraction(2, 100), f"alpha0/n > 0.02 at {n0}")
        # M1^2 / M2 <= (1/40) * (xa + 6/n)^7 / (1/2 - xb)^8
        M12_M2_hi = (IV(Fraction(1, 40)) * ((xa + IV(6) * inv_n) ** 7) / ((IV(Fraction(1, 2)) - xb) ** 8)).hi
        # d_k(n) >= (1/(4*sqrt(n))) * exp(n * ent(k/n)):
        #   k(k-1)/((n+k-1)(n+k-2)) < (k/n)^2 <= xk_c^2 < 0.01,
        #   and Robbins Stirling gives 0.99*exp(-1/(12*n0) - 1/(12*k_lo)) / sqrt(2*pi*xk_c*(1+xk_c)) > 1/4.
        k_lo = int(xk_c * n0) - 1
        check(k_lo >= 100 and xk_c * xk_c < Fraction(1, 100), f"d_k ratio >= 0.99 at {n0}")
        stirling_pref = (IV(Fraction(99, 100)) * iv_exp(IV(-Fraction(1, 12 * n0) - Fraction(1, 12 * k_lo)))
                         / iv_sqrt(IV(2) * PI * IV(xk_c * (1 + xk_c)))).lo
        check(stirling_pref > Fraction(1, 4), f"d_k(n) Stirling prefactor > 1/4 at {n0}")
        ent_k_lo = (IV(1 + xk.lo) * iv_log(IV(1 + xk.lo)) - IV(xk.lo) * iv_log(IV(xk.lo))).lo
        log_gr_hi = iv_log(g_iv * r_iv).hi
        alpha_u = log_gr_hi - ent_k_lo
        check(alpha_u < Fraction(-10, 10000), f"exponential decay rate alpha < -0.001 at {n0}")
        # Exact monotonicity of C*sqrt(n)*exp(alpha*n) and C*n^{3/2}*exp(alpha*n) on [n0, inf):
        #   (d/dn)[n^{3/2} e^{alpha*n}] = n^{1/2}(3/2 + alpha*n) e^{alpha*n} < 0 iff -alpha*n > 3/2!
        check(-alpha_u * n0 > Fraction(3, 2), f"C*n^(3/2)*exp(alpha*n) strictly decreasing for n >= {n0}")
        C_hi = Fraction(20, nw_c) * M12_M2_hi
        U_max = (IV(C_hi) * iv_sqrt(IV(n0)) * iv_exp(IV(alpha_u) * IV(n0))).hi
        nU_max = n0 * U_max
        check(U_max < Fraction(1, 10**6) and nU_max < Fraction(1, 10**2), "U_max tiny")
        # Exact Beta(alpha0, 7) moments:
        ell_n2 = xk * (IV(1) + xk - IV(2) * inv_n)
        A_n2 = IV(2) * ell_n2 + IV(2) * xb * (IV(1) - IV(2) * xb - IV(2) * inv_n)
        B_n = IV(12) * xa
        C_0 = IV(-24)
        m_vm1 = (xa + IV(6) * inv_n) / (xa - inv_n)
        m_vm2 = (xa + IV(6) * inv_n) * (xa + IV(5) * inv_n) / ((xa - inv_n) * (xa - IV(2) * inv_n))
        m_1mv_m1 = (xa + IV(6) * inv_n) / IV(6)
        m_1mv_m2 = (xa + IV(6) * inv_n) * (xa + IV(5) * inv_n) / IV(30)
        m_v_1mv_m2 = xa * (xa + IV(6) * inv_n) / IV(30)
        m_vm1_1mv_m1 = (xa + IV(6) * inv_n) * (xa + IV(5) * inv_n) / (IV(6) * (xa - inv_n))
        m_v_1mv_m3 = xa * (xa + IV(6) * inv_n) * (xa + IV(5) * inv_n) / IV(120)
        m_v2_1mv_m4 = xa * (xa + inv_n) * (xa + IV(6) * inv_n) * (xa + IV(5) * inv_n) / IV(360)
        E_n2 = (A_n2 * m_vm1 + B_n * m_1mv_m1 + C_0 * m_v_1mv_m2).tighten()
        EW2_n4 = (
            (A_n2 * A_n2) * m_vm2
            + (B_n * B_n) * m_1mv_m2
            + (C_0 * C_0) * m_v2_1mv_m4
            + IV(2) * A_n2 * B_n * m_vm1_1mv_m1
            + IV(2) * A_n2 * C_0 * m_1mv_m2
            + IV(2) * B_n * C_0 * m_v_1mv_m3
        ).tighten()
        Q4_n4 = (EW2_n4 + IV(4) * (ell_n2 * ell_n2) * IV(0, Fraction(1, n0 - 1)) * m_vm2).tighten()
        check(nw_c == 5, "nw_c = 5 => Z = 2n, L0 < 3n^2, J1 < 3n^2, J2 < 5n^2")
        r0_lo = (r_iv * (IV(1) - IV(nw_c) * inv_n)).lo
        cov_hi = (E_n2.hi / (r0_lo * r0_lo) + 3 * U_max) / (1 - U_max)
        span_num = Q4_n4.hi / ((r_iv.lo ** 2) * (r0_lo ** 2)) + 15 * nU_max
        span_den = E_n2.lo / (r_iv.hi ** 2) - 3 * nU_max
        check(span_den > 0, "spanning denominator > 0")
        span_hi = span_num / span_den
        T_hi = (iv_sqrt(IV(max(cov_hi, span_hi))) / (IV(2) * PI)).hi
        return T_hi, alpha_u, U_max

    T_base, _, U_b = cert_single_degree(16384, Fraction(43, 1000), Fraction(216, 1000), Fraction(896, 1000), Fraction(13315, 10000))
    T_sharp, _, U_s = cert_single_degree(16384, Fraction(45, 1000), Fraction(210, 1000), Fraction(903, 1000), Fraction(13315, 10000))
    T_65k, _, _ = cert_single_degree(65536, Fraction(43, 1000), Fraction(219, 1000), Fraction(902, 1000), Fraction(13247, 10000))
    T_1e6, _, _ = cert_single_degree(10**6, Fraction(45, 1000), Fraction(223, 1000), Fraction(910, 1000), Fraction(13211, 10000))
    check(T_base <= Fraction(1047154, 10**7) and T_base < Fraction(104716, 10**6), "Baseline T_end <= 0.1047154")
    check(T_sharp <= Fraction(1044921, 10**7) and T_sharp < Fraction(1045, 10**4), "Tuned T_end <= 0.1044921 < 0.1045")
    check(T_65k <= Fraction(1032377, 10**7), "T_end <= 0.1032377 for n >= 65536")
    check(T_1e6 <= Fraction(1026946, 10**7), "T_end <= 0.1026946 for n >= 10^6")
    gauss_cov = (IV(1) / (PI * iv_sqrt(IV(2) * PI))).lo
    check(1 - T_sharp / gauss_cov > Fraction(177, 1000), "T_end beats Gaussian covering 1/(pi*sqrt(2*pi)) by > 17.7%")
    print("[PASS] 5B. Zero-gap uniform endpoint T_n^end (covering & spanning):")
    print(f"           ALL n >= 16384 (baseline): T_n^end <= {fmt_ceil_dec(T_base, 7)} < 0.104716 (U <= {fmt_ceil_sci(U_b, -21, 2)})")
    print(f"           ALL n >= 16384 (tuned):    T_n^end <= {fmt_ceil_dec(T_sharp, 7)} < 0.10450  (U <= {fmt_ceil_sci(U_s, -10, 2)})")
    print(f"           ALL n >= 65536:            T_n^end <= {fmt_ceil_dec(T_65k, 7)} < 0.10324")
    print(f"           ALL n >= 10^6:             T_n^end <= {fmt_ceil_dec(T_1e6, 7)} < 0.10270")

    # 5C. Self-contained re-certification of Case 1 and all 128 rational Mellin boxes:
    p_lo = Fraction(314159, 100000)
    z0 = Fraction(16, 5)
    check(16384 / (z0 ** 3) == 500 and 512 / (z0 ** 2) == 50, "lowest Mellin dimension n=500")
    check((1 + Fraction(9, 80) * z0 + (z0 ** 3) / 512) / 3 < Fraction(48, 100), "Case 1 t < 0.48")
    check(1 + Fraction(2, 15) + 2 * (Fraction(48, 100) ** 2) < Fraction(16, 10), "Case 1 C3 <= 1.6/t^2")
    d2_c1 = (Fraction(16, 10) * 8 / 6) ** 2 / (2 * p_lo * 15 * ((2 - Fraction(3, 15)) ** 3))
    e2_c1 = ((Fraction(16, 10) * 16 / (3 * p_lo)) ** 2 * (1 + Fraction(1, 15))
             / (15 * ((2 - Fraction(2, 15)) ** 2) * ((2 - Fraction(4, 15)) ** 2)))
    check(d2_c1 < Fraction(92, 1000) ** 2 and e2_c1 < Fraction(225, 1000) ** 2, "Case 1 errors < 0.092, 0.225")
    check((1 - 2 * Fraction(64, 1000)) / 3 > Fraction(1, 4), "Case 2 x >= 1/4")

    B0 = Fraction(9, 80)
    box_count = 0
    for row in (0, 1):
        dmax = emax = Fraction(0)
        for j in range(16):
            l, u = Fraction(j, 5), Fraction(j + 1, 5)
            cl, cu = (l ** 3) / 512, (u ** 3) / 512
            for k in range(4):
                if row == 0:
                    a, b = Fraction(1, 4) + Fraction(3 * k, 16), Fraction(1, 4) + Fraction(3 * (k + 1), 16)
                    t = max(Fraction(1, 3), a + cl)
                    q = 2 + B0 * l + cl - b
                    a0 = 1 + B0 * l + cl + a
                    jr = B0 + (1 - b) / u
                    w = (1 + B0 * u + b) / 2 + cu
                    v = (1 - a) / (1 - a + B0 * l)
                else:
                    a, b = Fraction(k, 160), Fraction(k + 1, 160)
                    t = 1 + a * l + cl
                    q = 1 + (B0 - b) * l + cl
                    a0 = 2 + (B0 + a) * l + cl
                    jr = B0 - 2 * b
                    w = 1 + B0 * u / 2 + cu
                    v = b / jr
                R = 8192 * jr / (u * u)
                C = (1 + 2 * (u ** 3) / (8192 * t)) / (t * t) + 1 / (a0 * a0) + 1 / (q * q)
                G = (1 + v) / (t * q) + 1 / (R * t * t)
                check(min(t, q, a0, jr, w) > 0 and R >= 50, f"Mellin box {row},{j},{k} denom")
                d2 = (C * (w ** 3) / 6) ** 2 / (2 * p_lo * 8192 * (jr ** 3) * ((1 - 3 / R) ** 3))
                e2 = ((C * (w ** 4) / (3 * p_lo)) ** 2 * G
                      / (8192 * (jr ** 3) * ((1 - 2 / R) ** 2) * ((1 - 4 / R) ** 2)))
                dmax, emax = max(dmax, d2), max(emax, e2)
                check(d2 < Fraction(16, 100) ** 2 and e2 < Fraction(32, 100) ** 2, f"Mellin box {row},{j},{k}")
                box_count += 1
        dc, ec = [(Fraction(82, 1000), Fraction(177, 1000)), (Fraction(156, 1000), Fraction(315, 1000))][row]
        check(dmax < dc ** 2 and emax < ec ** 2, f"Mellin row {row} printed maxima")
    check(((iv_sqrt(IV(2)) - IV(1)) ** 2).lo > (IV(2) * PI * IV(Fraction(16, 100) ** 2)).hi, "normal half-line I(2) > 0.16")
    print(f"[PASS] 5C. All {box_count} exact rational Mellin boxes + Case 1 certified!")

    # 5D. Explicit all-rank bound T_n^{full} <= pi^{-2} + (1 - pi^{-2})*n^{-1/3} (ranks 1..499, chord, table):
    check(Fraction(58, 17) / iv_exp(IV(4)).lo < Fraction(63, 1000), "Mellin all-pairs tail omega < 0.063")
    check(Fraction(58, 17) / iv_exp(IV(Fraction(12, 5))).lo < Fraction(31, 100), "Mellin covering tail omega < 0.31")
    sn36 = iv_sin(PI / IV(36)).lo
    check(sn36 / (1 + 3 * sn36) > Fraction(63, 1000) and iv_sin(PI / IV(16)).lo > Fraction(1, 6), "shift-mod phase signs")
    check((IV(1) / IV(Fraction(1144, 1000)) + IV(1) / (IV(2) * IV(Fraction(1344, 1000)))
           - IV(3) * (IV(1) - LOG2)).lo > 0, "monotonicity of J_*")
    check(Fraction(1, 100) + Fraction(1325, 10000) * (Fraction(100, 92) - Fraction(100, 208)) / 2 < Fraction(52, 1000),
          "coarse J_* <= 0.052*zeta")
    check((IV(Fraction(52, 1000)) + IV(Fraction(20, 2048)) * IV(z0)
           + PI * iv_sqrt(IV(z0)) / IV(768)).hi < Fraction(95, 1000), "coarse Mellin exponent")
    check(((iv_exp(IV(Fraction(19, 100)) * IV(z0)) - IV(1)) * IV(26)).hi
          < (IV(z0) * (PI * PI - IV(1))).lo and 26 ** 3 > 16384, "large-rank chord n >= 500")
    j1 = j_enclosure(Fraction(1))
    check(j1.lo > Fraction(2218, 10**5) and j1.hi < Fraction(2219, 10**5), "0.02218 < J_*(1) < 0.02219")
    check(((iv_exp(IV(Fraction(2219, 10**5) + Fraction(20, 2048))) / PI + IV(Fraction(1, 768))) ** 2).hi
          < Fraction(109, 1000), "uniform T_n^full < 0.109 for n >= 16384")

    # Ranks 2..499 exact certification for T_n^{full} <= pi^{-2} + (1 - pi^{-2})*n^{-1/3}:
    log9_hi = iv_log(IV(9)).hi
    v0_hi = (IV(2) / iv_sqrt(IV(3))).hi
    inv_sqrt_2pi_hi = (IV(1) / iv_sqrt(IV(2) * PI)).hi
    for n in range(2, 500):
        if n <= 12:
            val = (v0_hi ** (n - 1)) / n
        else:
            r_g = iv_sqrt(IV(log9_hi) / IV(n)).hi
            val = (iv_exp(IV(r_g)).hi * inv_sqrt_2pi_hi + Fraction(1, 4) / iv_sqrt(IV(n)).lo) ** 2
        check(((val - (IV(1) / (PI * PI)).lo) ** 3) * n < ((1 - (IV(1) / (PI * PI)).hi) ** 3), f"all-rank bound n={n}")

    # Certified 8-decimal Mellin table ceilings:
    table_targets = [
        (500,     Fraction(13930248, 10**8), Fraction(15675102, 10**8)),
        (1024,    Fraction(12526455, 10**8), Fraction(13544162, 10**8)),
        (4096,    Fraction(11247561, 10**8), Fraction(11648258, 10**8)),
        (16384,   Fraction(10716562, 10**8), Fraction(10886367, 10**8)),
        (65536,   Fraction(10461636, 10**8), Fraction(10536344, 10**8)),
        (10**6,   Fraction(10251611, 10**8), Fraction(10267456, 10**8)),
        (10**9,   Fraction(10143374, 10**8), Fraction(10143761, 10**8)),
        (10**15,  Fraction(10132231, 10**8), Fraction(10132231, 10**8)),
    ]
    for n, cov_cap, full_cap in table_targets:
        z = cbrt_up(Fraction(16384, n))
        j_hi = j_enclosure(z).hi
        cov_hi = ((iv_exp(IV(j_hi + Fraction(12, 2048) * z * z)) / PI) ** 2).hi
        full_hi = ((iv_exp(IV(j_hi + Fraction(20, 2048) * z * z)) / PI + IV(1) / (IV(6) * iv_sqrt(IV(n)))) ** 2).hi
        check(cov_hi <= cov_cap and full_hi <= full_cap, f"Mellin table enclosure at n={n}")
    print("[PASS] 5D. Ranks 1..499, large-rank chord, Euler J_*(1), and all 8 Mellin table rows certified!")


# =============================================================================
# 7. Suite 6: High-Precision Diagnostics (Shifted Partial Poisson, Tilt, C_A)
# =============================================================================

def verify_suite_6(dps: int):
    from mpmath import mp
    mp.dps = dps
    tol = mp.power(10, -min(40, dps // 2))
    print("\n" + "=" * 78)
    print(f"SUITE 6: High-Precision Diagnostic Cross-Checks ({dps} decimal digits)")
    print("=" * 78)

    def near(u, v, label):
        check(abs(u - v) < tol * (1 + abs(v)), f"mp diag: {label}")

    # 6A. Shifted partial Poisson identity on a skew 2D lattice with arbitrary shift t':
    a, b = mp.mpf("0.46"), mp.mpf("0.9977")
    s, lam = a / 2, 1 / (2 * a)
    c1, f1, g1 = mp.mpf("1.13"), mp.mpf("0.37"), mp.mpf("0.89")
    detL = c1 * g1
    tx, ty = mp.mpf("0.412345"), mp.mpf("0.678901")
    N1 = 18
    theta_t = mp.mpc(0)
    for i in range(-N1, N1 + 1):
        for j in range(-N1, N1 + 1):
            x = c1 * i + f1 * j + tx
            y = g1 * j + ty
            theta_t += mp.exp(-mp.pi * (a + 1j * b) * (x * x + y * y))
    lhs = (a ** 2) * (abs(theta_t) ** 2)
    rhs = mp.mpc(0)
    N2 = 16
    rad_w = 10
    for i in range(-N2, N2 + 1):
        for j in range(-N2, N2 + 1):
            vx, vy = c1 * i + f1 * j, g1 * j
            v2 = vx * vx + vy * vy
            if s * v2 > 50:
                continue
            p_center = int(round(float(c1 * b * vx)))
            for p_i in range(p_center - rad_w, p_center + rad_w + 1):
                wx = p_i / c1
                dx = wx - b * vx
                if lam * dx * dx > 50:
                    continue
                q_center = int(round(float(g1 * b * vy + f1 * p_i / c1)))
                for q_i in range(q_center - rad_w, q_center + rad_w + 1):
                    wy = (q_i - f1 * p_i / c1) / g1
                    dy = wy - b * vy
                    expo = s * v2 + lam * (dx * dx + dy * dy)
                    if expo > 50:
                        continue
                    phase = mp.expjpi(-2 * (wx * (tx + vx / 2) + wy * (ty + vy / 2)))
                    rhs += phase * mp.exp(-mp.pi * expo)
    rhs = (s / detL) * rhs
    near(lhs, rhs, "2D skew shifted partial Poisson identity")
    print(f"[PASS] 6A. Shifted partial Poisson identity verified on 2D skew lattice: residual = {mp.nstr(abs(lhs - rhs), 5)}")

    # 6B. Exact strip bounds |cot(+-pi/4 + iu)| = 1 & 8-band cotangent tilt checks:
    T = mp.pi / 2
    alpha = mp.mpf("3e-9")
    for y in [mp.mpf("0"), mp.mpf("0.37"), mp.mpf("2.15"), mp.mpf("7.4")]:
        near(abs(mp.cot(T * (mp.mpf("1.5") + 1j * y))), 1, f"|cot(3pi/4+iTy)|=1 at y={y}")
        near(abs(mp.cot(T * (mp.mpf("-0.5") + 1j * y))), 1, f"|cot(-pi/4+iTy)|=1 at y={y}")

    def Z(w):
        return mp.sinc(T * (1 - w)) / mp.sinc(T * w)

    def D(w):
        if w == 0:
            return mp.zero
        if w == 1:
            return mp.log(T)
        if mp.re(w) > mp.mpf("0.5"):
            return D(1 - w) + mp.log(Z(w))
        return mp.quad(lambda u: w * (1 / (1 - w * u) - 1 / mp.sinc(mp.pi * w * u)), [0, 1])

    mp_edges = [mp.mpf(e.numerator) / e.denominator for e in EDGES]
    mp_weights = [mp.mpf(w.numerator) / w.denominator for w in BAND_WEIGHTS]

    def J_multi(w):
        tot = mp.mpc(0)
        for r, wr in enumerate(mp_weights):
            a_r, b_r = mp_edges[r], mp_edges[r + 1]
            v = lambda t: mp.log(mp.sin(T * (w + alpha + 1j * t)))
            tot += wr * (v(b_r) - v(a_r) - v(-b_r) + v(-a_r)) / (2j * T)
        return tot

    j0 = J_multi(mp.zero)
    j0p = mp.diff(J_multi, mp.zero)
    for K_val, eps_str, tau_str, label in [
        (mp.mpf("1.5"), "6e-10", "1.56e-10", "Track I"),
        (mp.mpf("4.0"), "3e-10", "7.8e-11",  "Track II"),
    ]:
        M_s = (K_val + 1) / j0p
        psi = lambda w: -K_val * w + w * w / (1 + w) + M_s * (J_multi(w) - j0)
        near(mp.diff(psi, mp.zero), 1, f"{label} psi'(0)=1")
        e = mp.mpf(eps_str)
        q = 2 / mp.pi - mp.mpf(tau_str)
        test_ys = [mp.sqrt(e * mp.mpf(t)) for t in ("0", "0.05", "0.12", "1", "10")]
        test_ys += [mp.mpf(t) for t in ("0.05", "0.1", "0.8", "1.0", "1.5", "2.00", "2.035", "2.07", "2.115",
                                        "2.19", "2.29", "2.395", "2.51", "2.635", "2.75", "5.0")]
        worst = -mp.inf
        for y in test_ys:
            w = -e + 1j * y
            zz = Z(1 - w)
            x = zz.real * q
            save = (x - 1 - mp.log(x)) if x > 1 else mp.zero
            if mp.mpf("2.012") <= y <= mp.mpf("2.708"):
                active = [mp_weights[r] for r in range(len(mp_weights))
                          if mp_edges[r] - mp.mpf("0.008") <= y <= mp_edges[r + 1] + mp.mpf("0.008")]
                save = mp.mpf("1.04") * mp.mpf("7.8e-7") * max(active)
            cost = D(w).real + mp.log(abs(zz) / zz.real) + e * psi(w).real - save
            worst = max(worst, cost / (e * e))
            check(cost < -mp.mpf("0.615") * e * e, f"{label} sampled left cost at y={y}")
        print(f"[PASS] 6B. {label} 8-band tilt verified: M_*={mp.nstr(M_s.real, 10)}, worst sampled left cost/eps^2 = {mp.nstr(worst, 10)}")

    # 6C. Convexity identity for C_A and Mellin rate matching:
    def CA(A_v, s_v):
        return -mp.quad(lambda v: mp.exp(-(A_v + mp.mpf("0.5")) * v)
                        * 2 * mp.sinh((s_v - mp.mpf("0.5")) * v / 2) ** 2
                        / (v * v * (1 + mp.exp(-v))), [0, 1, mp.inf])

    for z_v in [mp.mpf("1"), mp.mpf("0.01"), mp.mpf("1e-5")]:
        b_v = z_v / 40
        c_v = z_v ** 3 / 512
        A_v = 1 + 2 * b_v + c_v + z_v / 16
        for s_v in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.85"), mp.mpf("0.99")]:
            diff = (CA(A_v, s_v) - CA(A_v, mp.zero)) - (CA(1, s_v) - CA(1, mp.zero))
            check(diff <= mp.mpf("1e-45"), f"C_A(s)-C_A(0) <= C_1(s)-C_1(0) at z={z_v}, s={s_v}")
            check(diff >= -(A_v - 1) / 16 - mp.mpf("1e-45"), f"C_A lower bound at z={z_v}, s={s_v}")
    print("[PASS] 6C. Convexity identity -(A-1)/16 <= (C_A(s)-C_A(0)) - (C_1(s)-C_1(0)) <= 0 confirmed at 65 digits!")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-mp", action="store_true", help="skip mpmath high-precision diagnostics")
    parser.add_argument("--dps", type=int, default=65, help="decimal precision for mpmath diagnostics")
    args = parser.parse_args()

    print("Standalone Exact Rational Interval Verification")
    print(f"Certified pi          in {PI}")
    print(f"Certified 1/pi^2      in {(IV(1)/(PI*PI)).tighten()}")
    print(f"Certified 1/pi        in {(IV(1)/PI).tighten()}")
    print(f"Certified sqrt(2e/pi) in {iv_sqrt(IV(2)*E_CONST/PI)}")

    vert_c, min_arc_global, rank_save = verify_suite_1()
    results = verify_suite_2(vert_c, min_arc_global, rank_save)
    t1_nosn, t1_sn, t2_all = verify_suite_3(results)
    verify_suite_4(results, t1_nosn, t1_sn, t2_all)
    verify_suite_5()
    exact_checks = CHECKS
    print(f"\n>>> Exact rational interval checks passed (ZERO float rounding): {exact_checks}")

    if not args.no_mp:
        verify_suite_6(args.dps)
        print(f">>> High-precision diagnostic checks passed ({args.dps} digits): {CHECKS - exact_checks}")

    print("\nALL SUITES PASSED (EXIT=0).")


if __name__ == "__main__":
    main()
