#!/usr/bin/env python3
"""Offline checks for main.tex.  Python >= 3.8 and mpmath.

Integer/rational enclosures certify scalar inequalities and all parameter
boxes.  The high-precision checks are diagnostics of formulas, not a
formal proof of the analytic estimates or of a threshold dimension.
Run: python3 verify.py [--dps 90] [--extended]
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, isqrt
from random import Random

from mpmath import mp

total = 0
lo, hi = Q("3.141592653589793"), Q("3.141592653589794")
tl, th = lo / 2, hi / 2
eps = Q("1e-11")
tau = Q("0.15") * eps
SCALE = 10 ** 48


def check(cond, label):
    global total
    if not cond:
        raise ArithmeticError(label)
    total += 1


def lower(q):
    return Q(q.numerator * SCALE // q.denominator, SCALE)


def upper(q):
    return -lower(-q)


def sqrt_bounds(v, grid=10**22):
    v = Q(v)
    a = isqrt(v.numerator * grid**2 // v.denominator)
    return Q(a, grid), Q(a + 1, grid)


def cbrt_up(v):
    s = 10**21
    L, H = 0, 50*s
    while H-L > 1:
        mid = (L+H)//2
        if mid**3 * v.denominator < v.numerator * s**3:
            L = mid
        else:
            H = mid
    check(Q(H, s)**3 >= v, "cube-root enclosure")
    return Q(H, s)


def machin(d):
    v = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(20))
    return v, v + Q(1, 41*d**41)


@lru_cache(None)
def exp_bounds(x):
    # Positive Taylor polynomial with a geometric tail.
    x = Q(x)
    if not (0 <= x <= 20):
        raise ValueError(x)
    N = 28 if x <= 1 else 96
    term = ans = Q(1)
    for k in range(1, N+1):
        term *= x/k
        ans += term
    return lower(ans), upper(ans + term*x/(N+1-x))


def sinh_lo(x):
    a = exp_bounds(x)[0]
    return (a-1/a)/2


def cosh_lo(x):
    a = exp_bounds(x)[0]
    return (a+1/a)/2


def cosh_hi(x):
    a = exp_bounds(x)[1]
    return (a+1/a)/2


def tanh_lo(x):
    a = exp_bounds(2*x)[0]
    return (a-1)/(a+1)


def tanh_hi(x):
    a = exp_bounds(2*x)[1]
    return (a-1)/(a+1)


def trig(v, cosine=False):
    # Valid on [0, 1.6]. From the second term on the magnitudes decrease.
    if not 0 <= v <= Q("1.6"):
        raise ValueError(v)
    j = int(not cosine)
    a = sum((-1)**k * v**(2*k+j)/factorial(2*k+j) for k in range(12))
    return lower(a), upper(a+v**(24+j)/factorial(24+j))


def tan_bounds(x):
    L, H = tl*x, th*x
    return (trig(L)[0]/trig(L, True)[1],
            trig(H)[1]/trig(H, True)[0])


@lru_cache(None)
def log_one_two(x):
    if not 1 <= x <= 2:
        raise ValueError(x)
    w = (x-1)/(x+1)
    v = Q(0)
    for j in range(41, -1, -1):
        v = v*w*w + Q(1, 2*j+1)
    a = 2*w*v
    return lower(a), upper(a+2*w**85/(85*(1-w*w)))


@lru_cache(None)
def log_bounds(x):
    x = Q(x)
    if x < 1:
        l, h = log_bounds(1/x)
        return -h, -l
    k = 0
    while x > 2:
        k += 1
        x /= 2
    a, b = log_one_two(x)
    c, d = log_one_two(Q(2))
    return a+k*c, b+k*d


def strip_and_arc():
    a0, a1 = machin(5)
    b0, b1 = machin(239)
    check(lo < 16*a0-4*b1 < 16*a1-4*b0 < hi, "Machin")
    check(hi**2/6 < 2 and lo**2/6 > 1, "sinh comparison")
    check(4/(3*hi) > Q("0.1") and th**3/3 < 3, "rough sine bounds (3)")
    check((2*th*Q(2, 3))**2*20 < 20**2, "tangent loss (5)")
    check(1/th/(1+Q("1.5")**2)**2 > Q(".05"), "left real derivative")
    check(tl/cosh_hi(th*Q("1.5"))**2 > Q(".05"), "right real derivative")
    check(Q(".04")*cosh_hi(hi/6) < Q(".05"), "harmonic minorant")
    check(lo**3/6 > 2 and 2*lo/3 > 2, "Im P numerator")
    check(cosh_hi(hi)-1 < 12 and hi**2/2 < 12, "Im P denominator")
    check(Q(".02")/6 > Q(".003"), "descent (7)")
    check(Q(".5")-log_bounds(Q(2))[1]/2 > Q(".15"), "tail (11)")
    p52 = Q(".48")*tan_bounds(Q(".52"))[0]
    p51 = Q(".49")*tan_bounds(Q(".51"))[1]
    check(p52 > Q("1.01")*p51, "rank dilation")
    check(Q(".01")*log_bounds(Q("1.01"))[0] > Q(".00008"), "rank saving")
    d = Q(".0017")
    a, bl, bu = Q(".482"), Q(".996"), Q(".9982")
    check(a/2*exp_bounds(Q("1.2"))[1] < Q(".81"), "arc, small vectors")
    check(a/2 < bl**2, "second use of Poisson")
    check((bu+d)**2*exp_bounds(Q("1.2")*(d/bl)**2)[1] < Q(".9999"),
          "arc, Gaussian multiplicity")
    check(Q("1.2")*(1/(2*a)-1)*d**2 > Q("1.28e-7") > 2*Q("6e-8"),
          "arc, far pairs")
    check(Q(".9999") < 1-Q("1.28e-7"), "squared arc rate")
    t1, t2 = Q("2.07"), Q("2.23")
    check(tanh_hi(th*t1)/t1 < Q(".4817") < a-50*eps, "arc real part")
    check(tanh_lo(tl*t1) > Q(".997") > bl+50*eps, "arc imaginary low")
    check(tanh_hi(th*t2) < Q(".99819") < bu-50*eps, "arc imaginary high")


def tilt_and_saddles():
    al, K = Q("1e-9"), Q(13, 4)
    a, b = Q("2.08"), Q("2.22")
    il = 1/tanh_hi(th*a)-1/tanh_lo(tl*b)
    ih = 1/tanh_lo(tl*a)-1/tanh_hi(th*b)
    check(Q(".00103") < il < ih < Q(".00104"), "integrated Poisson slope")
    check(cosh_lo(lo*a) > 300, "minimum cosh on bump")
    h = (hi*al)**2/2
    check((1-Q(300, 299)*h)/(1+h/299)**2 > Q(".99999"), "slope ratio")
    M = Q(4200)
    check((K+1)/(Q(".99999")*il) < M, "slope normalization")
    check(-K+Q(".5") <= -Q("2.75"), "right sign")
    check(-K*Q(".48")+Q(".48")**2/Q("1.48")+(K+1)/(Q(".99999")*lo)
          < -Q(".04"), "real sign on sublattice interval")
    check(M*(b-a)*hi*al/(cosh_lo(lo/100)-1) < Q(".005"), "left off-arc")
    check(K*eps-Q(".5")+Q(".005") < -Q(".45"), "off-arc bound")
    check(cosh_lo(Q("1.08")*lo) > 14, "local bump separation")
    check(M*(b-a)*hi**3*al*(Q(14, 13**2)+Q(2*14**2, 13**3)) < Q(".01"),
          "left-edge curvature")
    check(M*al*ih < Q("1e-7") and M+10 < 4300, "global real-part bound")
    check(K+2+M*ih < 10, "real-axis derivative")
    H = Q("1.08")*tl
    cth, csc2 = 1/tanh_lo(H), 1/sinh_lo(H)**2
    check(3+M*(b-a)*2*th**2*cth*csc2 < 1000, "local second derivative")
    check(7+M*(b-a)*2*th**3*csc2*(2*cth**2+csc2) < 10**6, "local third")
    check(2*eps < al/2, "tilt has room on the left")
    check(trig(Q(".75")*tl)[0] > Q(".7")*Q("1.25")
          and th*cosh_hi(th) < 4, "sine quotient")
    check(10*2*5**2 == 500 and 10*6*5**3 == 7500, "Cauchy Z")
    check(2*16**2*20000 == 10240000, "Cauchy D")
    check(1/th/26-50*Q("1e-5") > Q(".02"), "strip real part up to 5")
    # At y>=5, q=e^{-pi y}; the geometric-series errors decrease
    # even after multiplication by y^2.
    q5 = 1/exp_bounds(5*lo)[0]
    check(2/(1-q5) < 3 and 2*hi/(1-q5)**2 < 10
          and 2*hi**2*(1+q5)/(1-q5)**3 < 30, "cotangent remainders")
    check(Q(25, 27)-6*5*q5 > Q(1, 3) and
          1+3*q5+20*25*q5 < 10 and
          Q(2, 5)*(1+3*q5)+20*q5+60*25*q5 < 100, "high strip bounds")
    check(320000+500*50+(50*50)**2 < 10**10, "global matching cost")
    check(tanh_lo(tl)-50*Q("1e-5") > Q(".9"), "local log denominator")
    r = Q(".9")
    check(10240000+7500/r+3*500*50/r**2+2*50**3/r**3 < 2*10**7,
          "third-order matching remainder")
    check(Q(".5")+2*10**7*eps/6 < Q(".501"), "local matching (19)")
    check(10**10*eps**2+4300*eps < Q("5e-8") < Q("6e-8"), "arc absorption")
    check(10**10*eps**2-Q(".45")*eps < -Q(".58")*eps**2, "outer absorption")
    check(1-Q(".501")-10**7*eps >= Q(".498") and
          Q(".45")-10**7*eps >= Q(".448"), "left local terms")
    check(Q(".498")+Q(".448")/4 > Q(".58"), "transition region")
    check(500*(eps+sqrt_bounds(eps/4)[1]) < Q(".01")*tl, "small-height Z'")
    check((1-Q(".15")*th*eps)*(1+Q(".74")*eps) >= 1+Q(".5")*eps, "gap")
    check(Q(".5")**2/(2*(1+Q(".5")*eps)) > Q(".1") and
          Q(".498")+Q(".1") > Q(".58"), "small-height cost")
    check(Q(".003")*Q(".48")/2 > Q(".0007") > 4300*eps+Q(".04")*eps,
          "sublattice vertical descent")
    check(4300*eps+Q(".02")*eps < Q(".00008") and
          Q(".02")*eps > Q(".58")*eps**2, "sublattice absorption")
    cut = Q("6e-9")
    check(400*cut**3 < eps**2 and Q("2.75")-1 > 1, "high integral")
    check((4-hi)/th > Q(".5") and 1/th-1000*eps > Q(".5"), "Z' real")
    check((1+2000*eps)/(1/th-1000*eps) < Q("1.1")*tl and
          -2*tl+2*10**5*eps+Q("1.1")*th < 0, "left tilted saddle")
    check(30*2*16**2 < 10**5 and tl-Q("1e-4")*500 > 1,
          "P derivatives and real Z' at right cutoff")
    check(1-(th*Q("1e-4"))**2/6 > Q(".99") and
          2*th/(3*Q(".99")**2) < Q("1.1"), "sharp small-v derivative")
    check(Q(".55e-8")+10*eps < cut, "right tilted saddle")
    dr = eps*(1000+20*500)
    check(10240000+10**5*500+30*7500 < 7*10**7 and
          Q(".003")-2*eps*7*10**7-dr > Q("1e-7"), "left extension")
    check(Q("3e-7")-dr >= Q("1e-7"), "uniform saddle curvature")
    check((20*20+2*4300)*eps < Q("1.5e-7"), "large-height drop")
    check(2*(2*(20000+50)+(20+2*10**5)*10+4300)*eps < Q(".0001"),
          "large-height extension")
    check(10240000*Q(8, 6)+2000 < 2*10**7 and
          2*10**7*eps < Q(".001"), "negative real saddle")
    check(Q(".001")/8 > 10*eps, "positive real saddle")
    check(Q(".56")-Q(".501") > Q(".05"), "Cauchy residue")
    v = Q(".15")*th
    check(v*v/(2*(1-v*eps)) < Q(".028") < Q(".05")-Q(".02"),
          "upper real tail")
    check(tau/(4*hi) > Q("1e-13") and tau/4 > Q("3e-13"),
          "final explicit strict margins")



def inversion_boxes():
    # Bounds from (38), squared to keep both irrational roots exact.
    p = Q("3.14159")
    z = Q(16, 5)
    check(16384/z**3 == 500 and 512/z**2 == 50, "lowest dimension")
    check(2*(16-Q(3, 2)) == 29 and 8192/(40*z**2) == 20, "strip slack")
    check((1+Q(".1125")*z+z**3/512)/3 < Q(".48"), "first range t bound")
    check(1+Q(2, 15)+2*Q(".48")**2 < Q("1.6"), "first range third moment")
    d2 = (Q("1.6")*8/6)**2/(2*p*15*(2-Q(3, 15))**3)
    e2 = ((Q("1.6")*16/(3*p))**2 * (1+Q(1, 15)) /
          (15*(2-Q(2, 15))**2*(2-Q(4, 15))**2))
    check(d2 < Q(".092")**2 and e2 < Q(".225")**2, "first range errors")
    check((1-2*Q(".064"))/3 > Q(".25"), "boxes cover remaining middle range")
    maxima = []
    for row in (0, 1):
        dmax = emax = Q(0)
        B = Q(9, 80)
        for j in range(16):
            l, u = Q(j, 5), Q(j+1, 5)
            cl, cu = l**3/512, u**3/512
            for k in range(4):
                if row == 0:
                    a, b = Q(1, 4)+Q(3*k, 16), Q(1, 4)+Q(3*(k+1), 16)
                    t = max(Q(1, 3), a+cl)
                    q = 2+B*l+cl-b
                    a0 = 1+B*l+cl+a
                    jr = B+(1-b)/u
                    w = (1+B*u+b)/2+cu
                    v = (1-a)/(1-a+B*l)
                else:
                    a, b = Q(k, 160), Q(k+1, 160)
                    t = 1+a*l+cl
                    q = 1+(B-b)*l+cl
                    a0 = 2+(B+a)*l+cl
                    jr = B-2*b
                    w = 1+B*u/2+cu
                    v = b/jr
                R = 8192*jr/u**2
                C = (1+2*u**3/(8192*t))/t**2+1/a0**2+1/q**2
                G = (1+v)/(t*q)+1/(R*t**2)
                check(min(t, q, a0, jr, w) > 0 and R >= 50, "box denominators")
                d = (C*w**3/6)**2/(2*p*8192*jr**3*(1-3/R)**3)
                e = ((C*w**4/(3*p))**2*G /
                     (8192*jr**3*(1-2/R)**2*(1-4/R)**2))
                dmax, emax = max(dmax, d), max(emax, e)
                check(d < Q(".16")**2 and e < Q(".32")**2,
                      "box %s,%s,%s" % (row, j, k))
        dc, ec = [(".082", ".177"), (".156", ".315")][row]
        check(dmax < Q(dc)**2 and emax < Q(ec)**2, "printed box bounds")
        maxima.append(tuple(float(sqrt_bounds(x)[1]) for x in (dmax, emax)))
    check((sqrt_bounds(2)[0]-1)**2 > 2*hi*Q(".16")**2, "normal half-line")
    check(Q(".5")-Q(".16") == Q(".34") and 1+Q(".16") == Q("1.16"),
          "restored exponential bounds")
    print("128 rational boxes, row maxima (D, E) =", maxima)


def j_enclosure(z, N=36):
    # Euler acceleration of the exact log integral, with explicit remainder.
    b, c, r = z/40, z**3/512, z/16
    u, v = 1+b+c+r, 2+3*b+c+r
    entries = [log_bounds((v+i)/(u+i)) for i in range(N)]
    l, h = Q(0), Q(0)
    for j in range(N):
        for i in range(j+1):
            coef = Q((-1)**i*comb(j, i), 2**(j+1))
            l += coef*entries[i][int(coef < 0)]
            h += coef*entries[i][int(coef > 0)]
    h += entries[0][1]/(2**N)
    l0, h0 = log_bounds(1+b+c)
    return (l0-h+log_bounds(tl)[0])/2, (h0-l+log_bounds(th)[1])/2


def finite_checks():
    check(Q(40,16384) == Q(5,2048), "exponential scaling at all n")
    check(Q(58, 17)/exp_bounds(Q(4))[0] < Q(".063") and
          Q(58, 17)/exp_bounds(Q("2.4"))[0] < Q(".31"), "tail ratios")
    sn = trig(lo/36)[0]
    check(sn/(1+3*sn) > Q(".063") and trig(lo/16)[0] > Q(1, 6), "phase signs")
    check(k_unif() > 0, "monotonicity of J")
    check(Q(".01")+Q(".1325")*(1/Q(".92")-1/Q("2.08"))/2 < Q(".052"),
          "coarse Mellin radius")
    check(Q(".052")+Q(20,2048)*Q("3.2")+hi*sqrt_bounds(Q("3.2"))[1]/768 <
          Q(".095"), "coarse transference exponent")
    check((exp_bounds(Q(".19")*Q("3.2"))[1]-1)*26 <
          Q("3.2")*(lo**2-1) and 26**3 > 16384, "chord for n >= 500")
    j1l, j1h = j_enclosure(Q(1))
    check(Q(".02218") < j1l and j1h < Q(".02219"), "sharp endpoint J")
    check((exp_bounds(Q(".02219") + Q(20,2048))[1]/lo + Q(1, 768))**2
          < Q(".109"), "uniform 16384 ceiling")
    # No floating point in the comparisons behind (33).
    g = log_bounds(9)[1]
    for n in range(2, 500):
        if n <= 12:
            val = (2/sqrt_bounds(3)[0])**(n-1)/n
        else:
            r = sqrt_bounds(g/n)[1]
            val = (exp_bounds(r)[1]/sqrt_bounds(2*lo)[0]+1/(4*sqrt_bounds(n)[0]))**2
        # Upper numerator, lower positive denominator.
        check((val-1/hi**2)**3*n < (1-1/lo**2)**3, "small rank "+str(n))
    print("Ranks 1..499 and the large-rank chord verified")
    print("0.02218 < J(1) < 0.02219")
    # Bounds rounded towards +infinity to 8 decimal places.
    for n in (500, 1024, 4096, 16384, 65536, 10**6, 10**9, 10**15):
        z = cbrt_up(Q(16384, n))
        val = j_enclosure(z)[1]
        cover = exp_bounds(val+Q(12,2048)*z*z)[1]/lo
        full = exp_bounds(val+Q(20,2048)*z*z)[1]/lo + 1/(6*sqrt_bounds(n)[0])
        cols = []
        for w in (cover**2, full**2):
            ceiling = -((-w.numerator*10**8)//w.denominator)
            check(w <= Q(ceiling, 10**8), "decimal enclosure")
            cols.append("%d.%08d" % divmod(ceiling, 10**8))
        print("n=%-16d covering <= %s   all pairs <= %s" % (n, *cols))


def k_unif():
    return 1/Q("1.144")+1/(2*Q("1.344"))-3*(1-log_bounds(Q(2))[0])



def effective_dimension():
    # Section 16.  Powers of m in lower bounds increase thereafter.
    m, n = Q(10**89), Q(10**90)
    eta, de, lam = Q("1e-27"), Q("2e-26"), Q("1e-25")
    z = eta/20
    check(8192/m < z**3 and lam == Q(".001")*eps**2, "scale at onset")
    check(Q(".1125")+Q(".02") < Q(".14"), "C' perturbation")
    check(log_bounds(10)[1]*89 < 210, "log m at lower endpoint")
    logm = Q(210)
    check((5*logm+20)/m+Q(".28")*z < eta/2, "effective moment limit")
    # 1/(mb) = 5 zeta^2 / 1024, with m=n/2.
    mbinv = 5*z**2/1024
    check(1/(m*eta/2-1)+Q(".28")*z+2*mbinv < eta/10, "tilt mean")
    check(2/(m*eta)+(2/(m*eta))**2+2*mbinv**2 < 5/(m*eta) and
          5/(m*eta) < (Q(".9")*eta)**2/2, "variance and Chebyshev")
    check((1+logm)/m + eta/2 < de and (2*th+Q("1.5"))*eta < 6*eta < de,
          "two interior directions")
    check(7*z/40+(5*logm+22)/m < eta and
          (5*th+1)*eta < de, "tail profile")
    check(10**15+100*logm < m*lam and
          Q("5e-8")*10**17 > 10*logm, "uniform absorption")
    check(2*Q(1, 10**34)+Q(2*10**7, 6*10**17) < Q(".01"),
          "saddle angular error")
    check(10**6*Q("1e-8")/2 + Q(".01") < Q(".02") and
          (1-Q(".01")**2/2)/exp_bounds(Q(".02"))[1] > Q(".9"),
          "saddle inner interval")
    check(Q(".9")*Q("1e-4")/hi > Q("2e-5") and
          Q("2e-5")*10**44-2/m**9 > 1, "K lower bound")
    check(Q("1.5e-7")-(20*20+2*4300)*eps >= Q("6e-8"),
          "outer saddle separation")
    check(10+4200*Q(".14")*th*4*10**18 < 10**23 and
          eps*10**23+20000+50 < 10**14, "displaced lines")
    check(de+1/m < lam and Q(".01")*log_bounds(Q("1.01"))[0]-2*de >
          Q(".00008"), "first envelope losses")
    check(Q("6.4e-8")-2*lam > Q("6e-8"), "effective arc")
    check(min(Q(".04")*eps-lam, Q(".00008")-4300*eps-lam,
              Q(".15")-10**10*eps**2-4300*eps-lam) - lam >
          Q(".02")*eps, "effective removed sublattice")
    check(min(Q(".58")*eps**2, Q(".02")*eps)-lam > Q(".57")*eps**2 and
          Q("1.75")*eps-2*lam > eps and
          Q(".57")*eps**2-lam > Q(".56")*eps**2, "effective low measure")
    check((Q(".56")-Q(".501"))*eps**2-lam > Q(".05")*eps**2,
          "reconstruction losses")
    check(Q(2, 3)*tan_bounds(Q(".6"))[1] < Q(".99"), "lower t endpoint")
    check(Q(".05")-Q(".028")-Q(".001") > Q(".02") and
          Q(".02")-Q(".001") > Q(".015"), "two supremum absorptions")
    check(Q(".015")*eps**2-de-20*Q(1, 10**44)-lam > Q(".01")*eps**2,
          "mesh and small shifts")
    check(2*sqrt_bounds(2*hi)[1]+hi < 10, "translated squared radius")
    check((16384**2)*n > (40*10**14)**6, "vanishing translated tail")
    e1 = Q(".052")*z + Q(20,2048)*z**2 + Q(1, 10**45)
    # Avoid using a truncated exp enclosure to decide the small increment.
    check(1/(1-e1)+hi/(8*10**45) < 1+Q("1e-26"), "effective radius")
    check(tau/(4*hi)-Q("1e-26") > Q("1e-13") and
          Q(".015")*eps**2/2-Q(1, n) > Q("1e-25"), "effective conclusions")


def mp_checks(extended):
    digits = mp.dps
    tol = mp.power(10, -min(42, digits//2))
    p = 2/mp.pi
    T = mp.pi/2
    e = mp.mpf("1e-11")
    q = p-mp.mpf(".15")*e
    alpha = mp.mpf("1e-9")
    aa, bb = mp.mpf("2.08"), mp.mpf("2.22")
    K = mp.mpf("3.25")

    def near(u, v, label, prec=tol):
        check(abs(u-v) < prec*(1+abs(v)), label)

    def Z(w):
        # Same analytic formula on both sides of the midpoint, also when
        # mp.diff temporarily raises the precision.
        return mp.sinc((mp.pi/2)*(1-w))/mp.sinc((mp.pi/2)*w)

    def P(w):
        return w/Z(w)

    def D(w):
        if w == 0:
            return mp.zero
        if w == 1:
            return mp.log(T)
        if mp.re(w) > mp.mpf(".5"):
            return D(1-w)+mp.log(Z(w))
        return mp.quad(lambda s: w*(1/(1-w*s)-1/mp.sinc(mp.pi*w*s)), [0, 1])

    def J(w):
        # Principal logarithms are continuous in the band since Re(sin)>0.
        def v(t):
            return mp.log(mp.sin(T*(w+alpha+1j*t)))
        return (v(bb)-v(aa)-v(-bb)+v(-aa))/(2j*T)

    i0 = J(mp.zero)
    slope = mp.diff(J, mp.zero)
    mult = (1+K)/slope

    def psi(w):
        return -K*w+w*w/(1+w)+mult*(J(w)-i0)

    near(slope, mp.quad(
        lambda t: mp.pi*(mp.cosh(mp.pi*t)*mp.cos(mp.pi*alpha)-1)/
        (mp.cosh(mp.pi*t)-mp.cos(mp.pi*alpha))**2, [aa, bb]),
        "averaged tilt derivative")
    near(mp.diff(psi, mp.zero), 1, "unit slope")
    check(4101 < mult.real < 4102, "averaged tilt coefficient")
    for w in [mp.mpf(".1"), mp.mpf(".5"), mp.mpc(".38", ".71"),
              mp.mpc(".34", "2.16"), mp.mpc(".95", "1.1")]:
        near(D(w)-D(1-w), mp.log(Z(w)), "reflected primitive")
        near(mp.diff(Z, w)/Z(w),
             1/w+1/(1-w)-mp.pi/mp.sin(mp.pi*w), "log derivative")
        near(J(w), mp.quad(lambda t: (mp.cot(T*(w+alpha+1j*t))+
             mp.cot(T*(w+alpha-1j*t)))/2, [aa, bb]), "integral form of tilt")
    for y in map(mp.mpf, (".00001", ".01", ".2", "1", "2.15", "5")):
        w = 1+1j*y
        z = mp.pi*y/mp.sinh(mp.pi*y)
        Z1, Z2 = mp.diff(Z, w), mp.diff(Z, w, 2)
        x = Z(w).real
        realcost2 = (mp.diff(P, w)*Z1+P(w)*Z2).real-Z2.real/x+(Z1.real/x)**2
        near(realcost2, z*z+((1-z)/y)**2, "second matching identity")
        check(realcost2 <= 1, "second-derivative sign")
        near(Z(w), mp.tanh(T*y)/y*w, "edge parameter")

    candidates = [mp.sqrt(e*mp.mpf(t)) for t in
                  ("0", ".005", ".025", ".1", ".25", ".5", "1", "2", "10", "100")]
    candidates.extend(map(mp.mpf, (".01", ".2", ".8", "1", "2.07", "2.08",
                                    "2.081", "2.15", "2.22", "2.23", "3", "7")))
    for endpoint in [aa, bb]:
        candidates.extend(endpoint+k*alpha for k in (-1, 1))
    worst = -mp.inf
    for y in candidates:
        w = -e+1j*y
        zz = Z(1-w)
        x = (zz.real)*q
        save = (x-1-mp.log(x)) if x > 1 else 0
        if mp.mpf("2.07") <= y <= mp.mpf("2.23"):
            save = mp.mpf("6e-8")
        cost = D(w).real+mp.log(abs(zz)/zz.real)+e*psi(w).real-save
        worst = max(worst, cost/e**2)
        check(cost < -mp.mpf(".58")*e**2, "sampled displaced cost")
    print("Tilt coefficient", mp.nstr(mult.real, 16),
          "  largest sampled left cost / eps^2", mp.nstr(worst, 12))

    for s in [-e, mp.zero, mp.mpf(".1"), mp.mpf(".48"), mp.mpf(".85"),
              mp.mpf(".9999")]:
        x = (P(s)+e*mp.diff(psi, s)/mp.diff(Z, s)).real
        phi0 = (D(s)+e*psi(s)-x*Z(s)).real
        for y in map(mp.mpf, ("1e-5", ".1", "1", "2.15", "4")):
            w = s+1j*y
            drop = phi0-(D(w)+e*psi(w)-x*Z(w)).real
            check(drop > mp.mpf("5e-8")*min(1, y*y), "sampled vertical drop")
        if s <= 0:
            check(phi0+x*p > -mp.mpf(".501")*e**2, "residue comparison at zero")

    def CA(A, s):
        return -mp.quad(lambda v: mp.exp(-(A+mp.mpf(".5"))*v) *
                        2*mp.sinh((s-mp.mpf(".5"))*v/2)**2 /
                        (v*v*(1+mp.exp(-v))), [0, 1, mp.inf])

    def cap(A, s):
        u, v = A+1-s, A+s
        return -(mp.loggamma(u/2)+mp.loggamma((v+1)/2)
                 -mp.loggamma(v/2)-mp.loggamma((u+1)/2))/2

    c10 = CA(1, mp.zero)
    for s in map(mp.mpf, (".01", ".25", ".5", ".9", ".999", "1")):
        L = s*mp.log(s)-s+2*(CA(1, s)-c10)
        near(2*cap(1, s), -mp.log(Z(s)), "matched Mellin derivative")
        near(s*mp.log(P(s))-L, s-D(s), "matched action")
    for n in [500, 16384, 10**6, 10**15, 10**90]:
        z = mp.root(mp.mpf(16384)/n, 3)
        c = mp.mpf(32)/n
        b, margin = z/40, z/16
        A = 1+2*b+c+margin
        h = 1+b
        Jval = mp.log(h+c)/2+cap(A, h)-cap(1, mp.one)
        check(0 < Jval < mp.mpf(".052")*z, "coarse rate")
        if n == 16384:
            l, u = j_enclosure(Q(1))
            to_mp = lambda x: mp.mpf(x.numerator)/x.denominator
            check(to_mp(l) <= Jval <= to_mp(u), "Euler vs log-gamma")
        if n in (500, 16384):
            m = mp.mpf(n)/2
            for x, t in [(-1/m, mp.mpf(".014")), (mp.mpf(".62"), mp.mpf(".041")),
                         (h, mp.mpf(".13"))]:
                w = x+1j*t
                vertical = (mp.loggamma(16+m*w)-mp.loggamma(16+m*x)
                            +n*(CA(A, w)-CA(A, x))).real
                def dx(v):
                    return ((v/m)/(-mp.expm1(-v/m))*mp.exp(-(x+c)*v)-
                            (mp.exp(-(A+x)*v)+mp.exp(-(A+1-x)*v))/(1+mp.exp(-v)))
                # Resolve the much longer decay scale at the stripped
                # pole before taking the improper tail.
                steps = ([0, 1, 20, 250, 1000, 5000, 15000, 30000, 60000, mp.inf]
                         if x+c < mp.mpf(".01") else [0, 1, mp.inf])
                via_cosine = -m*mp.quad(lambda v:
                    2*mp.sin(t*v/2)**2*dx(v)/v**2, steps)
                near(vertical, via_cosine, "vertical log modulus", mp.mpf("1e-25"))
                dx0 = A-c-max(x, 0) if x <= 1 else A+1-c-2*x
                r = min(2*(x+c), dx0)
                bound = -m*r/2*mp.log1p((t/(x+c+r/2))**2)
                check(vertical < bound, "vertical attenuation")
    print("Savings", mp.nstr(1/mp.pi**2-mp.sqrt(p*q)/(2*mp.pi), 17),
          mp.nstr(1/mp.pi-mp.sqrt(q/(2*mp.pi)), 17))
    poisson_checks(near, extended)
    if extended:
        stress_checks(Z, P, psi, q, e)



def poisson_checks(near, extended):
    # (15) with the parity sign, at a complex parameter on the arc.
    a, b = mp.mpf(".47"), mp.mpf(".9975")
    d = mp.mpf(".83")
    theta = mp.fsum(mp.exp(-mp.pi*(a+1j*b)*(d*i)**2)
                    for i in range(-22, 23))
    s, lam = a/2, 1/(2*a)
    rhs = mp.fsum((-1)**(i*j)*mp.exp(-mp.pi*(s*(d*i)**2+
                      lam*(j/d-b*d*i)**2))
                  for i in range(-22, 23) for j in range(-42, 43))
    near(a*abs(theta)**2, mp.sqrt(s)*rhs/d, "two-point identity")
    # A skew two-dimensional lattice and a non-Gaussian radial fixed point.
    c, f, g = mp.mpf("1.25"), mp.mpf(".35"), mp.mpf(".7")
    ux, uy = mp.mpf(".6"), mp.mpf(".8")
    t = mp.mpf("1.5")

    def mass(x, y):
        r = mp.pi*(x*x+y*y)
        return mp.exp(-r*t)+mp.exp(-r/t)/t

    length = 22
    for step in [mp.mpf(1)/6, mp.mpf(1)/8]:
        L, D = mp.mpc(0), mp.mpc(0)
        for i in range(-length, length+1):
            for j in range(-length, length+1):
                x, y = c*i+f*j, g*j
                r, v = i/c, (j-f*i/c)/g
                L += mp.expjpi(2*step*(x*ux+y*uy))*mass(x+step*ux, y+step*uy)
                D += mp.expjpi(2*step*(r*ux+v*uy))*mass(r-step*ux, v-step*uy)
        near(c*g*L, mp.expjpi(-2*step*step)*D, "shift/modulation sign")
        if extended:
            print("Phase identity residual", mp.nstr(abs(c*g*L-mp.expjpi(-2*step**2)*D), 5))
    # The hole radius itself does not control separation.
    thin = mp.mpf("1e-30")
    check(mp.sqrt(thin**2+mp.mpf(".25")) > mp.mpf(".5") > thin,
          "shifted-gap counterexample")


def inverse_experiment():
    # Diagnostic only: evaluate (41) after moving right of h. Expand C_A
    # around h via polygamma coefficients. Repeat with a finer trapezoid and
    # more Taylor terms. No such truncation is used in (37)-(43).
    m = mp.mpf(8192)
    n, b = 2*m, mp.mpf(1)/40
    h, A = 1+b, 1+2*b+16/m+mp.mpf(1)/16
    u, v = A+1-h, A+h
    cp = -(mp.loggamma(u/2)+mp.loggamma((v+1)/2)
          -mp.loggamma(v/2)-mp.loggamma((u+1)/2))/2

    def alt_power(x, j):
        if j == 1:
            return (mp.digamma((x+1)/2)-mp.digamma(x/2))/2
        return (mp.zeta(j, x/2)-mp.zeta(j, (x+1)/2))/mp.power(2, j)

    coeff = [mp.zero, cp]
    for j in range(172):
        coeff.append(-(alt_power(u, j+1)+(-1)**j*alt_power(v, j+1)) /
                     (2*(j+2)*(j+1)))
    yh = (mp.digamma(16+m*h)-mp.log(m)+1)/2 + cp
    sig = mp.sqrt(mp.polygamma(1, 16+m*h)*m*m+n*2*coeff[2])
    dy = [j*sig/n for j in (-2, 0, 2, 5)]
    lg = mp.loggamma(m*h)
    beta = mp.mpf(1)/64

    def trap(count, order):
        out = [mp.zero]*(2*len(dy))
        step = mp.mpf(".625")/count
        poly = coeff[order::-1]
        for i in range(count+1):
            z = beta+1j*step*i
            arg = (mp.loggamma(m*(h+z))-lg-m*z*(mp.log(m)-1)
                   +n*mp.polyval(poly, z)-n*z*yh)
            w = (mp.mpf(".5") if i in [0, count] else 1)
            w *= -(h+b)*mp.exp(arg)/(mp.pi*(h+z+b)*z)
            for j, t in enumerate(dy):
                term = w*mp.exp(-n*z*t)
                out[2*j] += term.real
                out[2*j+1] += (term*(h+z)/h).real
        return [1+step*x for x in out]

    s1 = trap(320, 128)
    s2 = trap(640, 171)
    for j, (x, y) in enumerate(zip(s1, s2)):
        check(abs(x-y) < mp.mpf("1e-16"), "inverse quadrature stability")
        check(y > 0, "sampled F and negative radial derivative")
        if j >= 2:
            check(mp.mpf(".34") < y < mp.mpf("1.16"), "sampled pole tail")
    print("Inverse at n=16384, F and -dF/dy divided by pole terms")
    for i, v0 in enumerate((-2, 0, 2, 5)):
        print("  standardized shift %2d:" % v0,
              mp.nstr(s2[2*i], 12), mp.nstr(s2[2*i+1], 12))


def stress_checks(Z, P, psi, q, e):
    rnd = Random(261222)
    for i in range(240):
        s = (mp.mpf(".9999")*rnd.getrandbits(72)/2**72 if i % 3 else
             1-mp.power(10, -mp.mpf(4)*rnd.getrandbits(72)/2**72))
        y = mp.mpf(rnd.getrandbits(72)+1)/2**72
        x = P(s)+e*mp.diff(psi, s)/mp.diff(Z, s)
        w = s+1j*y
        d = -((P(w)-x)*mp.diff(Z, w)+e*mp.diff(psi, w)).imag
        check(d < -mp.mpf("1e-7")*y, "stress test of tilted derivative")
    for n in [500, 501, 8191, 16384, 10**15, 10**90]:
        m = mp.mpf(n)/2
        z = mp.root(8192/m, 3)
        b, c, r = z/40, 16/m, z/16
        A = 1+2*b+c+r
        for i in range(72):
            u = mp.mpf(rnd.getrandbits(72))/2**72
            x = (1+b+1/m)*u-1/m
            v = mp.power(10, mp.mpf(rnd.getrandbits(72))/2**72*6-4)
            t = x+c
            delta = min(2*t, A-c-max(0, x) if x <= 1 else A+1-c-2*x)
            ratio = (v/m)/(-mp.expm1(-v/m)) - (
                    mp.exp(-(A+x-t)*v)+mp.exp(-(A+1-x-t)*v))/(1+mp.exp(-v))
            check(ratio+mp.mpf("1e-45") >= -mp.expm1(-delta*v),
                  "stress test of logarithmic attenuation")
    inverse_experiment()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dps", type=int, default=80, help="decimal precision (at least 60)")
    parser.add_argument("--extended", action="store_true", help="extra descent tests and direct Mellin inversion")
    args = parser.parse_args()
    if args.dps < 60:
        parser.error("--dps must be at least 60")
    mp.dps = args.dps
    strip_and_arc()
    tilt_and_saddles()
    inversion_boxes()
    finite_checks()
    effective_dimension()
    print("Exact scalar checks passed:", total)
    exact = total
    mp_checks(args.extended)
    print("High-precision diagnostic checks passed:", total-exact, "at", mp.dps, "digits")
    print("PASS. Analytic implications are proved in main.tex.")


if __name__ == "__main__":
    main()

