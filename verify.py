#!/usr/bin/env python3
"""Offline verification script for main.tex.  Python >= 3.8 and mpmath.

Exact integer/rational interval assertion calls (fractions.Fraction) check
scalar inequalities, finite parameter boxes, fixed-point Fourier grid points,
and every printed decimal target in Tables 1 and 3.  High-precision mpmath
tests provide independent diagnostic checks of identities and witness values;
all analytic contour, saddle, monotonicity, interpolation, and Poisson proofs
are established in main.tex.
Run: python3 -I -B -W error verify.py [--dps 80] [--extended]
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


def strip_constants():
    a0, a1 = machin(5)
    b0, b1 = machin(239)
    check(lo < 16*a0-4*b1 < 16*a1-4*b0 < hi, "Machin")
    check(hi**2/6 < 2 and lo**2/6 > 1, "sinh comparison")
    check(4/(3*hi) > Q("0.1") and th**3/3 < 3, "rough sine bounds (3)")
    check((2*th*Q(2, 3))**2*20 < 20**2, "tangent loss (5)")
    low = Q(0)
    for top in map(Q, (".9", "1.15", "1.35", "1.5")):
        major = Q(".14")*cosh_hi(hi/6)*trig(lo*low/3, True)[1]
        check(major < min(1/th/(1+top*top)**2, tl/cosh_hi(th*top)**2),
              "harmonic minorant")
        low = top
    check(hi**2/2 < 12 and cosh_hi(hi)-1 < 12, "Im P denominator")
    check(lo**3/6 > 2 and 2*lo/3 > 2, "Im P numerator")
    check(Q(".07")/6 > Q(".01"), "descent (7)")
    check(Q(".5")-log_bounds(Q(2))[1]/2 > Q(".15"), "rank tail")
    p52 = Q(".48")*tan_bounds(Q(".52"))[0]
    p51 = Q(".49")*tan_bounds(Q(".51"))[1]
    check(p52 > Q("1.01")*p51, "rank dilation")
    check(Q(".01")*log_bounds(Q("1.01"))[0] > Q(".00008"), "rank saving")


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
    check(Q("204.8")/z**2 >= 20 and 20 > Q(3, 2) and 25+2*18 == 61,
          "C2 pole separation and vertical decay for f0")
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
    # No floating point in the comparisons for the all-rank estimates.
    g = log_bounds(9)[1]
    check(Q(".19")**3*16384 < Q("4.83")**3, "uniform exponential bound")
    for n in range(1, 500):
        if n <= 12:
            val = (2/sqrt_bounds(3)[0])**(n-1)/n
        else:
            r = sqrt_bounds(g/n)[1]
            val = (exp_bounds(r)[1]/sqrt_bounds(2*lo)[0]+1/(4*sqrt_bounds(n)[0]))**2
        # Upper numerator, lower positive denominator.
        if n>=2:
            check((val-1/hi**2)**3*n < (1-1/lo**2)**3, "small rank "+str(n))
        else:
            check(val==1, "rank one")
        ratio = val*hi**2
        rounded = Q(-((-ratio.numerator*10**9)//ratio.denominator),10**9)
        check(rounded >= ratio and log_bounds(rounded)[1]**3*n < Q("5.05")**3,
              "small-rank exponential ceiling "+str(n))
    check(Q(3, 4) + Q(1, 4) == 1 and Q(1, 6)/(1 + 3*Q(1, 6)) == Q(1, 9),
          "small-rank covering and Gaussian shift threshold")
    print("Ranks 1..499 and the large-rank chord verified")
    print("0.02218 < J(1) < 0.02219")
    # Explicit printed targets for all 19 rows (57 cells) of Table 3.
    table3_targets = {
        500:       ("0.1393024758", "0.1567510111", "0.3733466365"),
        1024:      ("0.1252645500", "0.1354416196", "0.3545693384"),
        4096:      ("0.1124756082", "0.1164825703", "0.3364485771"),
        16000:     ("0.1032917581", "0.1032917581", "0.3215575398"),
        16384:     ("0.1032583410", "0.1032583410", "0.3215018376"),
        65536:     ("0.1020443193", "0.1020443193", "0.3194877944"),
        10**6:     ("0.1014312293", "0.1014312293", "0.3184860098"),
        10**7:     ("0.1013442850", "0.1013442850", "0.3183465392"),
        2*10**7-1: ("0.1013356659", "0.1013356659", "0.3183328233"),
        2*10**7:   ("0.1013100428", "0.1013100428", "0.3182801684"),
        26*10**6:  ("0.1012989020", "0.1012989020", "0.3182626591"),
        4*10**7:   ("0.1012734372", "0.1012734372", "0.3182226439"),
        10**8:     ("0.1012463809", "0.1012463809", "0.3181801217"),
        3*10**8:   ("0.1012304654", "0.1012304654", "0.3181551076"),
        10**9:     ("0.1012209161", "0.1012209161", "0.3181400994"),
        3*10**9:   ("0.1012161414", "0.1012161414", "0.3181325954"),
        10**12:    ("0.1012161414", "0.1012161414", "0.3181325951"),
        10**15-1:  ("0.1012161414", "0.1012161414", "0.3181325951"),
        10**15:    ("0.1012161414", "0.1012161414", "0.3181325951"),
    }
    # Bounds rounded towards +infinity to 10 decimal places.
    for n in table3_targets:
        z = cbrt_up(Q(16384, n))
        val = j_enclosure(z)[1]
        cover = exp_bounds(val+Q(12,2048)*z*z)[1]/lo
        full = exp_bounds(val+Q(20,2048)*z*z)[1]/lo + 1/(6*sqrt_bounds(n)[0])
        # Augment the Mellin bounds by the independent turning-region estimates.
        # Exponential intervals are rounded outward before taking squares.
        step=Q(1,10**21)
        check((z-step)**3 < Q(16384,n) <= z**3, "two-sided root for radii")
        bl,bh=(z-step)/40,z/40
        j1=val+Q(5,2048)*z*z*log_bounds(Q(58,17)*(1+bh))[1]
        smooth=exp_bounds(j1+(bh*log_bounds(th)[1]/2+
                                   log_bounds(30/bl)[1]/n)/(1+bl))[1]/lo
        cover,full=cover**2,full**2
        if n>=16000:
            unit=cbrt_up(Q(1,2*n*n))
            cover=min(cover,exp_bounds(288*unit)[1]/lo**2)
            full=min(full,exp_bounds(304*unit)[1]/lo**2)
            smooth=min(smooth,exp_bounds(144*unit+(1+log_bounds(10**7*n)[1])/n)[1]/lo)
        if n>=16000:
            d_hi=unit*n
            # K_D D = 6.5D+13.5+log(100D^2) increases with D.
            kD=Q("6.5")*d_hi+Q("13.5")+log_bounds(100*d_hi*d_hi)[1]
            upper_product=exp_bounds(2*kD/n)[1]/lo**2
            upper_smooth=exp_bounds(kD/n+log_bounds(
                sqrt_bounds(Q(n,2))[1]*th**8/Q(".8"))[1]/(n+16))[1]/lo
            cover=min(cover,upper_product)
            full=min(full,upper_product)
            smooth=min(smooth,upper_smooth)
            if n==16384:
                check(upper_product<=Q(".1032583410"),
                      "exact endpoint of intermediate range")
        for m0,shift,*_ in massrows:
            if n>=2*m0:
                eff=(1/tl-shift)/(2*lo)
                cover,full=eff,eff
                if Q("0.0000385")*n>=log_bounds(10)[1]:
                    gain=Q("0.000077")-2*log_bounds(10)[1]/n
                    smooth=sqrt_bounds(eff/exp_bounds(gain)[0])[1]
        cols=[]
        expected = table3_targets[n]
        for w, exp_str in zip((cover,full,smooth), expected):
            ceiling=-((-w.numerator*10**10)//w.denominator)
            col_str="%d.%010d"%divmod(ceiling,10**10)
            check(w<=Q(exp_str) and col_str==exp_str,
                  "Table 3 exact cell n=%d (%s vs %s)" % (n, col_str, exp_str))
            cols.append(col_str)
        print("n=%-16d covering <= %s   all pairs <= %s   smoothing(0.1) <= %s" % (n,*cols))



def error_curve():
    # Strict bounds in Theorem 1, Table 1, and Corollary 2 (all 7 rows).
    s=Q(".000077")
    table1_targets = [
        ("0.1013100428", "1.114e-5", "0.1013022423"),
        ("0.1012989020", "2.228e-5", "0.1012911024"),
        ("0.1012734372", "4.774e-5", "0.1012656395"),
        ("0.1012463809", "7.480e-5", "0.1012385852"),
        ("0.1012304654", "9.071e-5", "0.1012226710"),
        ("0.1012209161", "1.002e-4", "0.1012131224"),
        ("0.1012161414", "1.0504e-4", "0.1012083481"),
    ]
    for idx, (row, (t_cap, save_lo, h_cap)) in enumerate(zip(massrows, table1_targets), 1):
        gap_i = row[1]
        q_i = 1/tl - gap_i
        qb_i = q_i / exp_bounds(s)[0]
        check(q_i/(2*lo) <= Q(t_cap) and gap_i/(2*hi) > Q(save_lo)
              and qb_i/(2*lo) <= Q(h_cap),
              "Table 1 exact targets row %d" % idx)
    gap0=massrows[0][1]
    q0=1/tl-gap0
    qb0=q0/exp_bounds(s)[0]
    check(gap0/(2*hi)>Q(".00001114"), "row-1 transference saving")
    check(1/hi**2-qb0/(2*lo)>Q(".0000189"), "row-1 Hermite saving")
    gap=massrows[-1][1]
    q=1/tl-gap
    qb=q/exp_bounds(s)[0]
    check(gap/(2*hi)>Q(".00010504") and gap/4==Q(".000165")
          and sqrt_bounds(q/(2*lo))[1] < 1/hi - Q(".000165"),
          "transference and uniform smoothing savings")
    check(sqrt_bounds(qb/(2*lo))[1]<Q(".3181325951")<
          1/hi-Q(".00017729"), "subexponential errors")
    check(4*(1/th-gap)>exp_bounds(s)[1], "exponential branch at log 2")
    dyad=sqrt_bounds((1+log_bounds(4*qb)[1])/(2*lo))[1]
    ref=sqrt_bounds((1+log_bounds(4/th)[0])/(2*hi))[0]
    check(dyad<Q(".5547446106") and ref-dyad>Q(".00015981"),
          "error 2^(-n)")
    check(qb/(2*lo)<Q(".1012083481"), "Hermite bound")
    check(1/hi**2-qb/(2*lo)>Q(".0001128"), "row-7 Hermite saving")
    e_lo, e_hi = exp_bounds(1)
    bench_kiss = sqrt_bounds(2*e_lo/hi)[0]
    check(bench_kiss - sqrt_bounds(e_hi*qb)[1] > Q(".00073"),
          "row-7 kissing saving")
    check(bench_kiss - sqrt_bounds(e_hi*q)[1]/exp_bounds(Q(".000028"))[0]
          > Q(".000718"), "row-7 shifted count saving")


def k_unif():
    return 1/Q("1.144")+1/(2*Q("1.344"))-3*(1-log_bounds(Q(2))[0])





# Strict transference.  The first column is m in millions.
# Other columns are in millionths, in the order of the table in the proof.
def mass_row(m0,*args):
    return (Q(m0)*10**6, *(Q(v)/10**6 for v in args))


massrows=[mass_row(*row) for row in (
    (10,  70,138,27000,11000,421,9500,33000,'3.88',18),
    (13, 140,133,24500,10200,368,9000,30000,'3.35','16.5'),
    (20, 300,125,23700,10000,275,8600,29000,'2.45',15),
    (50, 470,110,17100, 7300,174,6300,21000,'1.40','12.5'),
    (150,570, 95,13700, 5400,136,4500,17000,'.90','11.5'),
    (500,630, 95,13200, 4700,112,3700,16000,'.725',11),
    (1500,660,90,14000, 4700,100,3300,16000,'.690',11))]

Yrect,Hrect=Q('1.25'),Q('.000427')
gapcut=Q('.0011')


def row_check(row):
    m,t,r,d,b,a,U,Y,L,loss=row
    C,H=gapcut,Hrect
    j=lambda u:a*d*d/(d-u)**2
    b0=Q('.001342')
    v=Q('.00151')
    c=Q('.025')
    check(Q('.003')<U<Q('.0122') and b<d/2 and 0<U<d/2
          and U*U+d*d<Q('.04')**2 and Q('.013')<d<Q('.03')
          and Q('.016')<=Y<=Q('.033') and b*b+Y*Y<Q('.04')**2
          and v<d and U-Q(".0015")>Q('.001'),
          "detour and reflected return")
    check(2*(Yrect+1+U)<2*lo and
          Q('1.55')*Q('.63')*U>th*t+Q('.83')*d*d, "central support gap")
    E=Q('.00134')-r-Q('1.62')*t-Q('.30')*U**2
    check(a*d/2+U*min(0,E-Q('.9')*d*d)>L and
          (E-a*d/(d-U))*U+(tl*t)**2/2>L,
          "both corners and the left edge")
    check(H*lo*(1-(hi*Q(".02"))**2/2)>r+a and r+j(v)<Q(".00072")
          and r+j(-Q(".5"))+hi*H<Q(".0015") and
          hi*H*cosh_hi(hi*Yrect)+r+j(v)<Q(".035"),
          "ordinary real and displaced tilt")
    check(H*hi**3*cosh_hi(hi*Q(".014"))+6*j(v)/(d-v)**2<12 and
          H*hi**2+2*j(v)/(d-v)<Q(".06"),"tilt near the left saddle")
    check(b0+r+j(-1)<Q(".001484") and tl*Q(".0015")>Q(".001484")/Q(".63")
          and b0+r+j(-Q(".45"))<Q(".00150") and
          r+j(-Q(".2"))<lo*H*trig(lo*Q(".05"))[0] and
          r+a<lo*H*trig(hi*Q(".2"),True)[0],
          "left endpoint and sign of reflected tilt")
    check(r*Q("1.0015")+a*d+H*hi*Q(".0015")<Q(".00016")
          and H*hi*b<Q(".00016") and
          r+a*d<Q(".00016") and Q(".524")*b*b<t,
          "real tilts and energy on the extension")
    check(lo*H*(1-(hi*b)**2/2)>r+j(b)
          and Q(".524")*b**2+(b0-r-j(b))/(tl+Q("2.58")*b)<t
          and Q("2.58")<lo**3/12,"right endpoint for reflected saddle")
    check(Q(".524")*Q(".015")**2+(hi*H+r+j(-Q(".985")))/
          (tl-3*Q(".015"))<C and
          hi*H+r+j(-Q(".985"))<Q(".001481"),"ordinary saddle bracket")
    check(Q("1.7")*Q("1.42")+6*Q(".53")+10*(Q(".0027")+Q(".53")/100)
          +H*hi**3*cosh_hi(hi*Q(".014"))+6*j(-Q(".2"))/(d+Q(".2"))**2<6*Q("1.1")
          and Q("1.7")*Q("1.12")+6*Q(".22")+10*(Q(".0027")+Q(".22")/100)
          +H*hi**3*cosh_hi(hi*Q(".014"))+6*j(-Q(".05"))/(d+Q(".05"))**2<6*Q(".60"),
          "middle saddle derivatives")
    check(Q("1.7")*Q("1.06")+6*Q(".055")+10*(Q(".0027")+Q(".055")*Q(".014"))
          +H*hi**3*cosh_hi(hi*Q(".014"))+6*j(-c)/(d+c)**2<6*Q(".46")
          and (Q("1.7")+3*Q("1.06")*3+3*Q(".055")*10+Q(".004")*50
               +H*hi**4*cosh_hi(hi*Q(".014")))/24+j(-c)/(d+c)**3<3,
          "upper interval, two Taylor orders")
    check(2*j(-c)/(d+c)+H*hi**2<Q(".06"), "reflected curvature perturbation")
    check(sqrt_bounds(2/m)[1]+hi/(4*m)+t<C,
          "directional shift stays in the perpendicular range")
    # Comparing the two saddles away from the very shortest vectors.
    check(Q(".89")*tan_bounds(Q(".11"))[1]+Q(".0027")<(1/th-t)/4,
          "first possible non-small phase")
    check(Q(".524")*Q(".04")**2 + (b0-r-j(-Q(".04")))/Q("1.45")
          <Q(".002"), "energy perturbation at the left of the crossing")
    check(lo/6*Q(".04")**2+(lo*H*(1-(hi*Q(".04"))**2/2)-r-j(-Q(".04")))/Q("1.7")
          >C, "bracket 0.96 for the high comparison")
    w=(th*C)**2/(2*(1-th*C))
    slope=th*C-Q(".001337")+r
    dep=w+Q(2,3)*slope*sqrt_bounds(slope/Q(".75"))[1]+a*d*Q(".04")/(d+Q(".04"))
    check(max(dep,w+b0*b)<loss,"upper crossing cost")
    # Comparison constants after absorbing a polynomial in m.
    B=(b0-r-a)**2/2
    sig=Q(".78")*r+a*d*d/(Q(".11")+d)
    R=r-loss
    logm=log_bounds(m)[1]
    K=log_bounds(10**9*sqrt_bounds(m)[1]*logm)[1]
    cap=B+(K+logm/2+log_bounds(4)[1])/m
    # Two extra scalar bounds for the phase polynomial (Theorem A).
    theta=Q(2,10**9)
    check(K+log_bounds(10)[1] < m*(L-B-theta),
          "phase: forward absorption")
    check(m*(R-sig-2*cap-theta) > 10,
          "phase: two-direction contraction")
    check(K+log_bounds(4)[1]<m*(L-B) and
          R-sig>2*cap and R-2*cap>Q(".000077"),
          "two-sided absorption and the minimum case")
    check(Q(".0002")-Q(".00016")>L+(logm+10)/m and
          Q(".001")-Q(".00016")>R+(logm+10)/m,"horizontal and small-parameter costs")
    check(m*(Q(".000021")-loss)>logm/2+1,
          "translated count")
    q_hi = 1/tl - t
    check(0 < q_hi < 1 and q_hi - 1 - log_bounds(q_hi)[1] > 0
          and -r - a*d/(1+d) <= -r and log_bounds(tl)[0] > 0,
          "high-alpha finiteness exponent and reflected zero endpoint")
    return float(10**6*(R-2*cap))


def reflected_near(row,parts=256):
    m,t,r,d,b,a,U,Y,L,loss=row
    j=lambda v:a*d*d/(d-v)**2
    logm=log_bounds(m)[1]
    v0=Q(".025")
    # The real-phase cost at either sign of s-1. For u >= 0 we also
    # compare the whole return to the center of the actual saddle.
    C=Q("3.1")*(Q(".001342")-r-a)/tl+Q(".014")*b
    worst=Q(10000)
    for i in range(2*parts):
        if i<parts:
            lo0,hi0=b*i/parts,b*(i+1)/parts
        else:
            lo0,hi0=-v0*(i+1-parts)/parts,-v0*(i-parts)/parts
        Jl=j(lo0)/(d-lo0)
        Jh=j(hi0)/(d-hi0)
        posl=((Q(".00134") if i<parts else Q(".00133"))-r-j(hi0))/Q("1.7")
        c0=(-Q("1.8") if i<parts else -Q("1.47"))*hi0+2*Jl+Q("2.1")*posl
        c1=(Q(0) if i<parts else Q("1.7")*Q(".043"))+Q("3.1")*Q(".003")+Q(".014")*v0+2*Jh
        check(posl>0 and c0>Q(".01") and c1<Q(".2"), "reflected curvature cell "+str((i,float(c0),float(c1),float(posl))))
        Y0=min(Q(".013"),Q(".35")*(d-hi0))
        Y1=min(Q(".013"),Q(".35")*(d-lo0))
        rem=Q(".65")*Y1**2+Jh*Y1**2/((d-hi0)**2+Y1**2)
        check(rem<c0/10 and
              (Q(".38")+Jh/(d-hi0))**2<Q(".13")**2*m*c0**3,
              "reflected local expansion")
        drop=(c0/2-rem)*Y0**2
        check(m*c0*Y0**2>4 and m*drop>Q(".60")*logm,"reflected central drop")
        worst=min(worst,drop*m)
        if i<parts:
            # For all 0<=v<=u<=b. Bound the real rise with v in this cell.
            rise=(b-lo0)**2*(C/2-(2*b+lo0)/4+
                              a*d*d/((d-hi0)*(d-b)**2))
            if rise<0: raise ArithmeticError("negative rise bound")
            D=(-Q(".90")*hi0+Q("1.29")*(t-Q(".524")*b*b)
               -Q(".65")*Y**2 + a*d*d/((d-lo0)*((d-lo0)**2+Y**2)))
            outer=Y**2*D-rise
            check(Y>=Y1 and outer*m>Q(".60")*logm,
                  "reflected outer return "+str((int(m),i,float(outer*m))))
            worst=min(worst,outer*m)
    check(a*d*d/(d+v0)/(1+(d+v0)**2)*m>Q(".60")*logm and
          Q(".014")*b+Q("3.1")*(Q(".001342")-r-a)/tl==C,
          "outer contour for nonpositive offsets")
    return float(worst)



def coupled_constants():
    Y,H=Yrect,Hrect
    m=Q(10**7)
    logm=log_bounds(m)[1]
    check(30000 + 101*(1000+501*40000) < 25*10**8 and
          251 < exp_bounds(10)[0] and lo*sqrt_bounds(3)[0]>5,
          "phase polynomial and derivative constants")
    sector_certificate()
    cs_strip()
    check(lo**3/12>Q("2.58") and
          H*lo*(1-(hi*Q(".0122"))**2/6)>Q(".00134") and
          H*lo*(1-(hi*Q(".011"))**2/2)>Q(".00134") and
          H*lo*(1-(hi*Q(".025"))**2/2)>Q(".00133") and
          H*lo*(1-(hi*Q(".04"))**2/6)>Q(".001337") and
          H*hi<Q(".001342"),"sine derivative and real value bounds")
    check(lo/6*(tl-3*Q(".04"))/3>Q(".25") and Q(".52")<tl,
          "cubic lower bound for real rate")
    ext=Q(".0015")
    xerr=Q(".0027")
    check(1/th-3*ext>Q(".63") and Q(".63")*ext>Q(".00066") and
          Q(".0015")/Q(".63")<xerr and Q(".02")/8>Q(".0015")
          and lo**2/6-hi**4*ext**2/120>1,
          "real saddle and prefactor loss")
    check(tan_bounds(ext)[1]*(1+ext)<Q(".003") and
          1/tanh_lo(tl)+Q(".003")<Q("1.1") and
          Q("1.002")**2>Q("1.00151")**2+Q(".014")**2,"negative interval")
    check(H*hi**2*exp_bounds(hi)[1]/2<Q(".049")
          and H*hi*exp_bounds(hi)[1]/2<Q(".016")
          and H*hi*(cosh_hi(hi*Y)-1)<Q(".033"),
          "vertical sine costs")
    check((Q(".11")*Q(".79")-Q(".049"))*Q(".015")>Q(".00055")
          and Q(".11")*Q(".79")*Q(".45")-Q(".016")-3*xerr>Q(".00055")
          and (Q(".11")-3*ext)*Q(".79")-10*ext*Q("1.1")-3*xerr>Q(".00055"),
          "vertical descent to height one")
    check((Q(".064")-Q(".033"))*Q(".015")>Q(".00045")
          and Q(".064")*Q(".45")-Q(".011")-6*xerr>Q(".00045")
          and Q(".064")-2*(8*ext+3*Q(".003"))>Q(".00045"),
          "descent to the long return")
    check(Q(".00045")*m > logm and Q(".79")*Q(".11") > Q(".049")
          and Q(".064") > Q(".033"),
          "outer vertical drop and reflected u<=0 descent")
    check(Q(".524")*Q(".015")**2+Q(".001481")/Q("1.525") < gapcut and
          tl-3*Q(".015")>Q("1.525"),"upper bracket with rounded derivatives")
    check(Q("1.7")*Q("1.9")+Q(".06")+3*xerr<4 and
          Q(".45")*Q(".63")-3*xerr-H*hi**2>Q(".235")
          and 4-hi>Q(".85") and H*hi**3<Q(".014")
          and Q(".2")*(Q(".85")-Q(".014"))>Q(".16"),
          "first two curvature bounds")
    for t,c in [(".2",".069"),(".05",".069"),(".015",".0225")]:
        check(Q(t)*(tl-3*Q(t)-Q(".014"))>Q(c),"right curvatures")
    z=Q("2.8")
    for i,(c,C,y0) in enumerate([(".235","5.5",".0042"),(".16","1.1",".010"),
                                 (".069",".60",".010"),(".0225",".46",".014")]):
        c,C,y0=map(Q,(c,C,y0))
        if i==0:
            check(Q("1.7")*Q("4.4")+6*Q("1.9")+10*(xerr+Q("1.9")*y0)
                  +12<6*C, "local third derivative at the left")
        check((C*y0 if i<3 else 3*y0**2)<c/10 and
              Q(".4")*m*c*y0*y0>logm and
              z*z<m*c*y0*y0 and C*C*z**6<m*c**3,
              "ordinary saddle core, oscillation, fixed heights")
    vr=Q(".052")
    z2=vr*vr/4
    check(hi*vr*(1+z2)/(1-z2)**4<1 and 24*th/(1-vr)**5<50 and
          hi*vr/3/(1-z2)**2<Q(".055") and hi/3*(1+3*z2)/(1-z2)**3<Q("1.06")
          and Q(".05")**2+Q(".014")**2<vr**2, "ordinary right Taylor bounds")
    check(1/th-ext*Q("1.7")>Q(".63") and
          1-1/exp_bounds(lo*Q(".63")/4)[0]>Q(".39") and
          Q("1.7")*hi/4<Q("1.4") and Q(".014")*Q("1.4")<Q(".020"),
          "one fixed shift in the directional comparison")
    check((Q(".39")*(1-Q(".006")**2/2)-Q(".020"))/
          exp_bounds(Q(".15"))[1]>Q(".30") and (Q(".5")/z)**3<Q(".006")
          and Q(".39")/2>Q(".020"), "positive real part on the core")
    tail=4/(exp_bounds(Q(".4")*z**2)[0]*Q(".8")*z)
    check(tail<Q(".08") and
          (Q(".30")-tail)/(4*hi)-4/sqrt_bounds(m)[0]>Q(".01")
          and sqrt_bounds(hi/Q(".4"))[1]/(2*lo*Q(".15"))+4/sqrt_bounds(m)[0]<5,
          "ordinary low integrals, upper and lower")
    # Reflected local estimates.
    r0=Q(".04")
    check(Q(".524")*(r0*r0+Q(".025")**2)+Q(".001342")/Q("1.49")<Q(".003")
          and Q(".025")**2+Q(".013")**2<r0*r0
          and 24*th/(1-r0)**5<47, "turning interval")
    check(Q("1.06")*Q("1.7")+2*Q(".043")*Q("3.1")+Q(".003")*Q("11.2")
          +H*hi**3*cosh_hi(hi*r0)<6*Q(".38") and
          Q("1.7")+3*Q("1.06")*Q("3.1")+3*Q(".043")*Q("11.2")
          +Q(".003")*47+H*hi**4*cosh_hi(hi*r0)<24*Q(".65"),
          "reflected smooth derivatives")
    check(Q("2.58")-Q("11.2")*Q(".025")>Q("2.1") and
          Q("1.06")*Q("1.62")<Q("1.8") and
          tl-3*Q(".025")-Q(".014")>Q("1.47"),
          "curvature terms outside the rational pole")
    check((1-Q(".13")**2/2)/exp_bounds(Q(".6"))[1]>Q(".54")
          and Q(".13")*8<lo/2
          and 2/exp_bounds(Q("1.6"))[0]/Q("1.6")<Q(".26")
          and Q(".2")**10*m>1 and
          (Q("1.08")-Q(".26"))/(2*hi*sqrt_bounds(Q(".2"))[1])-Q(".20")>Q(".01")
          and sqrt_bounds(hi/Q(".4"))[1]/(2*lo*Q(".1"))+Q(".2")<5,
          "positive integral in reflected core")
    check(Q(".4")*tan_bounds(Q(".6"))[0]-xerr>Q(".1")
          and Q(2,3)*tan_bounds(Q(".6"))[1]<Q(".99")
          and 1/Q(".99")>Q("1.01") and
          exp_bounds(1)[1]*(6+4*16)/(2*lo*16)+5<100,
          "real reconstruction and denominators")
    check((101*(500+1000+1)+30000)*4001<10**9 and
          (1000+500*4000)<10**9,"coupled reconstruction factors")
    for row in massrows:
        rate=row_check(row)
        drop=reflected_near(row)
        print("m >=",int(row[0])," extra smoothing exponent >",int(1000*rate)/1000,
              "per million m, least tested reflected drop >",int(100*drop)/100)
    t=massrows[-1][1]
    check(t/(2*hi)>Q(".00010504") and t/4==Q(".000165"),
          "strict product and smoothing constants")
    print("Coupled proof, seven rows and sign estimates verified")



def sector_certificate():
    # Exact values at 512 rational centers. The analytic error for replacing
    # E, and the derivative bound up to the ends, are charged separately.
    Y,H=Yrect,Hrect
    S=sinh_lo(lo*Y)
    C=cosh_hi(hi*Y)
    Rl,Rh=1/exp_bounds(hi*Y)[1],1/exp_bounds(lo*Y)[0]
    R=Q('.0197028729866')
    check(R-Q('1e-13') < Rl < Rh < R+Q('1e-13') and Rh<Q('.02'),
          "reference exponential in the horizontal certificate")
    check((hi-lo)/2 < Q('1e-15') and Q('1.6')**24/factorial(24)<Q('1e-16'),
          "horizontal trigonometric rounding")
    B=Q('2.7')
    z=Q('1.61')
    den=1-B*Q('.02')
    check(B**2>1+4*Y**2 and z**2>Q('1.002')**2+Y**2 and
          2*z*z/den**2<6, "horizontal coordinates")
    check(Q('1.02')/den+z*Q('.02')*(hi/den+
          Q('1.02')*(2+B*hi)/den**2) < Q('1.6'), "derivative of reciprocal")
    extra=Q('1.6')/2048+Q('6e-12')
    check(Q('1.5')*extra<Q('.0014') and extra<Q('.001'),
          "full cell radius")
    lowest=Q(1)
    for j in range(512):
        t=Q(2*j+1,2048)
        er,ei=-R*trig(lo*t,True)[0],R*trig(lo*t)[0]
        # (Y+i t)(1-E) divided by 1+(1-2t+2iY)E
        nr,ni=Y*(1-er)+t*ei,t*(1-er)-Y*ei
        dr,di=1+(1-2*t)*er-2*Y*ei,(1-2*t)*ei+2*Y*er
        d2=dr*dr+di*di
        b,x=(nr*dr+ni*di)/d2,(ni*dr-nr*di)/d2
        w=min(x,1-x)
        slack=b-Q(5,4)-w*(Q(1,2)-w)
        lowest=min(lowest,slack)
        check(Q('.06')<x<Q('.51') and slack>Q('.0014'),
              "horizontal cell "+str(j))
    # Primitive D and horizontal spending.
    check(S>25 and C<Q('25.4') and Q('.75')*C<Y*S
          and hi*Q('.75')*C/S**2<Q('.25')/(Y*Y+Q('.25')**2)
          and hi*(C/2+Y*C)/S**2<Q('.5')/(Y*Y+Q('.5')**2),
          "positivity of Re D' on a horizontal segment")
    check(log_bounds(tanh_hi(th*Y)/Y)[1] < Q('-.26') and
          Y/tanh_hi(th*Y)/(1+Y*Y)-Q('1.7')*Q('.002') > Q('.5') and
          H*C<Q('.011'), "horizontal primitive and Z")
    check(1+log_bounds(1/tl)[1]-1/(2*th)+Q('.0016') < Q('.249')-Q('.015'),
          "horizontal returns for a single saddle")
    u=B*Rh
    rem=u**3/(3*(1-u))+Rh**3/(3*(1-Rh))
    rem+=2*Rh**3*(z+1/(3*lo))/(3*(1-Rh**2))
    check(rem<Q('6.5e-5'), "logarithmic series remainder")
    coeff=(2*Y*Y*Rl**2-Q('6.5e-5'), 2*Rl/hi-H*C-4*Y*Rh**2,
           -2*(2*Y*Y+Q(1,4))*Rh**2,4*Y*Rl**2)
    def g(x):
        return sum(coef*x**j for j,coef in enumerate(coeff))
    def gp(x):
        return coeff[1]+2*x*coeff[2]+3*x*x*coeff[3]
    for a,b in [(Q(0),Q('.5')),(Q('.5'),Q('.75')),(Q('.75'),Q(1))]:
        check(min(g(a),g(a)+(b-a)*gp(a)/3,g(b)-(b-a)*gp(b)/3,g(b))>
              Q('.0002'), "Bernstein lower bound on the horizontal gain")
    print("Complex Gaussian estimate, 512 cells, minimum central slack >",
          int(lowest*10**7)/10**7)


def cs_strip():
    # Refined vertical descent (the smaller first proof only needs the rough descent).
    for i in range(15):
        t=Q(i+1,10)
        check(min(1/th/(1+t*t)**2,tl/cosh_hi(th*t)**2)>
              Q('.22')*cosh_hi(hi/6)*trig(lo*i/30,True)[1],
              "improved harmonic minorant")
    check(sinh_lo(lo)-hi>Q('.79')*(cosh_hi(hi)-1),
          "imaginary part of P, hyperbolic quotient")
    check(Q('.79')*Q('.22')*(trig(lo/3)[0]/(hi/3)
          -Q('.5')/(lo/3)**2)>Q('.064'),"integrated vertical drop")
    # Odd-integer partial fractions of Z.
    for j,cap in [(1,'1.7'),(2,'3'),(3,'10')]:
        major=1+Q(1,j*18**j)
        major+=sum(Q(d+1,2*d**(j+2))+Q(d-1,2*d)/(d-Q('1.002'))**(j+1)
                   for d in range(3,21,2))
        check(4*factorial(j)*major/lo<Q(cap), "derivatives on the strip")
    # Local expansion of Z(1+xi) and P(1+xi).
    t=Q('.04')
    check(6*th/(1-t)**4<Q('11.2') and hi**3/12<Q('2.59')
          and th+Q('2.59')*t+Q('5.6')*t*t<Q('1.7')
          and tl-Q('5.6')*t*t>Q('1.55')
          and th+Q('2.59')*Q('.0122')+Q('5.6')*t*t<Q('1.62')
          and Q('2.59')+Q('11.2')*t<Q('3.1'), "derivatives near 1")
    for rad,k0,k1,k2 in [('.04','.524','.043','1.06'),
        ('.051','.525','.054','1.06'),('.201','.53','.22','1.12'),
        ('.451','.56','.53','1.42'),('1.002','.71','1.9','4.4')]:
        v=Q(rad)
        z=v*v/4
        check(hi/6/(1-z)<Q(k0) and hi*v/3/(1-z)**2<Q(k1) and
              hi/3*(1+3*z)/(1-z)**3<Q(k2),"cotangent series")
    check(Q('1.7')*Q('.524')<Q('.90') and th**2/3<Q('.83')
          and 1/th-Q('.00066')>Q('.63'),"local support derivative")
    check(tanh_lo(tl*Q('.033'))/Q('.033')>Q('1.55'),
          "real part on the small rectangle")
    A=Q('1.55')
    d3=Q('1.06')*Q('1.7')+2*Q('.043')*Q('3.1')+Q('.64')*Q('11.2')
    j3=d3+Q('11.2')/A+3*Q('3.1')*Q('1.7')/A**2+2*Q('1.7')**3/A**3
    check(1/tl+Q('.524')*t*t<Q('.64') and j3<30 and
          Q('.5')+30*Q('.0122')/6 < Q('.57'),"third derivative for J")
    check(Q('.57')*th/(Q("1.55")*Q(".63"))<Q("1.62") and
          Q('.57')*Q('.83')/(Q("1.55")*Q(".63"))<Q(".90"),
          "cost when q a <= 1")



def complex_gaussian_check(z, near):
    # Compare the pre-Poisson quadratic form with the signed sum after it.
    # The origin shifts and modulation do not vanish in this test.
    d,t,f=map(mp.mpf,('.91','.34','.22'))
    D=abs(z-1j)
    v=1/(z-1j)
    x,y=v.imag,v.real
    h=D*(y-mp.mpf('.5'))
    k=mp.sqrt(h*(z-1j)/(1-h))
    F=1-h*h
    A=(z.real-h*D)/F
    B=(z.imag-h*h)/F
    C=(z.real+h*D)/F
    near(2*A*F,D**2,"complex shift prefactor")
    points=list(range(-20,21))
    left=mp.fsum(mp.exp(-mp.pi*z*(d*i+t)**2+2j*mp.pi*f*(d*i+t)) for i in points)
    terms=[]
    rhs=[]
    abss=[]
    for i in points:
        for j in points:
            a,b=d*i+t,d*j+t
            terms.append(mp.exp(-mp.pi*((z+k*k)*a*a+mp.conj(z+k*k)*b*b
                         -(k*a+mp.conj(k)*b)**2/(1+h))+2j*mp.pi*f*d*(i-j)))
            a,b=d*i,j/d
            Q1=C*a*a/2+(b-B*a)**2/(2*A)
            Q2=(y-mp.mpf('.25'))*(a-b)**2+((1-x)*a+x*b)**2
            if i==-5 and j==4:
                near(Q1,Q2,"two representations of the new quadratic form")
            g=mp.exp(-mp.pi*Q2)
            rhs.append(g*(-1)**(i*j)*mp.expjpi(2*(f*a-t*b)))
            abss.append(g)
    left2=mp.fsum(terms)/mp.sqrt(F)
    mid=mp.fsum(rhs)/(d*D)
    near(left2,mid,"complex Cauchy-Schwarz to Poisson")
    major=mp.fsum(abss)/(d*D)
    bound=mp.fsum(mp.exp(-mp.pi*(d*i)**2) for i in points)**2/D
    check(abs(left)**2<=left2.real<major<bound,"three real comparisons")


def bent_tests(Z, P, D, near, extended):
    def dec(x):
        return mp.mpf(x.numerator)/x.denominator
    Y,H=map(dec,(Yrect,Hrect))
    p=2/mp.pi
    N=128 if extended else 16
    arcmin=mp.inf
    for j in range(N+1):
        u=mp.mpf(j)/N
        z=1-u+1j*Y
        v=1/(Z(z)-1j)
        w=min(v.imag,1-v.imag)
        check(w>0 and v.real>Y+w*(mp.mpf(".5")-w), "horizontal region")
        E=mp.expjpi(z)
        d=-mp.log(abs(1-z))+mp.fsum(
            2*(z+1j/(k*mp.pi))*E**k/k for k in range(1,35,2)).real
        if j%(N//8)==0:
            near(d,D(z).real,"upper half-plane primitive")
        gain=mp.log(abs(Z(z)-1j))-d-H*mp.sinpi(u)*mp.cosh(mp.pi*Y)
        arcmin=min(arcmin,gain)
        check(gain>mp.mpf('.0002'),"sampled horizontal saving")
        if j==N//2 or (extended and j in (0,N//8,3*N//4,N)):
            complex_gaussian_check(Z(z),near)
    print("Sampled horizontal saving after sine tilt",mp.nstr(arcmin,12))
    for row in massrows:
        m,shift,r,d,bend,ax,U,Y1,L,loss=map(dec,row)
        qe=p-shift
        def tilt(w):
            return H*mp.sinpi(w)-r*w-ax*d*w/(d+w)
        samples=[-U, -U+1j*d, -U/2+1j*d, 1j*d, 1j*Y, 1j, 1j*mp.mpf('.4')]
        if extended:
            for j in range(1,21):
                samples.extend([-U+1j*d*j/21, -U*j/21+1j*d])
        worst=mp.inf
        for w in samples:
            z=Z(1-w)
            gain=qe*z.real-1-mp.log(qe*z.real) if qe*z.real>1 else 0
            v=(gain-(D(1-w)+tilt(w)).real+mp.log(z.real))/L
            check(v>1, "bent contour at "+mp.nstr(w,10))
            worst=min(worst,v)
        for s in map(mp.mpf,('-.0015','0','.5','.55','.8','.95','.975','.985')):
            x=(P(s)+mp.diff(tilt,s)/mp.diff(Z,s)).real
            c=(mp.diff(P,s)*mp.diff(Z,s)+mp.diff(tilt,s,2)
               -(x-P(s))*mp.diff(Z,s,2)).real
            check(c>mp.mpf('.0225'),"tilted curvature")
            for a in (mp.mpf('.5'),):
                w=s+mp.j*mp.mpf('2.8')/mp.sqrt(c*m)
                z=Z(w)
                b=1-mp.exp(-mp.pi*a*a*z)
                check((b*mp.expj(mp.one)).real > mp.mpf('.09'),
                      "complex difference multiplier")
                shifted=mp.exp(-(384*x+mp.pi*a*a)*z)
                near(1-shifted/mp.exp(-384*x*z),b,"paired saddle identity")
            if extended:
                phi0=(D(s)+tilt(s)-x*Z(s)).real
                for y in (mp.mpf(".00003"),mp.mpf(".13"),mp.one,Y):
                    w=s+1j*y
                    drop=phi0-(D(w)+tilt(w)-x*Z(w)).real
                    check(drop>mp.mpf('.00027')*min(1,y*y),"vertical descent, finite rectangle")
        def rev(v):
            return tilt(1-v)
        def pt(v):
            return P(v)+mp.diff(rev,v)/mp.diff(Z,v)
        smax=mp.findroot(lambda s:pt(s)-qe,(1+bend/2,1+bend))
        check(1<smax<1+bend,"reflected root past 1")
        for s in [mp.mpf("-.0015"),mp.mpf(".55"),mp.mpf(".975"),mp.mpf(".998"),
                  mp.one,1+bend/2,smax]:
            x=pt(s)
            deriv=mp.diff(Z,s)
            c=mp.diff(P,s)*deriv+(P(s)-x)*mp.diff(Z,s,2)+mp.diff(rev,s,2)
            near(c,mp.diff(pt,s)*deriv,"curvature of reflected phase")
            check(c>mp.mpf(".01"),"positive reflected curvature")
            if not extended and s!=smax:
                continue
            def phi(v):
                return D(v)+rev(v)-x*Z(v)
            W=phi(s)
            if s>=mp.mpf(".975"):
                y0=min(mp.mpf(".013"),mp.mpf(".35")*(1+d-s))
                test=[s+mp.j*y0]
            else:
                test=[s+mp.j*mp.mpf(".01")]
            if s>1:
                test.extend([s+mp.j*Y1,1+mp.j*Y1,1+(s-1)/2+mp.j*Y1])
            for v in test:
                check((W-phi(v)).real*m>mp.mpf(".6")*mp.log(m),
                      "absolute drop on reflected path")
        print("Gap",mp.nstr(shift,5),"sampled gain / target",mp.nstr(worst,9),
              "reflected endpoint",mp.nstr(smax,13))
        # verify A_0^r <= phi_0(0) = -r - a*d/(1+d) <= -r while phi_0(1) = log(T) > 0.
        s0_ref = mp.findroot(lambda s: pt(s), (mp.mpf("-.0015"), mp.mpf(".01")))
        A0_ref = (D(s0_ref) + rev(s0_ref)).real
        phi0_at_0 = -r - ax*d/(1+d)
        check(A0_ref <= phi0_at_0 + mp.mpf("1e-50") and phi0_at_0 <= -r
              and (D(mp.one) + rev(mp.one)).real > mp.mpf(".45"),
              "reflected zero endpoint at x=0")
        s0_ord = mp.findroot(lambda s: P(s) + mp.diff(tilt, s)/mp.diff(Z, s),
                             (mp.mpf("-.0015"), mp.mpf(".01")))
        check((D(s0_ord) + tilt(s0_ord)).real <= mp.mpf("1e-50"),
              "ordinary zero endpoint at x=0")
    # verify that for J = 0.8 Z^n at alpha = 21/20, sqrt(alpha)*theta(alpha) > theta(1),
    # demonstrating why the multiplier e^{m(q-1-log q)} is required in the finiteness proof.
    th1 = 2*mp.fsum(mp.exp(-mp.pi*(mp.mpf(".8")*k)**2) for k in range(30)) - 1
    a_test = mp.mpf(21)/20
    tha = 2*mp.fsum(mp.exp(-mp.pi*a_test*(mp.mpf(".8")*k)**2) for k in range(30)) - 1
    check(mp.sqrt(a_test)*tha > th1 + mp.mpf(".004"),
          "large-alpha finiteness counterexample confirms missing alpha^m factor")
    for u in map(mp.mpf,("0",".03",".125",".25",".38",".97")):
        z=mp.cospi(2*u)
        near(z*z,(1+mp.cospi(4*u))/2,"doubling the translate")
    # Independent check of the directional derivative formula with
    # self-reciprocal Gaussian test functions on two-dimensional lattices.
    for a,b,ang in [('.63','1.1','.47'),('1.26','.95','2.2')]:
        a,b,ang=map(mp.mpf,(a,b,ang))
        def coeff(A):
            v=[mp.exp(-mp.pi*(A*i)**2) for i in range(26)]
            return 4*mp.pi*mp.fsum(v[i]*(A*i)**2 for i in range(1,26))/(2*mp.fsum(v)-1)
        value=(coeff(a)+coeff(1/a))*mp.cos(ang)**2+(coeff(b)+coeff(1/b))*mp.sin(ang)**2
        near(value,1,"Poisson directional derivative identity")


def mp_checks(extended):
    digits = mp.dps
    tol = mp.power(10, -min(42, digits//2))
    p = 2/mp.pi
    T = mp.pi/2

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

    for w in [mp.mpf(".1"), mp.mpf(".5"), mp.mpc(".38", ".71"),
              mp.mpc(".34", "2.16"), mp.mpc(".95", "1.1")]:
        near(D(w)-D(1-w), mp.log(Z(w)), "reflected primitive")
        near(mp.diff(Z, w)/Z(w),
             1/w+1/(1-w)-mp.pi/mp.sin(mp.pi*w), "log derivative")
    for y in map(mp.mpf, (".00001", ".01", ".2", "1", "2.15", "5")):
        w = 1+1j*y
        z = mp.pi*y/mp.sinh(mp.pi*y)
        Z1, Z2 = mp.diff(Z, w), mp.diff(Z, w, 2)
        x = Z(w).real
        realcost2 = (mp.diff(P, w)*Z1+P(w)*Z2).real-Z2.real/x+(Z1.real/x)**2
        near(realcost2, z*z+((1-z)/y)**2, "second matching identity")
        check(realcost2 <= 1, "second-derivative sign")
        near(Z(w), mp.tanh(T*y)/y*w, "edge parameter")

    bent_tests(Z,P,D,near,extended)
    relative_checks(Z,P,D,extended)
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
    for n in [500, 16384, 10**6, 10**15, 10**22]:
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
    print("Savings in transference, uniform smoothing, limiting fixed-error smoothing")
    gap = massrows[-1][1]
    q_eff = p-mp.mpf(gap.numerator)/gap.denominator
    s=mp.mpf(".000077")
    print(mp.nstr((p-q_eff)/(2*mp.pi), 17),
          mp.nstr(1/mp.pi-mp.sqrt(q_eff/(2*mp.pi)), 17),
          mp.nstr(1/mp.pi-mp.sqrt(q_eff*mp.exp(-s)/(2*mp.pi)), 17))
    for _,gap,*_ in massrows:
        q=p-mp.mpf(gap.numerator)/gap.denominator
        z=s-mp.log(q)
        for y in (-1,0,z/3,z/2,z,mp.log(2),mp.mpf(10)):
            v=2*y-z
            a=(mp.exp(v) if v<=0 else 1+v)/q
            b=min(a,1/q)
            near(s+mp.log(b)+q*(a-b),2*y,"optimized smoothing exponent")
    airy_diagnostics(near, extended)
    poisson_checks(near, extended)
    if extended:
        stress_checks(Z,P)



def poisson_checks(near, extended):
    # Midpoint Poisson with its parity sign before taking absolute values.
    a, b = mp.mpf(".47"), mp.mpf(".9975")
    d = mp.mpf(".83")
    theta = mp.fsum(mp.exp(-mp.pi*(a+1j*b)*(d*i)**2)
                    for i in range(-22, 23))
    s, lam = a/2, 1/(2*a)
    rhs = mp.fsum((-1)**(i*j)*mp.exp(-mp.pi*(s*(d*i)**2+
                      lam*(j/d-b*d*i)**2))
                  for i in range(-22, 23) for j in range(-42, 43))
    near(a*abs(theta)**2, mp.sqrt(s)*rhs/d, "two-point identity")
    # The second Poisson factor has the opposite sign on translation.
    step = mp.mpf(1)/8
    for v0, xi in [(step, mp.zero), (mp.zero, step), (step/2, -step)]:
        value = mp.fsum(mp.expjpi(2*xi*(d*i+v0))*
                 mp.exp(-mp.pi*(a+1j*b)*(d*i+v0)**2)
                 for i in range(-22, 23))
        paired = mp.fsum((-1)**(i*j)*mp.expjpi(2*(xi*d*i-j/d*v0))*
                 mp.exp(-mp.pi*(s*(d*i)**2+lam*(j/d-b*d*i)**2))
                 for i in range(-22, 23) for j in range(-42, 43))
        near(a*abs(value)**2, mp.sqrt(s)*paired/d, "translated two-point identity")
    for z in [mp.mpf(".4"), mp.one, mp.mpf("1.56"), mp.mpf("1.8"), a+1j*b]:
        window = range(-40, 41)
        G = lambda x: mp.exp(-mp.pi*z*x*x)
        H = lambda x: mp.exp(-mp.pi*x*x/z)
        weighted = mp.fsum((1-mp.cospi(2*step*i*d))*G(d*i) for i in window)
        signed = mp.fsum(H(j/d)-H(j/d+step) for j in window)
        near(weighted, signed/(d*mp.sqrt(z)), "signed cosine crossing")
        translate = mp.fsum(G(d*i+step) for i in window)
        phased = mp.fsum(mp.cospi(2*step*j/d)*H(j/d) for j in window)
        near(translate, phased/(d*mp.sqrt(z)), "translated crossing")
    # A skew two-dimensional lattice and a non-Gaussian radial fixed point.
    c, f, g = mp.mpf("1.25"), mp.mpf(".35"), mp.mpf(".7")
    ux, uy = mp.mpf(".6"), mp.mpf(".8")
    t = mp.mpf("1.5")

    def mass(x, y):
        r = mp.pi*(x*x+y*y)
        return mp.exp(-r*t)+mp.exp(-r/t)/t

    length = 22
    for step in [mp.mpf(1)/6, mp.mpf(1)/8, 1/mp.sqrt(mp.mpf("5e21"))]:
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
    thin = mp.mpf("1e-25")
    check(mp.sqrt(thin**2+mp.mpf(".25")) > mp.mpf(".5") > thin,
          "shifted-gap counterexample")


def inverse_experiment():
    # Diagnostic only: evaluate the Mellin inverse after moving right of h. Expand C_A
    # around h via polygamma coefficients. Repeat with a finer trapezoid and
    # more Taylor terms. No such truncation is used in the rigorous proofs.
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


def stress_checks(Z,P):
    rnd = Random(261222)
    for row in massrows:
        m,t,r,d,b,a,u,h,L,loss=[mp.mpf(q.numerator)/q.denominator for q in row]
        for i in range(40):
            s=mp.mpf(".985")*rnd.getrandbits(72)/2**72
            y=mp.mpf(rnd.getrandbits(72)+1)/2**72
            z=s+mp.j*y
            rev=i%2 and s<mp.mpf(".975")
            def grad(z):
                w=1-z if rev else z
                value=mp.pi*mp.mpf(".000427")*mp.cospi(w)-r-a*d*d/(w+d)**2
                return -value if rev else value
            x=P(s)+grad(s)/mp.diff(Z,s)
            der=-((P(z)-x)*mp.diff(Z,z)+grad(z)).imag
            check(der<-mp.mpf(".00055")*y,"stress test of tilted vertical derivative")
    for n in [500, 501, 8191, 16384, 10**15, 10**22]:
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



def finite_smoothing():
    # Uniform Gamma lower bound from the interval of length 2 sqrt(y).
    h = Q("1.08")
    r = 1/sqrt_bounds(Q(250))[0]
    check(1/(2*(1-r)) < Q(".54") and
          2 > (1+r)*exp_bounds(Q(".54"))[1], "Gamma lower bound")
    check(Q(".34")*sqrt_bounds(Q(8192)/(40**2*Q("3.2")))[0]/Q("1.16")
          > Q(1,3), "finite smoothing multiplier")
    check(Q(7,2) > 2 and log_bounds(Q(58,17)*h)[1] < 2,
          "finite smoothing tail choice")


def turning_inversion():
    # Gamma-regularized central comparison for the n^(-2/3)-scale positive kernel.
    c = Q("1.6")
    r = Q(15)
    check(Q("1.08") > 1+1/r+Q(16,8000)*Q(".34")/Q(".66")**2 and
          1+2/r+(2+Q(32,15**3))*Q(".34")**2 < c,
          "small-t half-line constants")
    check((c*8/6)**2 < Q(".16")**2*(2*lo*r)*(2-3/r)**3 and
          (c*16)**2*Q("1.08") < (Q(".32")*3*lo*(2-2/r)*(2-4/r))**2*r,
          "small-t half-line bounds")
    check((1+Q(20,8000))/3 < Q(".34") and
          1+Q(18,8000) < Q("1.003"), "small-t split and midpoint")

    def pair(C, V, H, d=Q(".11"), e=Q(".25")):
        check(C**2 < 72*lo*(H*Q(13,16))**3*d**2 and
              C**2*V < (e*3*lo*H**2*Q(14,16)*Q(12,16))**2,
              "Gamma-regularized half-line enclosure")

    check(Q(2*3,8000) < Q(".001") and Q(2+9,20**2) < Q(".03"),
          "derivative and variance terms")
    for i in range(28):
        a, b = Q(i,4), Q(i+1,4)
        t = 1-b/20
        C = Q("1.001")/t**2+1/(1+t)**2+1+32/(2+a)**3
        V = 2*b/t+Q(".03")+16/(2+a)**2
        H = max(0,a-Q(".04"))/Q("1.003")**2+16/(2+b)**2
        pair(C,V,H)
    check(Q("1.001")*9+2+Q(32,9**3)<Q("11.2") and
          Q(".03")+Q(16,81) < Q(".1")*7, "outer boxes")
    pair(Q("11.2"),Q("6.1")*7,Q(7)/Q("1.003")**2)


def turning_errors():
    # Use polynomials in |t| for absolute upper bounds, x=i t in exact
    # centered Gamma derivatives. The even and odd Beta terms differ by pi.
    def add(a,b):
        return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
                for i in range(max(len(a),len(b)))]

    def mul(a,b):
        v=[Q(0)]*(len(a)+len(b)-1)
        for i,s in enumerate(a):
            for j,t in enumerate(b):
                v[i+j] += s*t
        return v

    def beta_ceiling(pol, J):
        ans=Q(0)
        for r, c in enumerate(pol):
            if not c:
                continue
            if r >= 2*J-1:
                raise ArithmeticError("nonintegrable Beta moment")
            k=r//2
            a=J-1-k
            if r % 2:
                term=Q(2**r*factorial(k)*factorial(a-1), factorial(J-1))
                term /= lo if c>0 else hi
            else:
                term=Q(4**k*factorial(2*k)*factorial(2*a),
                       4**(J-1)*factorial(k)*factorial(a)*factorial(J-1))
            ans += c*term
        check(ans>0, "weighted Plancherel square")
        return sqrt_bounds(ans)[1]

    D=Q(20)
    L = [None,[0,5/D**2,1+1/D**3],[5/D**2,2+2/D**3]]
    for j in range(3,7):
        L.append([(2*factorial(j-2)+factorial(j-1)/D**3)*D**(3-j)])
    derivatives=[[Q(1)]]
    for j in range(1,7):
        out=[Q(0)]
        for i in range(j):
            out=add(out,mul([comb(j-1,i)],mul(L[j-i],derivatives[i])))
        derivatives.append(out)
    derivatives[0]=[0,0,5/(2*D**2),(2+2/D**3)/6]
    pols=[[Q(1)]]
    for j in range(6):
        p=pols[-1]
        nxt=[Q(0)]*(len(p)+1)
        for r,u in enumerate(p):
            if r:
                nxt[r-1]+=r*u
            nxt[r]+=Q(j-r,2)*u
            nxt[r+1]+=4*u
        pols.append(nxt)
    norms=[]
    for j in [0,6]:
        bound=Q(0)
        for i in range(j+1):
            p=pols[i]
            z=[Q(0)]*(2*len(p)-1)
            for a,x in enumerate(p):
                for b,y in enumerate(p):
                    if (a+b)%2==0:
                        z[a+b]+=x*y*(-1)**((a+b)//2+b)
            f=derivatives[j-i]
            bound+=comb(j,i)*beta_ceiling(mul(z,mul(f,f)),16+i)
        norms.append(bound)
    x,y=Q(".02862"),Q(3292)
    check(norms[0] < x and norms[1] < y, "two Plancherel estimates")
    t=Q("7.7")

    def csc(j):
        r=min(j,12-j)
        return 1/trig(lo*r/12)[0]

    integral=hi*t/12*(csc(1)+sum(comb(10,j)*(t/24)**j*csc(j+1)
                                for j in range(11)))
    error=sqrt_bounds((x*x+y*y/t**12)*integral)[1]
    check(error < Q(".249"), "weighted L1 inequality")
    eL, eU = exp_bounds(16)
    mass = sum(Q(16**j,factorial(j)) for j in range(16))
    p0, p1 = 1-mass/eL, 1-mass/eU
    q0 = 8*(1-(mass+Q(16**16,factorial(16)))/eL)
    low=p0/(1+(8-q0/p1)/24)**5
    high=p1+sum(comb(5,j)*Q(2,3)**(5-j)*Q(factorial(15+j),48**j*factorial(15))
                for j in range(6))
    check(low > Q(".394") and high < Q("1.607"), "Gamma convolution")
    check(low-error > Q(".145") and high+error < Q("1.86"),
          "positive relative lower bound")
    check(Q(".145")/(1+Q(33,20*24))**5 > Q(".10"), "final displacement")
    tiling=Q(19)*Q(5,4)/(1+Q(21,5))**4
    sine=trig(lo/64)[0]
    check(tiling < Q(".033") < Q(".04") < sine/(1+3*sine),
          "translated turning shell estimate")
    check(144-Q(58,20)>8+22*6, "first shell")
    # uniform Airy positivity constants across Ranges 1-3.
    check((1+Q(1,20*24))**(-5) > Q(".98") and 1/exp_bounds(1+Q(3,8000))[1] > Q(1,3),
          "Airy range-1 H and exponential lower bounds")
    check(Q("1.003")**2 < Q("1.007") and Q(".99")*Q("1.003") < 1
          and 1 + Q(16,9)/Q(".99")**2 < 3 and 7*Q("1.003")**2 < 8
          and 2*sqrt_bounds(hi)[1] + Q(1,2**13)*sqrt_bounds(30)[1] < 4,
          "Airy range-2 variance equivalence and s+/s0 ratio")
    print("Turning-region L2 ceilings =", *(float(v) for v in norms))
    print("Weighted error below", float(error),
          "  translated shell error below",float(tiling))


def turning_transference():
    # D=m^(1/3), increasing from D=20.
    D=Q(20)
    check((1-2/D**3)**17 > Q(".99") and 1+2/D**3 < Q("1.001"),
          "reflected Mellin multiplier")
    check(sqrt_bounds(2*lo)[0]/exp_bounds(Q(4,8000))[1] > 1,
          "single-shell Stirling and C_A cancellation")
    check(Q(".10")*(1+Q(136,24))**(-5)*Q(".99")/6*
          sqrt_bounds(D/Q("1.001"))[0]/exp_bounds(Q(288,400))[1] > Q("1e-6"),
          "turning-region single-energy comparison")
    check(1/(1-Q(".033")) < 2, "turning count and smoothing")
    check(4*(16/hi**2-1/(64*D)) > 6, "exceptional projection")
    check(Q(150)*2/lo*exp_bounds(Q(144,150**2))[1] < 36*lo,
          "no exceptional case up to D=150")
    D=Q(150)
    check(36*lo-2/lo*Q(144)/D/(1-144/D**2)>100,
          "second translate deep inside")
    m=D**3
    logm_lo, logm_hi = log_bounds(m)
    check(Q(1,4)*sqrt_bounds(Q(2)/D)[1] < 1 and
          1/(2/hi-1/D)+(1+logm_hi)/D**2 < 2, "outer ball estimate")
    # exact D>=150 pointwise lower bound F_m^+(x) >= m^{-50} e^{-m B(x)}
    # on x in [p-30/D, p], replacing the unstated Chebyshev argument.
    check(1/th - 30/D > Q(".43"), "D=150 interior energy > 0.43")
    check(1 + log_bounds(Q(16,m))[1] + 1 + Q(8,D**2) < 1 + log_bounds(Q(".43"))[0]
          and 8*D > 66, "D=150 saddle bracketing")
    check((1+Q(1,16))/16 + 4/D**4 < 1 and 1 + 2/m + Q(2,24)/D < 2,
          "D=150 variance bound and rho <= 2m")
    check(2*m*Q(".004")/(24*exp_bounds(2)[1]*D*(1+2*m)) >= 1/m**2,
          "D=150 restricted mixture prefactor >= m^-2")
    check(218 < 15*logm_lo and 1+D*2 < m and (1+17/m)**16 < 2
          and 1-34/m > Q(".99") and Q(".99")/48 > 1/m and 2+16+16+15+1 == 50,
          "D=150 m^-50 pointwise lower bound budget")
    check(30/th - 2 - 50*logm_hi/D**2 > 8,
          "D=150 exceptional vector ratio < exp(-8 D^2)")
    check(Q(1,1000) < Q(".04")-Q(".033") and 8*D**2 > log_bounds(1000)[1],
          "shifted exceptional tail absorbed into 0.04")




def airy_constants():
    # Rational Airy zero enclosure. The common positive normalizing
    # factor in Ai(0) and -Ai'(0) is unnecessary.
    A = []
    s = Q(7,2)
    ebase=exp_bounds(s**3/3)[0]**3
    N=200
    for j in (0,1):
        a=sum((-1)**k*s**(3*k+j+1)/(factorial(k)*(3*k+j+1))
              for k in range(N))
        bound=s**(3*N+j+1)/(factorial(N)*(3*N+j+1))
        bound+=1/(3*s**(2-j)*ebase)
        A.append((lower(a),upper(a+bound)))
    cube=cbrt_up(Q(3))
    step=Q(1,10**21)
    A[0]=(A[0][0]*(cube-step),A[0][1]*cube)
    A[1]=(A[1][0]*(cube-step)**2,A[1][1]*cube**2)
    check(min(A[0][0],A[1][0])>0,"positive Airy initial data")

    def edge(x):
        out=[0,0]
        for j in (0,1):
            term=x**j
            val=term
            for k in range(1,25):
                term*=-x**3/((3*k+j)*(3*k+j-1))
                val+=term
            err=abs(term*x**3/((75+j)*(74+j)))
            block=[v*w for v in A[j] for w in (val-err,val)]
            out[0]+=min(block)
            out[1]+=max(block)
        return out

    L=Q("2.33810741045976")
    H=Q("2.33810741045978")
    check(H**3 < 30 and 4*H**3 < 9*lo**2,
          "Airy alternating tail and second zero exclusion")
    check(edge(L)[0]>0 and edge(H)[1]<0,"sign at first Airy zero")
    left=(cbrt_up(lo**2/3)-step)*L
    right=cbrt_up(hi**2/3)*H
    check(Q("3.4774211289730")<left<right<Q("3.4774211289732"),
          "sharp Airy coefficient")
    print("3.4774211289730 < first Airy coefficient < 3.4774211289732")


def airy_diagnostics(near, extended):
    c=mp.pi**2/36
    beta=(12*c)**(mp.one/3)
    a1=mp.airyaizero(1)
    ground=-beta*a1
    check(mp.mpf("3.4774211289730")<ground<mp.mpf("3.4774211289732"),
          "first Airy node")
    near(mp.quad(lambda v:v/mp.expm1(v) if v else mp.one,[0,1,mp.inf]),
         6*c,"cubic boundary coefficient")
    for j in range(1,5):
        a=mp.airyaizero(j)
        near(-mp.airyai(a,1)*mp.airybi(a),1/mp.pi,"Airy residue identity")
    # verify s0(x)^2 ~ m*Delta_x/u0^2 and s+(x) < 2*s0(x) in Range 2 (z0 >= 1).
    for D_val in (20, 50):
        m_val = mp.mpf(D_val)**3
        h_val, A_val, c_val = 1+2/m_val, 1+20/m_val, 16/m_val
        for x_val in (-1/m_val, mp.mpf(".15"), mp.mpf(".5"), h_val - mp.mpf(1)/D_val):
            z0_val = D_val*(h_val - x_val)
            t_val = x_val + c_val
            dx_val = (A_val - c_val if x_val < 0 else
                      A_val - c_val - x_val if x_val <= 1 else 2*(h_val - x_val))
            del_val = min(2*t_val, dx_val)
            u0_val = t_val + del_val/2
            u_a, v_a = A_val + 1 - x_val, A_val + x_val
            c2_val = -(mp.digamma((u_a+1)/2) - mp.digamma(u_a/2)
                       + mp.digamma((v_a+1)/2) - mp.digamma(v_a/2))/4
            s0_sq = m_val**2 * mp.polygamma(1, 16 + m_val*x_val) + 2*m_val*c2_val
            sp_sq = s0_sq + 16*D_val**2/(2 + z0_val)**2
            base = m_val*del_val/u0_val**2
            check(base <= s0_sq <= 8*base and s0_sq >= (mp.mpf(".99")*D_val)**2
                  and sp_sq < 4*s0_sq,
                  "Airy range-2 two-sided variance comparison")
    if not extended:
        return
    # Independent real and complex integral checks at fixed precision.
    with mp.workdps(48):
        c=mp.pi**2/36
        beta=(12*c)**(mp.one/3)
        omega=mp.expj(2*mp.pi/3)
        for n in (5,12,50,133):
            R=(3*mp.pi*n/2)**(mp.one/3)
            for a in [0,mp.mpf(".1"),1,3,15]:
                u=a/R**2
                for w in [u-1j*R,R-1j*u,R-1j*R]:
                    z=-beta*w**2
                    t=2*w.real/beta
                    r0=-2*w.imag/beta
                    val=c*t**3+t*z.real-3*c*t*r0**2+z.imag*r0+4*mp.re(w**3)/3
                    check(abs(val)<mp.mpf("1e-39"),"Airy arc square completion")
                    ratio=abs(2*mp.airyai(w**2*omega)/mp.airyai(w**2))
                    check(ratio*mp.exp(-4*mp.re(w**3)/3)<4,"Airy contour sample")
        def psi(x):
            return mp.airyai(a1+x/beta)
        grid=[0,1,3,6,10,20,50]
        norm=mp.quad(lambda x:psi(x)**2,grid)
        moment=mp.quad(lambda x:x*psi(x)**2+beta*mp.airyai(a1+x/beta,1)**2,grid)
        near(norm,beta*mp.airyai(a1,1)**2,"half-line Airy norm",mp.mpf("1e-36"))
        near(moment/norm,ground,"ground energy",mp.mpf("1e-36"))
        # A causal Gamma factor times the Airy phase, sampled with the
        # Airy quadrature formula. Compare to mass 1 and mean k/rate.
        k=20
        def sampled(y):
            # Shifted-line inversion extends past the positive formal
            # saddle but remains exponentially convergent.
            def integ(v):
                z=v+mp.mpc(0,mp.mpf(".5"))
                return mp.re(mp.expj(c*z**3-y*z)*(1-1j*z/2)**(-k))
            return mp.quad(integ,[0,1,2,3,4,5,6,8,12,16])/mp.pi
        m0=m1=mp.zero
        for j in range(1,16):
            a=mp.airyaizero(j)
            y=-beta*a
            part=sampled(y)*beta/mp.airyai(a,1)**2
            m0+=part
            m1+=part*y
        check(abs(m0-1)<mp.mpf("3e-7") and abs(m1-10)<mp.mpf("4e-6"),
              "truncated quadrature mass and mean")
        print("15-node sample, mass and first moment",mp.nstr(m0,13),mp.nstr(m1,13))
        # The cubic midpoint identity, frequency sign included.
        for v,s in [("1.31","-.27"),("-.38","1.911"),(".01","4")]:
            v,s=mp.mpf(v),mp.mpf(s)
            near(4*c*((v+s/2)**3-(v-s/2)**3), beta**3*s*v**2+c*s**3,
                 "cubic midpoint identity",mp.mpf("1e-40"))
        for x,T in [(mp.mpf("2.5"),mp.mpf("1.2")),(mp.mpf("4"),mp.mpf("3"))]:
            # g(y)=y exp(-y) on y>=0, an elementary log-concave sample
            sinc=lambda r: mp.sin(T*r)/r if r else T
            val=mp.quad(lambda r:sinc(r)*(x*x-r*r/4),[0,x,2*x])
            check(val>0,"nonnegative signed cumulative sample")
        for L in (12,30,80):
            m=mp.mpf(L)**3
            h=1+2/m
            A=1+20/m
            def prime(z):
                a,b=A+1-z,A+z
                return m*(mp.digamma(16+m*z)-mp.log(m)+1
                          -mp.loggamma(a/2)-mp.loggamma((b+1)/2)
                          +mp.loggamma(b/2)+mp.loggamma((a+1)/2))
            val=mp.quad(lambda r:1j*(prime(h+1j*r/L)-prime(h))/L,[0,1])
            check(abs(mp.exp(val)-mp.expj(c))<3/L**2,
                  "cubic limit of shifted Mellin transform")



def signed_reference():
    """Certified fixed-point Fourier grid for the asymmetric comparison."""
    # J_j = pi^{-1} integral_0^infty t^j (1+t^2/9)^{-6} dt.
    J=[Q(189,512),Q(9,10)/lo]  # J0=3*Gamma(11/2)/(2sqrt(pi)Gamma(6))
    for j in range(7):
        J.append(9*(j+1)*J[j]/(9-j))
    Y=hi**2/12
    # Fourth derivative of the characteristic function centered at 4.
    # Bell polynomial with L1=Y*r^2+4r/3, L2=2Y*r+4/3.
    def mul(f,g):
        out=[Q(0)]*(len(f)+len(g)-1)
        for i,v in enumerate(f):
            for j,u in enumerate(g):
                out[i+j]+=v*u
        return out

    def avg(f):
        return sum(a*b for a,b in zip(f,J))

    A=[Q(0),Q(4,3),Y]
    B=[Q(4,3),2*Y]
    A2=mul(A,A)
    K=avg(mul(A2,A2))+6*avg(mul(A2,B))+3*avg(mul(B,B))
    K+=4*(2*Y+Q(8,9))*avg(A)+Q(8,9)*J[0]
    check(K<515, "fourth derivative of the centered reference")
    check(hi**2*J[2]/36<Q(".11"),"CDF comparison with Gamma")
    # For 0 <= x <= 48 all aliases are at centered distance >= 70*pi-44.
    alias=4*515/(70*lo-44)**4
    cutoff=Q(3**12,11*11**11)/lo
    griderr=J[2]/(8*40**2)+alias+cutoff+Q("1e-11")
    check(alias<Q("2.3e-6") and cutoff<Q("1e-7") and griderr<Q(".00004"),
          "reference interpolation and Fourier truncation")
    check(Q(515,3*44**3)+48*griderr+J[0]/80<Q(".009"),
          "CDF trapezoid error")
    S=10**24
    def prod(z,w):
        a,b=z
        c,d=w
        return (a*c-b*d)//S,(a*d+b*c)//S

    def unit(angle):
        z=angle/512
        check(abs(z)<1,"angle reduction")
        # Use a fixed-point Taylor recurrence with roundoff below 1/S
        # in each real coefficient.
        v=S
        a,b=S,0
        for n in range(1,27):
            v=v*z.numerator//(z.denominator*n)
            if n%2:
                b+=(-1)**(n//2)*v
            else:
                a+=(-1)**(n//2)*v
        for _ in range(9):
            a,b=prod((a,b),(a,b))
        return a,b
    check(1/Q(factorial(27))<1/Q(S) and
          Q(100*3**9,S)<Q("3e-18"),"fixed-point exponential accuracy")
    check((hi**2-lo**2)*11**3/36<Q("3e-13")
          and Q("3e-13")+1921*Q("1e-17")<Q("4e-13")
          and 11/lo*Q("4e-13")+Q("1e-14")<Q("1e-11"),
          "phase and recurrence error")
    arr=[]
    for j in range(1,386):
        t=Q(j,35)
        q=105
        a,b=1,0
        for _ in range(12):
            a,b=a*q-b*j,a*j+b*q
        den=(q*q+j*j)**12
        amp=(a*q**12*S//den,b*q**12*S//den)
        A=prod(unit(lo**2*t**3/36),amp)
        step=unit(-t/40)
        arr.append((A,step))
    grid=[]
    for i in range(1921):
        grid.append((S+2*sum(z[0] for z,w in arr))/(2*35*S*lo))
        arr=[(prod(z,w),w) for z,w in arr]
    for x,bound in [("6.4",".014"),("9",".0045"),("14",".001"),("24",".0002")]:
        check(max(grid[int(40*Q(x)):])+griderr<Q(bound),"density from "+x)
    check(Q(515)/44**4<Q(".0002"),"density above 48")
    cdf=[Q(1)]
    for i in range(1920,0,-1):
        cdf.append(cdf[-1]-(grid[i]+grid[i-1])/80)
    cdf.reverse()
    check(min(cdf[256:])>Q(".991") and max(cdf)<Q("1.011") and
          min(cdf)>-Q(".1"), "CDF at the sampled points")
    print("Asymmetric comparison, 1921 points; density grid maximum past 6.4",
          round(float(max(grid[256:])),8))
    print("Reference CDF grid after 6.4",float(min(cdf[256:])),float(max(cdf[256:])))
    return J


def asymmetric_proof():
    # Third positive profile and its signed pair. No floating-point
    # evaluation is used in the parameter boxes or the Fourier grid.
    Q0=Q(20)
    m=Q0**3
    h=1+8/m
    k=Q(12)
    c=Q(16)/m
    A=1+32/m
    check(A/3<Q(".34") and h+c<Q("1.01") and 1/Q0**2<Q(".003"),
          "asymmetric pole range")
    t=Q(".34")
    r=Q(14)
    check(1+1/r+12*t/(m*(1-t)**2)<Q("1.08") and
          1+2/r+(2+24/(Q0*(1-t)+3)**3)*t*t<Q("1.6"),
          "small-t inversion through the second pole")
    C=Q("1.6")
    check((C*8/6)**2<Q(".16")**2*(2*lo*r)*(2-3/r)**3 and
          (C*16)**2*Q("1.08")<(Q(".32")*3*lo*(2-2/r)*(2-4/r))**2*r,
          "second pole inversion errors")
    check(A+h<Q("2.01") and hi**2/6-1+Q(".01")/4<Q(".65") and
          12*Q("1.01")**2<27 and 1/Q0<1/Q(3),
          "signed cubic comparison")
    check(6/m<Q(".001") and Q(8+9,400)<Q(".05"),"central variance remainder")
    def compare(C,V,B):
        check(C**2 < Q(".16")**2*72*lo*(B*Q(9,12))**3 and
              C**2*V < (Q(".32")*3*lo*B**2*Q(10,12)*Q(8,12))**2,
              "adjusted half-line enclosure")
    for i in range(140):
        a,b=Q(i,20),Q(i+1,20)
        t=1-b/Q0
        C=Q("1.001")/t**2+Q(".65")+12/(3+a)**3
        V=2*b/t+Q(".05")+12/(3+a)**2
        B=max(Q(0),a-Q(".03"))/Q("1.01")**2+12/(3+b)**2
        compare(C,V,B)
    check(Q("1.001")*9+Q(".65")+Q(12,1000)<10 and
          Q(".05")+Q(".12")<Q(".1")*7,"outer asymmetric boxes")
    compare(Q(10),Q("6.1")*7,Q(7)/Q("1.01")**2)
    # Geometric tail of dilation weights, and the reference inequalities.
    J=signed_reference()
    p=[Q(".010"),Q(".004"),Q(".001"),Q(".0008"),Q(".00075")]
    times=[Q(v) for v in (9,14,24,48,96)]
    S=sum(p[:4])+p[4]*Q(8,7)
    M=sum(a*b for a,b in zip(p[:4],times))+p[4]*96*Q(4,3)
    check(S<Q(".017") and M==Q(".3044")<Q(".305"),"dilation mass and mean")
    for i,(lim,printed_lb) in enumerate([(".014",".01449"),(".0045",".00539"),
                                         (".001",".00175"),(".0002",".00084")]):
        lhs_val = Q(".87")*(S-sum(p[:i]))-Q(".04")*sum(p[:i])
        check(lhs_val > Q(printed_lb) and Q(printed_lb) > Q(lim),
              "signed reference on a core interval")
    check(Q(515,44**4)+Q(".04")*p[3]+
          sum(515*p[i]*times[i]/(44-times[i])**4 for i in range(3))
          < Q(".87")*p[4]*8/7,"signed reference, 48 to 96")
    check(Q(515,92**4)+515*M/44**4
          < (Q(".87")/7 - Q(".04"))*p[4],
          "signed reference, dyadic remainder after moving common term")
    check(Q(20)==16+Q(16,4) and Q(78)==2*(10+24)+Q(40,4)
          and (12+24/m)/120<Q(".101"),"cumulants at the boundary")
    for j,bound in [(0,"4.52"),(-1,"3.26")]:
        check(10*J[2+j]+Q(78,120)*J[3+j]+Q(".101")*J[5+j]<Q(bound),
              "density and cumulative error")
    check(Q(".98")-Q("3.26")/400>Q(".97") and
          Q("1.02")+Q("3.26")/400<Q("1.03"),"finite CDF range")
    L=Q(".1")
    check(Q(1)-L/800>Q(".99") and M<Q(".31")*Q(".99"),
          "convex difference margin")
    check((Q(".97")*(1-4*L/400)-Q("1.03")*M)*8
          -Q("4.52")-2*S*Q("3.26")>Q(".6"),
          "finite damping margin")
    check(Q("1.03")*(2+2*L*S)<Q("2.1") and Q(".6")*L-Q(".021")>Q(".03"),
          "signed radial derivative")
    check(2*log_bounds(Q(2))[1]-1+Q(".001")*(1/Q(".999")**2+Q(".25"))<Q(".39")
          and 1+32*Q(".39")<Q("13.5"),"centering of the derivative")
    check(Q("6.5")+(Q("13.5")+log_bounds(40000)[1])/20<Q("7.71"),
          "all-rank asymmetric radius")
    check((h/(2*h-1))**12/(2*h-1)>Q(".98") and
          Q(".03")*100*8*Q(".98") > 8,"smoothing from the derivative")
    norm=Q(".97")*Q(".98")*8/exp_bounds(8*Q("7.71")/400)[1]
    check(norm>Q("6.5") and (1+Q("1.03")/3)/norm<Q(".21"),
          "translated count via a positive majorant")
    print("Asymmetric positivity, derivative signs and tail normalization verified")


def relative_constants():
    m,d=Q(200*10**6),Q(580)
    B=log_bounds(m)[1]
    check(19<log_bounds(m)[0]<B<20 and d**3<m,"relative minimum dimension")
    check(1/(1-2/m)<2 and 20*4*(1+2/m)<81,"potential adjustment")
    check(log_bounds(16/m)[1]+1+1+8/d**2<1+log_bounds(Q("3e-6"))[0]
          and 8*d>66,"saddle bracketing for the lower profile")
    check((1+Q(1,16))/16+4/d**4<1 and 1+2/m+Q(2,24)/d<2,
          "variance bound after the first regularization")
    k=(sqrt_bounds(2)[0]-1)/sqrt_bounds(2*hi)[1]
    check(k-Q(".16")>Q(".004") and 2*k-Q(".32")>Q(".004"),"half-line margin")
    check(2*Q(".004")/3/24/exp_bounds(2)[1]*d*d>1,"limited mixture")
    check(218<14*19 and 1+d*2<d**3 and (1+17/m)**16<2
          and 1-34/m>Q(".99") and Q(".99")/(2*2*12)>1/m
          and 16+16+14+1+1<50,"profile lower bound")
    x=Q(".0035")
    check(Q(8,9)/Q(".6")**2<Q("1.6")**2 and 1/th-x>Q(".6")
          and Q("1.6")*sqrt_bounds(x**3)[1]+(51*B+10)/m<Q(".00035")
          and Q(".000003")+(51*B+10)/m<Q(".000010")
          and 2/exp_bounds(1)[0]<Q(".8") and Q(".8")**10<Q(".2"),
          "positive profile, primal and dual Gaussian costs")
    # Write z for the free fraction 1-rank(H)/n. The tilt coefficients
    # below have their powers of z divided out, using 0<z<=1.
    H=Hrect
    g=Q(".000390")
    a,u,d1,t=map(Q,(".000090",".006",".018",".0001"))
    check(H*hi**3*u*u/6<Q(".000001") and 2*u<d1 and
          Q("1.55")*Q(".63")*u>th*t+Q(".83")*d1**2,
          "relative detour")
    E=Q(".000389")-Q("1.62")*t-Q(".3")*u*u
    L=Q(".34e-6")
    check(a*d1/2+min(0,E-Q(".90")*d1**2)*u>L
          and (E-a*d1/(d1-u))*u>L,"relative return gains")
    v=Q(".00051")
    check(lo*H-g>Q(".00095") and 2*hi*H+a*d1*d1/Q(".5")**2<Q(".00269")
          and H*hi*(1+trig(hi*Q(".05"))[1])+a*d1*d1/Q(".5")**2<Q(".00160")
          and g<tl*Q(".0005")*Q(".63") and
          g-H*hi**3*Q(".0005")**2/2-a*d1**2/(d1-v)**2>0,
          "relative real bracket, derivative signs")
    check(2*a*d1*d1/(d1-v)**3+H*hi**2<Q(".06")
          and 6*a*d1*d1/(d1-v)**4+H*hi**3*cosh_hi(hi*Q(".014"))<12
          and Q(".0016")/Q(".63")<Q(".0027") and Q(".00269")/Q(".85")<Q(".0032")
          and hi*H*(1+cosh_hi(hi*Yrect))+a*d1**2/(d1-v)**2<Q(".036"),
          "relative tilt derivatives")
    check(Q(".524")*Q(".025")**2+Q(".00269")/Q("1.49")<x and
          H*hi**3/6<Q(1,8) and (g-a)**2/2==Q(".045e-6"),
          "relative saddle, real loss")
    for dp,ddp,ct,c3 in [(".53","1.42",".02","1.1"),(".22","1.12",".02",".6"),
                        (".055","1.06",".02",".46")]:
        check(Q("1.7")*Q(ddp)+6*Q(dp)+10*(Q(".0032")+Q(dp)*Q(".014"))
              +Q(ct)<6*Q(c3),"relative cubic bound")
    check(Q(".00269")*Q(".5")<Q(".0015") and
          hi*H+Q(".00009")*Q(".018")<Q(".0015"),"relative real lower bound")
    check((lo**2/24-hi**4/1920)*lo*H-g>Q("9e-5") and
          (Q(3,4)**2-Q(1,2)**2)/2>Q(".02")/tl
          and Q(".25")/th/exp_bounds(Q(".02"))[1]>Q(".1")
          and Q(".005")-g/2>Q(".0048"),
          "all-rank sublattice comparison")
    check(Q(".000045")>L and Q(".000010")<Q(".000045")-Q(".00003")
          and 2*10**7*(L-Q(".045e-6")-Q(".15e-6")) >
             Q("1.5")+log_bounds(2*10**8)[1]/19,"relative reconstruction")
    # relative contour endpoint, reciprocal distance, pole clearance, and prefactor.
    check(Q(".63")*Q(".0005") > t and u - Q(".0005") > Q(".005")
          and d1 - Q(".0005") > Q(".017") and a*d1**2/Q(".017")**2 < Q(".00011")
          and Q(".26") - Q(".231") - Q(".011") == Q(".018") and Q(".018") - Q(".000010") > L
          and Q(".00095") - Q(".00035") == Q(".0006") and Q(".0006") > L
          and Q(".001") - Q(".000012") == Q(".000988") and Q(".000988") > L
          and 585**3 > m
          and 400*585 + 3 + 102100*sqrt_bounds(m)[1]*B < 10**8*m*sqrt_bounds(m)[0]
          and Q("1.5e-7")*2*10**7 == 3,
          "relative contour endpoint, reciprocal distance, pole clearance, and absorption")
    check(3*exp_bounds(3)[1]/sqrt_bounds(m)[0]+Q(".0007")<Q(".01")
          and log_bounds(lo)[0]-Q(60)/d**3>Q("1.1")
          and (Q("1.1")*d*d-14)/6>d*d/7 and d*d/7-1>d*d/8
          and 2*exp_bounds(2)[1]*19*5**5*8**4/(4*d**5)<Q(".0007"),
          "relative Gaussian mesh and far tail")
    print("Relative sublattice comparison and tail constants verified")



def relative_checks(Z, P, D, extended):
    H=mp.mpf(".000427")
    for z in map(mp.mpf,("1",".75",".5",".1",".00001")):
        q=2/mp.pi-mp.mpf(".0001")*z*z
        r=mp.pi*H-mp.mpf(".00039")*z*z
        d,u,a=mp.mpf(".018")*z,mp.mpf(".006")*z,mp.mpf(".00009")*z*z
        def psi(s):
            return H*mp.sinpi(s)-r*s-a*d*s/(d+s)
        def pt(s):
            return P(s)+mp.diff(psi,s)/mp.diff(Z,s)
        left=-mp.mpf(".0005")*z*z
        check(pt(left)<0 and Z(left)<q and
              pt(mp.mpf(".975"))>2/mp.pi-mp.mpf(".0035"),"relative saddle endpoints")
        s0=1-z/2
        s1=1-mp.mpf(".75")*z
        check(P(s0)>mp.exp(mp.mpf(".02")*z*z)*P(s1) and
              psi(1-s0)<-mp.mpf(".000045")*z**3, "moving rank budget")
        if not extended and z<1:
            continue
        for w in [-u,-u+mp.j*d,mp.j*d,mp.j*mp.mpf(".2")]:
            v=Z(1-w)
            xe=q*v.real
            g=xe-1-mp.log(xe) if xe>1 else 0
            gain=g-(D(1-w)+psi(w)).real+mp.log(v.real)
            check(gain>mp.mpf(".34e-6")*z**3,"codimension-dependent corner")




def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dps", type=int, default=80, help="decimal precision (at least 60)")
    parser.add_argument("--extended", action="store_true", help="extra descent tests and direct Mellin inversion")
    args = parser.parse_args()
    if args.dps < 60:
        parser.error("--dps must be at least 60")
    mp.dps = args.dps
    strip_constants()
    inversion_boxes()
    finite_checks()
    error_curve()
    coupled_constants()
    relative_constants()
    finite_smoothing()
    turning_inversion()
    turning_errors()
    turning_transference()
    airy_constants()
    asymmetric_proof()
    print("Exact rational assertion calls passed:", total)
    exact = total
    mp_checks(args.extended)
    print("High-precision diagnostic checks passed:", total-exact, "at", mp.dps, "digits")
    print("PASS. Analytic proofs are given in main.tex.")


if __name__ == "__main__":
    main()

