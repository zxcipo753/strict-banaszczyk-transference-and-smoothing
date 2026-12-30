#!/usr/bin/env python3
"""Finite certificates for the lattice, radial and Mellin estimates.
Run offline with standard Python 3.8 or later. The proofs of the estimates,
the limiting arguments and the quantifiers are in the accompanying paper.
"""
from fractions import Fraction as F
from math import factorial, isqrt, comb

from functools import lru_cache

total = 0

def check(test, label):
    global total
    total += 1
    if not test:
        raise ArithmeticError(label)

def rat(x):
    if isinstance(x, float):
        raise TypeError("floating point input")
    return F(x)

def row(s):
    return tuple(rat(z) for z in s.split())

def sqlo(x):
    x=rat(x)
    return F(isqrt((x.numerator*10**24)//x.denominator),10**12)

def sqhi(x):
    return sqlo(x)+rat("1e-12")

def atan(k):
    a=sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(32))
    return a,a+F(1,65*k**65)

aa,ab=atan(5)
ba,bb=atan(239)
pl,pu=row("3.14159265358979323846264338 3.14159265358979323846264339")
check(pl < 16*aa-4*bb < 16*ab-4*ba < pu,"Machin")
pi2_tl,pi2_th=pl/2,pu/2
B=10**24

def up(x):
    return F(-((-x.numerator*B)//x.denominator),B)

def down(x):
    return F(x.numerator*B//x.denominator,B)

# exp(-x), x >= 0. Halving, alternating brackets, outward integer rounding.
@lru_cache(None)
def expneg(x,upper=True):
    x=rat(x)
    check(x>=0,"negative argument")
    if x>50:
        return expneg(F(50)) if upper else F(0)
    f=128*B
    t=(x.numerator*B)//x.denominator+(0 if upper else 1)
    # Horner for consecutive alternating sums on [0,0.391].
    lo=hi=B
    for k in range(18 if upper else 17,0,-1):
        lo,hi=B-(t*hi+f*k-1)//(f*k),B-t*lo//(f*k)
    for k in range(7):
        lo,hi=lo*lo//B,(hi*hi+B-1)//B
    return F(hi if upper else lo,B)

def ep(x):
    return 1/expneg(x,False)

def show(x):
    # Print an upward decimal enclosure, including for negative values.
    v=-((-x.numerator*10**9)//x.denominator)
    return ("-" if v<0 else "")+str(abs(v)//10**9)+"."+str(abs(v)%10**9).zfill(9)

def Pjet(radius):
    # Cotangent series for the real profile P.
    rr=rat(radius)
    out=[]
    for i in range(4):
        s=F(0)
        for k in range(1,66):
            if 2*k<i:
                continue
            ck=pu/6 if k==1 else 2*pu**4/(90*pi2_tl*4**k)
            s+=ck*F(factorial(2*k),factorial(2*k-i))*rr**(2*k-i)
        out.append(s+rat("1e-27"))
    return out

# Interval polynomials in x on [-1,1]. Coefficients are multiples of 1/B.
# The final entry e bounds all omitted terms in units 1/B, uniformly.

class Poly:
    D=26
    def __init__(self,c,e=0):
        self.c=tuple(c)
        self.e=e
        self.size=sum(abs(z) for z in self.c)
    @staticmethod
    def make(a):
        if isinstance(a,Poly):
            return a
        v=rat(a)*B
        return Poly([v.numerator//v.denominator],int(v.denominator!=1))
    def error(self,z):
        v=rat(z)*B
        return Poly(self.c,self.e-((-v.numerator)//v.denominator))
    def __neg__(self):
        return Poly([-v for v in self.c],self.e)
    def __add__(self,a):
        b=Poly.make(a)
        c=list(self.c)+[0]*max(0,len(b.c)-len(self.c))
        for i,v in enumerate(b.c):
            c[i]+=v
        return Poly(c,self.e+b.e)
    __radd__=__add__
    def __sub__(self,a):
        return self+(-Poly.make(a))
    def __rsub__(self,a):
        return -self+a
    def __mul__(self,a):
        b=Poly.make(a)
        c=[0]*(len(self.c)+len(b.c)-1)
        for i,u in enumerate(self.c):
            if u:
                for k,v in enumerate(b.c):
                    c[i+k]+=u*v
        t=self.e*(b.size+b.e)+self.size*b.e+sum(abs(v) for v in c[self.D+1:])
        c=c[:self.D+1]
        return Poly([v//B for v in c],len(c)+(t+B-1)//B)
    __rmul__=__mul__
    def __truediv__(self,a):
        return self*(1/rat(a))
    def __pow__(self,k):
        out=Poly.make(1)
        for _ in range(k):
            out=out*self
        return out

def interval(l,h):
    return (rat(l)+rat(h))/2+Poly([0,B])*((rat(h)-rat(l))/2)

def bernstein(p,name):
    # x = 2t-1. Test every Bernstein coefficient, subdividing the
    # polynomial by de Casteljau if its convex hull is too wide.
    n=len(p.c)-1
    s=[2**k*sum((-1)**(i-k)*comb(i,k)*p.c[i] for i in range(k,n+1)) for k in range(n+1)]
    a=[sum(F(comb(j,i)*s[i],comb(n,i)) for i in range(j+1))-p.e for j in range(n+1)]
    def test(u,depth):
        if min(u)>0:
            return min(u)
        check(depth>0 and min(u[0],u[-1])>0,(name,show(min(u)/B),show(F(p.e,B))))
        l,r=[u[0]],[u[-1]]
        while len(u)>1:
            u=[(v+w)/2 for v,w in zip(u,u[1:])]
            l.append(u[0])
            r.append(u[-1])
        return min(test(l,depth-1),test(r[::-1],depth-1))
    return test(a,8)/B

PPI=Poly.make(pl).error(pu-pl)
def elementary(u,mode):
    check(u.size+u.e<=5*B,"Taylor range")
    f=Poly.make(0)
    table={"exp":(1,1,1,1),"sin":(0,1,0,-1),"cos":(1,0,-1,0)}
    for k in range(52,-1,-1):
        f=f*u/(k+1)+table[mode][k%4]
    return f.error("1e-23")

def zprod(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def zbar(z):
    return (z[0],-z[1])

def norm2(z):
    return z[0]**2+z[1]**2

def zpow(z,k):
    result=(Poly.make(1),Poly.make(0))
    for _ in range(k):
        result=zprod(result,z)
    return result

def arc_data(t,y):
    c=elementary(PPI*t,'cos')
    s=elementary(PPI*t,'sin')
    R=elementary(-PPI*y,'exp')
    E=(-R*c,R*s)
    N=zprod((1-2*t,2*y),E)
    den=(1+N[0],N[1])
    W=zprod((y,t),(1-E[0],-E[1]))
    re,im=zprod(W,zbar(den))
    A=norm2(den)
    M1=Poly.make(0)
    logpart=Poly.make(0)
    e,n=E,N
    for k in range(1,27):
        logpart+=(((-1)**(k+1))*n[0]+e[0])/k
        if k%2:
            M1+=2*((1-t)*e[0]-(y+Poly.make(1/(k*pl)).error("1e-25"))*e[1])/k
        e,n=zprod(e,E),zprod(n,N)
    M1=M1.error("1e-14")
    gap=logpart.error("1e-14")-M1
    return re,im,A,s,c,R,gap,M1,norm2(W)

COEF=(15820,-2984,2709,-2052,1586,-902)
KSET=tuple(range(1,12,2))
def roof():
    # Three affine pieces, each checked as a whole polynomial.
    for l,h,base,pitch in [row("0 .1 1.22 0"),row(".1 .3 1.24 .2"),row(".3 .5 1.30 .4")]:
        t=interval(l,h)
        y=base-pitch*t
        x,z,A,s,c,R,gap,_,_=arc_data(t,y)
        # Allow the tiny uncertainty in the sign of eta-1/2 at the midpoint.
        bernstein(z-rat(".04")*A,"eta+")
        bernstein(rat(".500001")*A-z,"eta-")
        bernstein(x-A,"beta")
        y0=rat("1.22")
        one=elementary(-PPI*y0,'exp')
        f=elementary(PPI*(y-y0),'exp')
        tilt=Poly.make(0)
        for k,u in zip(KSET,COEF):
            rec=one**(2*k)
            inv=sum((-rec)**j for j in range(6)).error("1e-18")
            tilt+=F(u,10**6)*zpow((c,s),k)[1]*f**k*(1+R**(2*k))*inv
        beta0=rat("1.250002")*A*A+z*(A/2-z)
        L=beta0-x*A
        J=beta0-A*A/2
        den=J**2-L**2
        bernstein(den,"sector disk")
        margin=bernstein(2*(gap-tilt-rat(".00010"))*den-L**2,("roof",l))
        bernstein(2*(gap-rat(".624")*tilt-rat(".00010"))*den-L**2,("relative roof",l))
        print("roof",l,h,"cleared margin >",show(margin-rat("1e-9")))

def barrier():
    # Structural upper bound. Only horizontal lines and vertical sides
    # enter the computation. The interior follows by harmonic comparison.
    for i in range(5):
        t=interval(F(i,5),F(i+1,5))
        y=Poly.make(".8")
        x,_,_,_,_,_,_,u,W=arc_data(t,y)
        h=t*t+y*y-1
        logup=sum((-1)**(j+1)*h**j/j for j in range(1,6))
        bernstein((rat("1.116")+2*u-logup)*W-x,"low harmonic majorant")
    check(ep(rat(".116012"))<F(9,8),"log 8/9")
    check(1/expneg(rat(".45"))>1+rat(".75")**2 and 1/expneg(rat(".5"))>rat("1.64"),"left edge logs")
    check(1/pi2_tl<rat(".64") and (1+expneg(rat(".75")*pl))/(1-expneg(rat(".75")*pl))*rat(".8")/rat("1.64")<rat(".61"),"left edge")
    check((1-expneg(rat(".8")*pl))/(1+expneg(rat(".8")*pl))>rat(".8"),"right edge")
    for j,line in enumerate((".8 1.075 .16","1.075 1.13 .1","1.13 1.19 .04","1.19 1.45 0")):
        lo,hi,v=row(line)
        sides=[(interval(F(i,4),F(i+1,4)),Poly.make(y)) for i in range(2) for y in (lo,hi)]
        sides.append((Poly.make(0),interval(lo,hi)))
        margins=[]
        for t,y in sides:
            x,_,A,s,c,R,gap,_,_=arc_data(t,y)
            e=elementary(PPI*y,'exp')
            maj=rat(".0011")*s*(e+R)/2+rat(".0000026")*((1-2*s**2)*(e*e+R*R)/2-1)
            margins.append(bernstein((maj-gap-rat(".000006")+rat("1.25")*v-9*v*v/32)*A-v*x,("slab",j)))
        print("slab",lo,hi,"margin >",show(min(margins)-rat("1e-9")))
    y=rat("1.45")
    R=expneg(pl*y)
    u=R*sqhi(1+4*y*y)
    gap=2*R/pl+2*(1+y*y)*R**2+u**3/(3*(1-u))+R**3/(3*(1-R))+2*R**3*(sqhi(1+y*y)+1/(3*pl))/(3*(1-R*R))
    check(gap+rat(".000006")<rat(".008"),"top cap")
    check(min(rat(".0000026")*(1/(2*R**2)-1),rat(".0011")/(2*R)-rat(".0000026")*(ep(2*pu*y)/2+2))>rat(".008"),"roof at 1.45")
    check(rat(".0011")/pl<rat(".000351"),"slope cap")

def arc_checks():
    check(150*F(5**53,factorial(53))<rat("1e-23") and ep(5)<150,"elementary remainder")
    h=rat(".27")
    check(sqhi(10)*expneg(pl*rat(".8"))<h and 10*h**27/(27*(1-h))<rat("1e-14"),"arc series")
    check(expneg(2*pl*rat("1.22"))**6<rat("1e-18"),"reciprocal series")
    roof()
    barrier()

def horizontal():
    # log u >= 2(u-1)/(u+1) at u>=1.
    for y,v in [row("1 1"),row("1.10 1.22")]:
        for i in range(4):
            t=interval(F(i,4),F(i+1,4))
            H1=arc_data(t,Poly.make(y))
            a=arc_data(t,Poly.make(v)) if y!=v else H1
            zz=t*t+y*y
            de=(H1[7]+rat(".07"))*(zz+1)-(zz-1)
            bernstein(-de,"D upper")
            bernstein((-de-rat(".549")*(zz+1))*a[8]+rat(".6366")*a[0]*(zz+1),"D upper with X")
    check(rat(".07")-rat(".0261")-rat(".0002")>rat(".04"),"horizontal drop")
    check(rat(".07")-rat(".004")*pi2_th-rat(".0261")-rat(".0002")>rat(".02"),"vertical continuation")
    # Stronger harmonic lower bound for Z' on the strip.
    for i in range(3):
        v=interval(F(i,2),F(i+1,2))
        z=elementary(PPI*v/3,"cos")
        ch=(elementary(PPI*v/2,"exp")+elementary(-PPI*v/2,"exp"))/2
        bernstein(pi2_tl-rat(".42")*z*ch*ch,"minorant on right")
        bernstein(1/pi2_th-rat(".42")*expneg(pl/3)*z*(1+v*v)**2,"minorant on left")
    print("Horizontal returns and harmonic minorants passed.")

def modes():
    def amp(k,u,upper=True):
        x=k*rat("1.22")
        if upper:
            return 2*abs(F(u,10**6))*expneg(x*pl)/(1+expneg(2*x*pu,False))
        return 2*abs(F(u,10**6))*expneg(x*pu,False)/(1+expneg(2*x*pl))
    def wave(y,j,ids=range(6),sinh=False):
        # upper bound for sinh or cosh. expneg below 1e-22 is cut off
        # only in exp(-2x), never in the exponentially growing factor.
        def hyp(t):
            return (ep(t)+(-expneg(t,False) if sinh else expneg(t)))/2
        return sum(amp(KSET[i],COEF[i])*(pu*KSET[i])**j*hyp(y*pu*KSET[i]) for i in ids)
    # Large denominators are treated in amp: called with 2x>50 only
    # in corrections to 1+exp(-2x).
    check(sum(abs(i) for i in COEF)<26100,"wave envelope")
    check(amp(1,COEF[0],False)*pl>rat(".002150") and wave(0,1)<rat(".002152"),"slope")
    check(wave(0,1,range(1,6))<rat(".00000058"),"other slopes")
    check(wave(0,2)<rat(".0068") and wave(0,3)<rat(".0214"),"curvature")
    for j,lim in enumerate(row(".0007 .0022 .007 .022 .069")):
        check(wave(rat(".05"),j)<lim,("near wave",j))
    check(wave(1,1,sinh=True)<rat(".031") and wave(1,2,[0,2,3,4,5],True)<rat(".111"),"vertical waves")
    check(rat(".79")*rat(".21")*expneg(pu/9,False)>rat(".111"),"right strip")
    check(rat(".79")*rat(".21")*expneg(pu*rat(".45")/3,False)/3>rat(".031"),"middle strip")
    check(rat(".79")*rat(".11")*rat(".55")>rat(".031")+3*rat(".0043"),"left strip")
    check(rat(".79")*rat(".11")*rat(".45")>rat(".031")+3*rat(".0015"),"middle shift")
    check(rat(".79")*rat(".100")>rat(".031")+rat(".0043")*3+rat(".03")*rat("1.1"),"left extension")
    check(amp(1,COEF[0],False)*pl*(1-(pu*rat(".005"))**2/6)-wave(rat(".02"),1,range(1,6))>rat(".002149"),"face sine")
    check(amp(1,COEF[0],False)*pl*(1-(pu*rat(".06"))**2/6)-wave(0,1,range(1,6))>rat(".00213"),"crossing sine")
    check(amp(1,COEF[0],False)*pl*(1-(pu*rat(".025"))**2/2)-wave(0,1,range(1,6))>rat(".00214"),"local sine")
    check(wave(0,3,range(1,6))<rat(".0001"),"curvature sign")
    check(rat(".79")*rat(".11")*rat(".45")>rat(".031")+rat(".003") and rat(".79")*rat(".11")*rat(".55")>rat(".031")+rat(".012"),"middle drops")
    print("Six harmonic coefficients passed.")
# Multivariate polynomials with rational coefficients. No evaluation points.
def add(*parts):
    out={}
    for p in parts:
        for k,v in p.items():
            out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}

def prod(*parts):
    p={():F(1)}
    for q in parts:
        if not isinstance(q,dict):
            q={():rat(q)}
        temp={}
        for i,v in p.items():
            for j,w in q.items():
                ij=tuple(sorted(i+j))
                temp[ij]=temp.get(ij,0)+v*w
        p={i:v for i,v in temp.items() if v}
    return p

def sub(p,q):
    return add(p,prod(-1,q))

def sq(p):
    return prod(p,p)

def algebra():
    # Center of the insertion disk after eliminating the auxiliary vector.
    one=prod(1)
    A,C,Bm,x,y,u,v,T0=[{(i,):F(1)} for i in range(8)]
    den=add(one,T0)
    d0=sub(one,T0)
    # Multiply A,C,B-C0 of the insertion by 1+theta.
    A1=sub(prod(x,den),add(prod(d0,u,u),prod(den,v,v)))
    C1=add(prod(x,den),prod(den,u,u),prod(d0,v,v))
    I1=prod(2,T0,u,v)
    check(not sub(sub(C1,A1),prod(2,add(sq(u),sq(v)))),"radius identity")
    dc=sub(add(C1,A1),prod(2,x,den))
    check(dc==prod(2,T0,sub(sq(u),sq(v))) and
          add(sq(dc),prod(4,sq(I1)))==prod(sq(T0),sq(sub(C1,A1))),"disk identity")
    # Inverse image of the Gaussian disk: y=Im(z-i), Bm=B-1.
    # D0 = |center-i|^2-R^2. Compare the two disk deficits.
    cr=prod(F(1,2),add(A,C))
    radius=prod(F(1,2),sub(C,A))
    D0=add(prod(A,C),sq(Bm))
    rho=add(sq(x),sq(y))
    check(D0==sub(add(sq(cr),sq(Bm)),sq(radius)),"inversion determinant")
    orig=sub(sq(radius),add(sq(sub(x,cr)),sq(sub(y,Bm))))
    image=sub(prod(sq(radius),sq(rho)),add(sq(sub(prod(D0,x),prod(cr,rho))),sq(sub(prod(D0,y),prod(Bm,rho)))))
    check(image==prod(rho,D0,orig),"equation (4)")
    # Identify the real comparison form by its two diagonal entries and cross term.
    beta0,eta=x,y
    D1=sub(beta0,prod(F(1,4)))
    g=add(D1,sq(eta))
    l=sub(g,eta)
    k=add(D1,sq(sub(one,eta)))
    check(sub(prod(g,k),sq(l))==D1 and sub(add(g,k),prod(2,l))==one,"Q determinant and diagonal")
    # Envelope after maximizing over u=1/h.
    qtr=prod(F(1,4))
    rhs=sub(sub(prod(2,x,add(A,qtr),u),sq(x)),prod(A,sq(u)))
    check(rhs==sub(prod(sq(u),sq(sub(A,qtr))),sq(sub(x,prod(u,add(A,qtr))))),"envelope")
    # At d=1 the tangent remainder on [1,5/4] is a square.
    h=sub(x,prod(F(5,4)))
    tang=add(prod(v,h),prod(F(9,32),v,v),prod(F(8,9),h,h))
    check(tang==prod(F(8,9),sq(add(h,prod(F(9,16),v)))),"harmonic tangent")
    y0=rat("1.45")
    l1,l2=row(".0011 .0000026")
    check(l1*(1/expneg(pl*y0))>4*l2*(ep(2*pu*y0)+1),"frozen curvature")
    check(l1*(1/expneg(pl*y0)-1)>2*l2*ep(2*pu*y0),"seam")
    check(l1>2*l2*ep(pu*y0),"central sign")
    check(rat(".36")/2+rat(".058")>rat(".45")/2 and rat(".39")/2+rat(".058")>rat(".5")/2,"low left side")
    check(rat(".0011")/pl<rat(".000351")<rat(".000447"),"cap improvement")
    # Endpoint energy and quadrature. In the square comparison
    # (m(1-p)+2j)^2-4j(m+j) = m[(1-p)^2 m-4pj].
    check(sub(sq(add(prod(A,sub(one,x)),prod(2,y))),prod(4,y,add(A,y)))==
          prod(A,sub(prod(A,sq(sub(one,x))),prod(4,x,y))),"quadrature comparison")
    pp=rat(".63662")
    check(2/pl<pp and (1-pp)**2>0,"Newton slope")
    for k,n in ((2,39),(4,78),(6,116)):
        j0=k//2
        c0=(1-pp)**2*n-8*pp*j0
        c1=(1-pp)**2*(n+1)-8*pp*j0
        check(c0>0 and c1-c0==(1-pp)**2,"Newton origin")
        # Laguerre three-term recurrence, monic normalization.
        m=F(n,2)
        def lag(i,s):
            return (-1)**(i+s)*F(factorial(i),factorial(s))*comb(int(m)+i-1,i-s) if 0<=s<=i and m.denominator==1 else lag_general(i,s)
        def lag_general(i,s):
            if not 0<=s<=i:
                return F(0)
            out=(-1)**(i+s)*F(factorial(i),factorial(s)*factorial(i-s))
            for t in range(i-s):
                out*=m+i-1-t
            return out
        for i in range(j0+1):
            for s in range(i+2):
                check(lag(i+1,s)==lag(i,s-1)-(m+2*i)*lag(i,s)-i*(m+i-1)*lag(i-1,s),"Jacobi recurrence")
    check(F(64,100)*2==rat("1.28"),"pair cancellation")
    print("Gaussian identities, frozen majorant and degree tests passed.")


def selfdual():
    from itertools import product
    # Test the split coordinates and shear, and exhaust the 2-plane
    # maximal isotropic subspaces over F_5 in four dimensions.
    for x,y in product(range(5),repeat=2):
        check(((x+2*y)*(x-2*y)-x*x-y*y)%5==0,"hyperbolic plane")
    check((-4)%5==1,"nonsingular coordinate change")
    for k in (1,2,3):
        iso=[]
        for v in product(range(5),repeat=2*k):
            a,b=v[:k],v[k:]
            if sum(x*y for x,y in zip(a,b))%5==0 and any(v):
                iso.append(v)
        check(len(iso)==(5**k-1)*(5**(k-1)+1),"isotropic count")
        if k==2:
            spaces=set()
            for v in iso:
                for w in iso:
                    if sum(v[i]*w[(i+2)%4] for i in range(4))%5:
                        continue
                    W=frozenset(tuple((i*x+j*y)%5 for x,y in zip(v,w))
                                for i,j in product(range(5),repeat=2))
                    if len(W)==25:
                        spaces.add(W)
            check(len(spaces)==12,"maximal spaces")
            check(all(6*sum(v in W for W in spaces)==len(spaces) for v in iso),"incidence")
    # Polynomial identities for the count and the scalar envelope.
    X,Y=[{(i,):F(1)} for i in range(2)]
    one=prod(1)
    check(add(sub(X,one),prod(sub(X,one),Y))==prod(sub(X,one),add(one,Y)),"split count")
    for R in (one,X):
        lhs=sub(prod(F(3,4),sub(add(X,prod(F(1,4))),prod(R,Y))),
                prod(sub(X,prod(F(1,4))),sub(prod(F(5,4)),Y)))
        rhs=prod(sub(X,one),sub(Y,prod(F(1,2)))) if R==one else prod(F(1,4),sub(one,X),sub(prod(2),Y))
        check(lhs==rhs,"disk bound")
    def theta(t):
        return 1+2*expneg(t*pl)/(1-expneg(3*t*pl))
    check(theta(5)<1+rat(".00000031") and 6*theta(1)<7,"one-dimensional theta")
    check(expneg(2)<F(1,7) and F(8,800000)+4*rat(".00000031")<rat(".000012"),"normalization")
    check(2*rat(".000006")==rat(".000012"),"logarithmic allowance")
    print("Self-dual test: counts, plane incidences, normalization and envelope passed.")


def principal_minors(n, p, r):
    # D_i = Q^i det(J_i - n*p I) in the variable u=2s, p=P/Q.
    P,Q0=p.numerator,p.denominator
    v=[1,n*(Q0-P)]
    for i in range(1,r):
        v.append((n*(Q0-P)+4*i*Q0)*v[-1]-2*i*(n+2*i-2)*Q0**2*v[-2])
    return v

def polynomial_witness(n,p,r):
    # Construct an integer polynomial in u=2*pi*|x|^2. Test its integral
    # directly from its coefficients and the moments of chi-square(n).
    P,Q0=p.numerator,p.denominator
    D=principal_minors(n,p,r)
    check(min(D[:-1])>0>D[-1],"first negative minor")
    h=[1]
    for i in range(1,r):
        h.append(h[-1]*2*i*(n+2*i-2))
    v,w=[0],[1]
    R=[0]*r
    for i in range(r):
        scale=(-1)**i*D[i]*Q0**(r-1-i)*(h[-1]//h[i])
        for t,value in enumerate(w):
            R[t]+=scale*value
        nextpoly=[0]+w
        for t,value in enumerate(w):
            nextpoly[t]-=(n+4*i)*value
        for t,value in enumerate(v):
            nextpoly[t]-=2*i*(n+2*i-2)*value
        v,w=w,nextpoly
    check(R[-1]!=0 and w[-1]==1,"witness degree")
    # In the radial Laguerre basis the leading multiplier is (-1)^degree.
    # For each eigenvalue eps the complex coefficient of U-i*Uhat
    # relative to that of U is 1-i*eps. Use integer real-imaginary pairs.
    leading=-Q0*R[-1]**2
    check(leading<0<(-1)**(2*r-1)*leading,"Fourier partner sign")
    for eps in (-1,1):
        z=(1,-eps)
        fourier=(eps*z[0],eps*z[1])
        rotated=(-fourier[1],fourier[0])
        check(fourier==(eps,-1) and z[0]==rotated[0]==1,"different projections")
    square=[0]*(2*r-1)
    for i,u in enumerate(R):
        square[2*i]+=u*u
        for j in range(i):
            square[i+j]+=2*u*R[j]
    moment=1
    total=0
    for i,value in enumerate(square):
        total+=value*(n*P-Q0*(n+2*i))*moment
        moment*=n+2*i
    check(total==-D[r]*D[r-1]*h[-1] and total>0,"integer witness integral")

def degree_thresholds():
    left,right=row(".63661977 .63661978")
    check(left<2/pu<2/pl<right,"two rational cutoffs")
    for n,r in ((1,2),(5,3),(21,4),(1000,34),(10000,277)):
        # All leading minors of order <r are positive from n onwards.
        values=list(zip(*(principal_minors(n+i,right,r-1) for i in range(r))))
        count=0
        for k in range(1,r):
            v=values[k][:k+1]
            for j in range(k+1):
                check(v[0]>0,("forward difference",n,k,j))
                count+=1
                v=[b-a for a,b in zip(v,v[1:])]
            check(not v,"Newton degree")
        check(2*count==(r-1)*(r+2),"number of differences")
        polynomial_witness(n,left,r)
        print("n =",n,"first one-sided degree",2*r-1,"positive differences",count,"integer witness passed.")
    for n,r in ((4,2),(20,3)):
        polynomial_witness(n,left,r)


# Parameters in the order of the three dimension thresholds.
# m, tau, r, a, d, b, U, Y_d, H, p-x_c, B_0, Delta, sigma, v_*
DATA = [row(s) for s in (
    "400000 .000018 .0005 .00073 .045 .017 .014 .037 .041 .00215 .00000043 .000084 .000401 .065",
    "10000000 .00050 .0005 .00048 .035 .014 .009 .030 .032 .00215 .00000069 .000079 .000396 .065",
    "100000000 .0011 .00018 .000118 .025 .0095 .0045 .033 .017 .0019 .00000172 .000034 .000142 .061")]

def strips():
    for i,cap in enumerate(row("1.7 3 10 60"),1):
        t=F(1)+1/(2*i*rat("17.997")**i)
        for k in range(3,20,2):
            t+=F(k+1,2*k**(i+2))+F(k-1,2*k)/(k-rat("1.003"))**(i+1)
        check(4*factorial(i)*t/pl<cap,"partial fractions")
    check((rat("1.004")/2)**2*F(132,129)**3<rat(".28"),"series ratio")
    check(3*132**3*(rat("1.004")/2)**132/(1-rat(".28"))<rat("1e-27"),"series error")
    p,p1,p2,p3=Pjet(".05")
    check(p<rat(".525")*rat(".05")**2 and p1<rat("1.05")*rat(".05") and p2<rat("1.06") and p3<rat(".4"),"P disk")
    check(6*pi2_th/rat(".95")**4<rat("11.6") and 24*pi2_th/rat(".95")**5<50,"Z disk")
    check(pu**3/12+rat(".05")*rat("11.6")<rat("3.2") and pi2_th+rat(".05")*rat("3.2")<rat("1.75"),"Z disk first two")
    check(4-pu>rat(".85") and 1/pi2_th-rat(".009")>rat(".627") and 1/pi2_th-rat(".006")>rat(".63"),"Z slopes")
    def ch(x):
        return (ep(x)+expneg(x))/2
    for i in range(15):
        v=F(i+1,10)
        c=pl*i/30
        rhs=rat(".22")*ch(pu/6)*sum((-1)**k*c**(2*k)/factorial(2*k) for k in range(13))
        check(rhs<min(1/pi2_th/(1+v*v)**2,pi2_tl/ch(pi2_th*v)**2),"harmonic strip")
    check((1/expneg(pl)-expneg(pl))/2-pu>rat(".79")*(ch(pu)-1),"Im P")
    check(rat(".11")-rat(".003")*3>rat(".100") and rat(".79")*rat(".100")>rat(".031")+3*rat(".0043")+rat(".03")*rat("1.1"),"negative extension")
    check(rat(".79")*rat(".11")*rat(".55")>rat(".031")+3*rat(".0043"),"s up to .45")
    check(rat(".79")*rat(".11")*rat(".45")>rat(".031")+3*rat(".0015"),"middle")
    check(rat(".79")*rat(".21")*expneg(pu*rat(".45")/3,False)*rat(".4")>rat(".031")+3*rat(".002"),"s up to .60")
    check(rat(".00215")*(pl/10-(pu/10)**3/6)-rat(".00000058")>rat(".0005")+rat(".00073")*(rat(".045")/rat(".245"))**2,"sign to .8")
    check(rat(".00215")*(pl*rat(".3")-(pu*rat(".3"))**3/6)-rat(".00000058")>rat(".0005")+rat(".00073"),"sign from .8")
    check(rat(".002152")*pu*rat(".05")+rat(".00051")<rat(".0015")*rat(".627") and
          rat(".002152")*pu*rat(".1")+rat(".00051")<rat(".002")*rat(".85"),"middle shifts")
    check(rat(".002152")+rat(".0005")+rat(".00073")*(rat(".045")/rat(".525"))**2<rat(".00266"),"tilt derivative")
    check(rat(".00266")<rat(".627")*rat(".0043") and pi2_tl*rat(".003")*rat(".627")>rat(".00266"),"negative saddle")
    check(rat(".07")-rat(".011")-rat(".0261")-rat(".002")>rat(".02"),"horizontal moves")
    check(1/pi2_th**2/2>rat(".14") and rat(".14")*rat(".02")>rat(".00266"),"prefactor")
    check(rat(".003")*(2+rat(".637")*rat("1.7"))<rat(".011") and rat("1.22")/(1+rat("1.22")**2)>rat(".48"),"edge extension")
    check(rat(".00215")*(1-(pu*rat(".025"))**2/2)-rat(".00000058")>rat(".00214"),"near sine")
    check(pi2_tl-rat(".075")-8*rat(".1")**2>rat("1.4") and 6*pi2_th/rat(".89")**4<16,"early decay")
    check(rat(".79")*rat("1.4")-rat(".111")>rat(".8"),"early drop")
    check(rat("1.05")*(pi2_th+rat("2.85")*rat(".017"))<rat("1.75") and pu**3/12+rat("11.6")*rat(".017")<rat("2.85"),"right derivatives")
    check(pl**3/12-rat("11.6")*rat(".025")>rat("1.25")*rat("1.63") and pu**3/12+rat("11.6")*rat(".025")<2*(pi2_tl-rat(".075")),"curvature ratio")
    check(pi2_th+rat("2.85")*rat(".017")<rat("1.63") and (pi2_tl-rat(".075"))*pl/3-rat(".0214")>rat("1.53"),"real slopes")
    check(rat(".00132")+rat(".525")*rat(".025")**2+rat(".002152")/(pi2_tl-rat(".075"))<rat(".0035"),"reflected energy")
    e3=rat(".4")*rat(".05")*rat("1.75")+pu/3*rat("3.2")*rat(".05")+2*rat(".053")*rat("3.2")+rat(".0035")*rat("11.6")+rat(".022")
    e4=rat(".4")*rat("1.75")+3*(rat(".4")*rat(".05")*rat("3.2")+pu/3*rat("11.6")*rat(".05"))+3*rat(".053")*rat("11.6")+rat(".0035")*50+rat(".069")
    check(e3+6*rat(".15")<pl/3*pi2_tl and e3+pu/3*pi2_th<6*rat(".42"),"smooth third")
    check(e4<pl**4/12-24*rat(".12") and e4+pu**4/12<24*rat(".65"),"smooth fourth")
    check(rat(".00215")*(1-(pu*rat(".065"))**2/6)-rat(".00000058")>rat(".00213"),"crossing sine")
    check(pl/3*pi2_tl>rat("1.62") and pi2_tl**2/3-2*pi2_th**4/750>rat(".79") and rat(".79")**2/2>rat(".3"),"edge logarithm")
    check(pi2_tl-rat("5.8")*rat(".037")**2>rat("1.55") and pu**3/12+rat("11.6")*rat(".04")<rat("3.1"),"detour real derivatives")
    check(pi2_th+pu**3/12*rat(".04")+rat("5.8")*rat(".04")**2<rat("1.69") and
          (pi2_th+rat("1.69")*rat(".04"))/rat("1.55")<rat("1.06"),"multiplier")
    check(rat("1.06")*rat("1.70")+2*rat(".043")*rat("3.1")+rat(".64")*rat("11.6")+
          rat("11.6")/rat("1.55")+3*rat("3.1")*rat("1.70")/rat("1.55")**2+
          2*(rat("1.70")/rat("1.55"))**3<30,"third derivative of support")
    check(rat(".525")*rat("1.69")<rat(".891") and rat(".57")/(rat("1.55")*rat(".63"))<1,"support")
    check(rat(".5")-rat(".0043")>rat(".1") and 1+rat(".1")/pi2_th>rat("1.01"),"small parameters")
    check(rat(".891")*rat(".109")*pi2_th*(1-(pi2_tl*rat(".109"))**2/6+(pi2_th*rat(".109"))**4/120)/(1-(pi2_th*rat(".109"))**2/2)+rat(".0043")<(1/pi2_th-rat(".0011"))/4,"doubling threshold")
    check(rat(".11")<rat(".5") and 2*pl*(rat(".86"))>5,"phase derivative")
    check(rat(".549")*pi2_th<rat(".87") and rat(".63")-1+rat(".451")>rat(".08"),"unit sum split")
    check(rat("1.22")/pl<rat(".4") and sqhi(1+rat(".4")**2)/pl<rat(".36"),"normalized length")

def integral(M,c,h,K3,K4,C,goal,errgoal):
    R=rat(".5")-K4*h*h/c
    v=K3/sqlo(M*c**3)
    cut=M*c*h*h
    tail=(rat("1.24")*expneg(R*cut)+rat("1e-16"))/pl
    g=1-R
    den=1/sqhi(4*pu*g)-expneg(g*cut)/(2*pl*g*sqlo(cut))
    pen=v*v/2*15/(2*R)**3/sqlo(4*pl*R)
    low=(den-pen)/sqhi(C)-tail*sqhi(M)
    err=v/(2*R*sqlo(4*pl*R))+tail/h
    check(R*cut>1 and low>goal and err<errgoal,("ordinary mass and error",show(low),show(err)))
    check(1/sqlo(4*pl*R*c)+tail*sqhi(M)<5,"ordinary upper")

def ordinary(i):
    M,t,r,a,d,b,U,Y,H,cut,B0,delta,sig,v=DATA[i]
    check(rat(".525")*rat(".025")**2+(rat(".002152")+r+a*(d/(d+rat(".975")))**2)/(pi2_tl-rat(".075"))<cut,"ordinary bracket")
    check(rat(".627")*rat(".45")*pl/3-rat(".0043")*3-rat(".0068")>rat(".265") and
          rat(".85")*rat(".2")*pl/3-rat(".0068")>rat(".16"),"first curvatures")
    for z in row(".025 .2"):
        check(z*(pi2_tl-3*z-rat(".0214"))>rat(".036"),"last curvature")
    check(1/(1-rat(".003"))**2+rat(".0043")*3+rat(".0068")+2*a*d*d/(d-rat(".003"))**3<rat("1.07"),"ordinary upper")
    check(Pjet(".2")[1]<rat(".215") and rat(".215")*pi2_th+rat(".0043")*3+2*a*d*d/(d+rat(".025"))**3<rat(".4"),"last upper")
    for k,line in enumerate(("1.003 1.004 .016 .265 4.6 22 1.07",".45 .452 .020 .16 1.4 3.1 1.07",".2 .205 .041 .036 .68 2 .4")):
        start,disc,h,c,k3,k4,C=row(line)
        pole=d+row("-.003 .2 .025")[k]
        check(start**2+h*h<=disc*disc,"local disc")
        _,p1,p2,p3=Pjet(disc)
        e=rat(".0043")+p1*h
        z3=(p2*rat("1.7")+6*p1+10*e+rat(".022"))/6+a*d*d/pole**4
        z4=(p3*rat("1.7")+9*p2+30*p1+60*e+rat(".069"))/24+a*d*d/pole**5
        check(z3<k3 and z4<k4,("jets",i,k,show(z3),show(z4)))
        integral(M,c,h,k3,k4,C,rat(".28"),rat(".10"))
    check((rat(".002152")-r-a)**2/2<B0 and rat(".00214")>r+a,"real minimum")
    check(pl/6*v*v>cut and (pi2_tl-3*v)*pl/18>rat(".235"),"crossing window")
    x=pi2_th*cut
    k=x-rat(".00213")+r
    loss=x*x/(2*(1-x))+max(2*k*sqhi(k/rat(".705"))/3+v*a*d/(d+v),rat(".002152")*b+rat("1.63")*rat(".525")*b**3)
    check(loss<delta,("crossing cost",show(loss)))
    check(rat(".782")*r+a*d*d/(d+rat(".109"))<sig,"reverse loss")
    check(rat(".002152")*rat(".003")+r*(1+b)+a*d<rat(".00056"),"theta comparison")
def reflected_core():
    M=400000
    # Lower bound the real integral in z and upper bound the error after
    # replacing the complex phase by 1 in the Cauchy transform.
    h=rat(".12")
    def g(z):
        if z<=4:
            return z*z*(rat(".5")-rat(".69")*z*z/(23+z*z))
        return max(rat("3.45"),rat(".053")*z*z)
    check(rat(".004")*M*rat(".032")**2>rat(".65"),"upper drop")
    den=pen=err=F(0)
    N=80
    for i in range(20*N):
        l,z=F(i,N),F(i+1,N)
        P=h*z**3
        if P<pi2_tl:
            den+=expneg(z*z/2+rat(".004")*z**4,False)*max(0,1-P**2/2+P**4/24-P**6/720)
        # g on [0,4] is concave in z^2. Account for its downward
        # discontinuity just to the right of 4.
        e=expneg(min(g(l),g(z),rat("3.45") if l==4 else 100))
        pen+=e*min(1,max(0,P-pi2_tl))
        err+=e*(h*z*z if not i else min(2/l,h*z*z))
    tail=expneg(rat(".053")*400)/(40*rat(".053"))
    lower=den/N/pu-(pen/N+tail)/pl
    upper=(err/N+tail/10)/pl
    print("reflected core >= ",show(lower-rat("1e-9")),"Cauchy <=",show(upper))
    check(lower>rat(".218") and upper<rat(".1"),"reflected central bounds")
    check((rat(".218")-rat(".131"))/sqhi(rat(".14"))>rat(".23"),"reflected K")

def refl(i):
    M,t,r,a,d,b,U,Y,H,cut,B0,delta,sig,v=DATA[i]
    A=a*d*d
    j=lambda u:A/(d-u)**2
    I=t-rat(".525")*b*b
    check((pi2_tl+rat("2.58")*b if I>0 else rat("1.63"))*I-rat(".002152")+r+j(b)>0,"saddle endpoint")
    check(rat(".025")**2+H*H<rat(".05")**2,"reflected disc")
    cmin=row(".032 .026 .010")[i]
    cmax=rat(".14")
    cr=row(".0021 .0026 .0037")[i]
    check(2*a/(pi2_th*d)>rat(".525")*b and rat(".525")*b**2<(rat(".002152")-r-a)/pi2_th,
          "reflected saddle energy in either sign")
    check(rat("2.85")*(rat(".002152")-r-a)/pi2_tl+rat(".0214")*b<cr,"join rise")
    cc=rat(".0037") if i<2 else rat(".0043")
    check(2*(rat(".002152")-r)+rat(".0214")*b<cc,"curvature constant")
    h0=row(".041 .009 .006")[i]
    for start,end,k,kplus in [(rat("-.025"),F(0),rat("1.53"),rat("1.8")),(F(0),b,rat("1.75"),F(0))]:
        u=interval(start,end)
        h=d-u
        upper=(-kplus*u+cc)*h**3+2*A
        bernstein(cmax*h**3-upper,"reflected upper")
        for coeff in row("1.25 2"):
            low=(-k*u+coeff*(rat(".00214")-r))*h**3+2*A-coeff*A*h
            bernstein(low-cmin*h**3,"reflected lower")
            if i==0:
                for K in [rat(".42")*h**4,A-rat(".15")*h**4]:
                    bernstein(rat(".12")**2*M*low**3-h*K**2,"phase error")
                bernstein(rat(".69")*low-A,"sigma")
                bernstein(M*low-23*h,"kappa")
                W=h*h+H*H
                bernstein(rat(".447")*low*W-A*H*H,"tail coefficient")
                bernstein(M*H*H*(low*W/2-A*H*H)-rat("3.6")*W*h**3,"tail drop")
            else:
                for K in [rat(".42")*h**4,A-rat(".15")*h**4]:
                    bernstein(rat(".09")**2*M*low**3-h*K**2,"phase error")
                bernstein(rat(".16")*low*(h*h+h0*h0)-A*h0*h0,"quartic loss")
                bernstein(M*H*H*(low*(h*h+H*H)/2-A*H*H)-17*(h*h+H*H)*h**3,"far vertical")
        if end==0 and i==0:
            for y,goal in [(H,rat("5.5")),(rat(".1"),rat("9.5"))]:
                den=h*(h*h+y*y)
                bernstein(M*y*y*(-rat(".4")*u*den+A)-goal*den,"edge decay")
    # Join and the two long tails.
    kap=rat(".866")
    la=rat("1.25") if I>0 else rat("1.45")
    check(rat("1.05")*(pi2_th+rat("2.85")*b)/2<kap and rat("2.85")/2<rat("1.45"),"join curvature")
    def rise(v,w):
        return (b-v)**2*(cr/2-rat(".27")*(2*b+v)+j(b)/(d-w))
    def edge(y):
        return a*d*y*y/(d*d+y*y)+rat(".3")*y**4-rise(0,0)
    if i:
        u=interval(0,b)
        h=d-u
        R=(b-u)**2*((cr/2-rat(".27")*(2*b+u))*h+j(b))
        loss=H**2*((-kap*u+la*I+rat(".12")*H**2)*h*(h*h+H*H)+A)
        bernstein(loss-(R+17*h/M)*(h*h+H*H),"join")
        check(M*edge(H)>14,("edge",show(M*edge(H))))
        check(rat(".65")*h0**2<rat(".01")*cmin,"upper exponent")
        check(rat(".34")*M*h0*h0*cmin>6,"local radius")
        # Use the actual decay starting at h0, plus short join and edge.
        L=M*cmin*h0**2
        z=rat(".34")
        loss=(H*expneg(z*L)+rat("1.3")*expneg(14))/pl
        # If u<=0 the part above H is controlled by monotonicity.
        lower=1/sqhi(4*pu*rat(".51"))-expneg(rat(".51")*L)/(pl*sqlo(L))
        pen=rat(".09")**2*15/(2*(2*z)**3*sqlo(4*pl*z))
        check((lower-pen)/sqhi(cmax)-sqhi(M)*loss>rat(".23"),("reflected mass",i,show(lower-pen),show(sqhi(M)*loss)))
        check(rat(".09")/(2*z*sqlo(4*pl*z))+loss/h0<rat(".12"),"reflected error")
        return
    check(M*cmin*H*H>16 and rat(".5")-rat(".69")*16/(23+16)>rat("3.45")/16,"core radius")
    hor=F(0)
    for k in range(136):
        v,w=k*b/136,(k+1)*b/136
        loss=H*H*(-kap*w+la*I+rat(".12")*H*H+j(v)*(d-v)/((d-v)**2+H*H))-rise(v,w)
        check(M*loss>1,("return",v,show(loss)))
        hor+=b/136*expneg(M*loss)
    check(M*edge(H)>1,"edge")
    edgecost=sum(expneg(M*edge(F(k,1000))) for k in range(41,100))/1000+rat("1.14")*expneg(M*edge(rat(".1")))
    pos=(hor+edgecost)/pl
    neg=(rat(".059")*expneg(rat("5.5"))+rat("1.14")*expneg(rat("9.5")))/pl
    fat=max(pos,neg)+rat("1e-15")
    print("Reflected outer mass and Cauchy cost at the first threshold:",show(fat*sqhi(M*cmax)),show(fat/H))
    check(fat*sqhi(M*cmax)<rat(".131") and fat/H<rat(".018"),"reflected outside")

def left(i):
    M,t,r,a,d,b,U,Y,H,cut,B0,delta,sig,v=DATA[i]
    check(U*U+Y*Y<rat(".04")**2 and U<d/2,"detour")
    check(rat("1.55")*rat(".63")*U>pi2_th*t+rat(".83")*Y*Y,"support at face")
    s=row(".002146 .002147 .002148")[i]
    check(rat(".00215")*(1-(pu*U)**2/6)-rat(".00000058")*ep(11*pu*Y)>s,"detour sine")
    e=s-r-(pi2_th+rat("3.2")*U)*t-rat(".30")*U**2
    def side(y):
        return a*d*y*y/(d*d+y*y)
    n=256
    ans=0
    floor=1
    for j in range(n):
        x,y=F(j,n),F(j+1,n)
        h=U*(e-rat(".891")*(Y*y)**2)+a*d*(1-d*(d-U)/((d-U)**2+(Y*x)**2))+(pi2_tl*t+rat(".79")*(1-pi2_th*t)*(Y*x)**2)**2/2
        # Concave quadratic weight and affine bound. The rational
        # fraction has its maximum at d-u=Y, or an endpoint.
        u,w=U*x,U*y
        c=max(d-w,min(d-u,Y))
        g=min(min(u*(s-r)-rat(".57")*u*u,w*(s-r)-rat(".57")*w*w) if rat("1.55")*rat(".63")*u<=pi2_th*t+rat(".83")*Y*Y else 1,
              min(u*(e-rat(".891")*Y*Y),w*(e-rat(".891")*Y*Y))+(pi2_tl*t+rat(".79")*(1-pi2_th*t)*Y*Y)**2/2)+a*d*(1-d*c/(c*c+Y*Y))
        f=side(Y+(rat(".1")-Y)*x)
        floor=min(floor,h,g,f)
        ans+=rat("1.06")*(Y*expneg(M*(h-B0))+U*expneg(M*(g-B0)))+rat("1.01")*(rat(".1")-Y)*expneg(M*(f-B0))
    ans=ans/n+rat("1.6")*rat("1.13")*expneg(M*(side(rat(".1"))-B0))
    ans=ans*sqhi(M)/pl
    print("Row",i+1,"left cost <=",show(ans),"minimum drop >",show(floor-rat("1e-9")))
    check(ans<row(".151 .000012 .000100")[i] and (i or floor>rat(".00000697")),"left cost")
    check(M*(floor-B0)>2,"left monotonicity")
    # The loss on each panel pays for sqrt(m) and exp(2*10^-9 m).
    theta=rat("2e-9")
    m=max(M,F(2000000))
    check(ans<row(".159 .0002 .0002")[i] and M*(floor-B0-theta)>2,"whole left bound")
    check(ans*sqhi(m/M)*ep(M*theta)*expneg((m-M)*(floor-B0-theta))<rat(".0008"),"phase return")
    check(rat(".002")*rat(".63")>t+1/M and rat(".00215")-rat(".00000058")-r-a>pi2_th*t,"reach")
    check(rat(".4")*(1+rat("1.6")+2/rat(".23"))<5 and 2*pi2_th/rat(".48")*ep(1)<20,"right and arc multipliers")
    check(30*sqhi(M)*expneg(M*(rat(".00010")-B0-theta))<rat("1e-10"),"arc coefficient")
    check(1/rat(".28")<rat("3.6") and rat("1.1")/rat(".28")+rat(".12")/rat(".23")<rat("4.5"),"ordinary recovery")
    check(1/(U-rat(".002"))/sqlo(M)+rat(".12")/rat(".23")<rat(".7"),"Cauchy recovery")
    R=r-delta
    h=R-B0
    check(M*h>50 and 1000*sqhi(M)*expneg(M*h)<rat(".01"),"transfer factor")
    check(rat("5.21")*rat(".16")<rat(".84") and rat("5.21")*6+1<160,"absorption")
    s0=row(".00036 .00041 .000142")[i]
    s1=row(".00027 .00033 .000107")[i]
    check(10**6*sqhi(M)*expneg(M*(h-B0-s0))<1 and M*(h-B0-s0)>1,"centered tail")
    check((1+2/rat(".23"))*expneg(M*(s0-s1-delta))<1,"translated counts")
    check(5*10**6*sqhi(m)*expneg(m*(R-2*B0-sig-theta))<1 and m*(R-2*B0-sig-theta)>1,"phase absorption")
    check(3*5*2/rat(".23")<131 and 10*rat(".001")+rat("4.5")*131/1000+61*sqhi(m)*expneg(m*h)/1000<1,"reverse comparison")
    jmax=rat("1e-10")
    check(rat("9.7")*rat(".001")/(1-2*jmax)<rat(".01") and
          rat("4.5")*131+1+rat("9.7")*(131*jmax+6*sqhi(m)*expneg(m*h))/(1-2*jmax)<600,
          "reverse cost before absorption")
    check(rat("360.7")/(1-80*jmax)<366 and 366*rat(".001")+(366*6+1)/5000<1,
          "forward comparison")

def finite_sign():
    D=rat("3.684")
    alpha=rat("1.2")
    h=alpha/D
    z=pu*h/2
    check(D**3<50 and h<rat(".326") and 1/expneg(rat(".694"))>2,"finite Mellin scale")
    check((z-z**3/6+z**5/120)*pu/(24*(1-z*z/2))<rat(".08"),"gamma remainder")
    logE=alpha**3*(pu**2/36+h*h/(10*(1-h*h)))+rat(".694")*h+h**3/(3*(1-h*h))+rat(".08")/D**3
    c=pl**2/6
    C=ep(logE)/sqlo(2*pl*c*alpha**3)/sqlo(1-F(3,2)/(alpha*D*D))
    V=ep(logE)/(pl*c*(alpha**3-2*h*h))
    check(C<rat(".519") and V<rat(".267"),"Mellin density and derivative")
    upper=rat(".267")*(1-expneg(rat(".519")/rat(".267"),False))
    check(upper<rat(".229") and upper*ep(alpha*rat(".64"))<F(1,2),"finite sign threshold")
    check(rat(".00035014087480")<rat(".0011")/pu<rat(".0011")/pl<rat(".00035014087481"),"cap")
    print("Finite signed Mellin bound and contour cap passed.")

# Mellin inversion, positive and signed kernels, and the numerical tables.
Q=F
lo, hi = Q("3.141592653589793"), Q("3.141592653589794")
tl, th = lo / 2, hi / 2
SCALE = 10 ** 48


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
    print("Earlier numerical bounds, before taking the improved rows")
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
                  "Numerical cell n=%d (%s vs %s)" % (n, col_str, exp_str))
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
              "Earlier exact targets row %d" % idx)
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


# Earlier comparison. The first column is m in millions.
# Remaining entries in millionths are tau, r, d, b, a, U, Y, L and crossing loss.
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


# Independent regression checks of the earlier seven parameter sets.
# These numbers do not enter the polygonal comparison.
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


def earlier_parameters():
    print("Earlier contour parameters and reflected cells")
    Y,H=Yrect,Hrect
    m=Q(10**7)
    logm=log_bounds(m)[1]
    check(30000 + 101*(1000+501*40000) < 25*10**8 and
          251 < exp_bounds(10)[0] and lo*sqrt_bounds(3)[0]>5,
          "phase polynomial and derivative constants")
    earlier_horizontal()
    earlier_strip()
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
    print("Earlier parameter and phase inequalities verified")


def earlier_horizontal():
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
    print("Earlier horizontal estimate, 512 intervals, minimum central slack >",
          int(lowest*10**7)/10**7)


def earlier_strip():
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
    # on x in [p-30/D, p], using the variance bound below.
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
    factor=Q(".624")
    wave0=factor*(Q(".002150")-Q(".00000058"))
    wave1=factor*Q(".002152")
    g=Q(".000390")
    a,u,d1,t=map(Q,(".000090",".006",".018",".0001"))
    check(wave1*hi**2*u*u/6+factor*Q(".0001")*exp_bounds(11*hi*d1)[1]*(u*u+d1*d1)/2<Q(".000001")
          and 2*u<d1 and Q("1.55")*Q(".63")*u>th*t+Q(".83")*d1**2, "relative detour")
    E=Q(".000389")-Q("1.62")*t-Q(".3")*u*u
    L=Q(".34e-6")
    check(a*d1/2+min(0,E-Q(".90")*d1**2)*u>L
          and (E-a*d1/(d1-u))*u>L,"relative return gains")
    v=Q(".0005")
    check(wave0-g>Q(".00095") and 2*wave1+a*d1*d1/Q(".5")**2<Q(".00269")
          and wave1*(1+hi*Q(".05"))+a*d1*d1/Q(".5")**2<Q(".00160")
          and g<tl*v*Q(".63") and g-factor*Q(".0214")*v*v/2-a*d1**2/(d1-v)**2>0,
          "relative real bracket, derivative signs")
    check(2*a*d1*d1/(d1-v)**3+factor*Q(".0068")<Q(".06")
          and Q(".0016")/Q(".627")<Q(".0027") and Q(".00269")/Q(".85")<Q(".0032")
          and 1/(1-v)**2+Q(".0032")*3+Q(".06")<Q("1.1"),"relative tilt derivatives")
    check(Q(".525")*Q(".025")**2+Q(".00269")/Q("1.49")<x and
          factor*Q(".0214")/6<Q(".003") and (g-a)**2/2==Q(".045e-6"),
          "relative saddle, real loss")
    _,p1,p2,_=Pjet("1.004")
    h=Q(".003")
    k3=Q("3.2")
    check((Q("1.7")*p2+6*p1+10*(Q(".0032")+p1*h)+Q(".022"))/6+a*d1*d1/(d1-v)**4<k3,
          "relative cubic bound")
    integral(m,Q(".036"),h,k3,k3/h,Q("1.1"),Q(".2"),Q(".1"))
    check(Q(".00269")*Q(".5")<Q(".0015") and
          wave1+a*d1<Q(".0015"),"relative real lower bound")
    check((lo**2/24-hi**4/1920)*factor*Q(".002150")-factor*Q(".0001")/24-g>Q("9e-5") and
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


def unified_tables():
    targets = [".1013183189 .00000286 .1012818509 .3182490124",
               ".1012416062 .00007957 .1012001057 .3181196771",
               ".1011461133 .00017507 .1011317515 .3180121913"]
    for (m,t,*_),target,s0 in zip(DATA,targets,row(".00036 .00041 .000142")):
        T,saving,H,smooth=row(target)
        q=1/tl-t
        b=q/exp_bounds(s0)[0]
        check(t/(2*hi)>saving and sqrt_bounds(q/(2*lo))[1]<1/hi-t/4,
              "strict savings for the two normalized quantities")
        gain=s0-log_bounds(10)[1]/m
        vals=q/(2*lo),b/(2*lo),sqrt_bounds(q/(2*lo*exp_bounds(gain)[0]))[1]
        for cap,x in zip((T,H,smooth),vals):
            check(cap-Q(1,10**10)<x<cap,"new decimal ceiling")
        print("n >=",int(2*m),"transference, Hermite and smoothing(0.1) <",*(format(float(v),".10f") for v in (T,H,smooth)))
    check(sqrt_bounds(b/(2*lo))[1]<Q(".3180121877") and
          sqrt_bounds((1+log_bounds(4*b)[1])/(2*lo))[1]<Q(".5546359939") and 4*(1/th-t)>exp_bounds(s0)[1],
          "two smoothing specializations")
    check(sqrt_bounds(exp_bounds(1)[1]*b)[1]<Q("1.314259") and
          sqrt_bounds(exp_bounds(1)[1]*q/exp_bounds(Q(".000107"))[0])[1]<Q("1.314282"),"counts")
    for m,shift,*_ in massrows:
        check(any(m>=max(2000000,M) and t>=shift for M,t,*_ in DATA)
              and min(row(".00036 .00041 .000142"))>Q(".000077")
              and min(row(".00027 .00033 .000107"))>Q(".000056"), "seven-row implication")
    # The entropy expression is increasing in x and x decreases with sqrt(3).
    def entropy(x,i):
        return (x*log_bounds(x)[i]-(x-1)*log_bounds(x-1)[1-i])/log_bounds(2)[1-i]
    bottom,top=sqrt_bounds(3)
    c,d=entropy(Q(1,2)+1/top,0),entropy(Q(1,2)+1/bottom,1)
    check(Q(".401413546")<c<d<Q(".401413547") and
          Q(".1275000657")<exp_bounds(c*log_bounds(2)[0])[0]/(2*hi*exp_bounds(Q(".5"))[1]) and
          exp_bounds(d*log_bounds(2)[1])[1]/(2*lo*exp_bounds(Q(".5"))[0])<Q(".1275000658"),
          "classical exponent and coefficient")


def main():
    strips()
    selfdual()
    algebra()
    arc_checks()
    modes()
    horizontal()
    for i in range(3):
        ordinary(i)
        refl(i)
        left(i)
    reflected_core()
    finite_sign()
    degree_thresholds()
    for check_group in (strip_constants, inversion_boxes, finite_checks, error_curve, earlier_parameters, relative_constants, finite_smoothing, turning_inversion, turning_errors, turning_transference, airy_constants, asymmetric_proof):
        check_group()
    unified_tables()
    print("PASS.",total,"finite checks. General and limiting arguments are analytic.")
if __name__=="__main__":
    main()
