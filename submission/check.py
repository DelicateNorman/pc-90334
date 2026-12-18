"""Rational outward enclosures, Python standard library only. Run without -O."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")
B = 10**30


def iv(t):
    return t if isinstance(t, I) else I(t)


class I:
    def __init__(self, a, b=None):
        self.l = Q(Q(a)*B // 1, B)
        self.h = -Q(-Q(a if b is None else b)*B // 1, B)
        assert self.l <= self.h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        b = iv(b)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-iv(b))

    def __rsub__(self, b):
        return iv(b) + (-self)

    def __mul__(self, b):
        b = iv(b)
        p = [x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(p),max(p))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = iv(b)
        assert b.l > 0
        return self * I(1/b.h,1/b.l)

    def __rtruediv__(self, b):
        return iv(b)/self

    def sqrt(self):
        assert self.l >= 0
        return I(Q(isqrt(int(self.l*B*B)),B),Q(isqrt(int(self.h*B*B))+1,B))

    def __str__(self):
        n = 10**14
        return f"[{self.l*n//1}, {-(-self.h*n//1)}] e-14"


def log_small(q):
    assert 1 <= q <= 2
    z = (I(q)-1)/(q+1)
    s, u = I(0), z
    for j in range(34):
        s += 2*u/(2*j+1)
        u *= z*z
    return s + I(0, (2*u/69/(1-z*z)).h)


LN2 = log_small(Q(2))


def log_point(q):
    assert q > 0
    k = 0
    while q < 1:
        q *= 2
        k -= 1
    while q > 2:
        q /= 2
        k += 1
    return k + log_small(q)/LN2


def log2(t):
    return I(log_point(t.l).l,log_point(t.h).h)


def hashing(q):
    return 1 + sum(t*log2(t) for t in q)


# a,b,c+,c- or (tau,v,N); filter ratios; program; strict floor in 10^-9.
CASES = [
    ("A","2.2 3.6 2.3 -2","1.84","1","20",9252746),
    ("B","2 2.8 1.8 -1.5","1.64","1.04","200",4400489),
    ("C",".50 .225 .8","1.16","1.36","2000",2214307),
    ("D",".60 .32 1","1.2","1.28","2000",1363071),
    ("E","1 .45 .8","1.44","1","200",7290593),
]


def standard(spec):
    t = list(map(I,spec.split()))
    if len(t) == 4:
        return t
    tau,v,N = t
    c = 2*(tau*N*(N+1)).sqrt()
    return 1+2*N,1+2*(tau*N+v),c,-c


def block(spec):
    a,b,c,d = standard(spec)
    # In grouped order q,p use P-Q^{-1} > 0, then check PT fails.
    D = a*b-c*c
    assert a.l > 0 and D.l > 0
    l,r = a-b/D,b-a/D
    assert l.l > 0 and (l*r-(d+c/D)*(d+c/D)).l > 0
    assert (l*r-(d-c/D)*(d-c/D)).h < 0
    # Vacuum-normalized block: A=p10, B=p01, C=pair, J=exchange.
    u,w = (a+1)*(b+1)-c*c,(a+1)*(b+1)-d*d
    A = 1-(b+1)*(1/u+1/w)
    B1 = 1-(a+1)*(1/u+1/w)
    C,J = c/u-d/w,c/u+d/w
    return 4/(u*w).sqrt(), A,B1,C,J,A*B1+C*C+J*J


def witness(spec,r,s,order):
    p0,A,B1,C,J,T = block(spec)
    r,s = I(r),I(s)
    assert r.l >= 1 and s.l >= 1
    even,odd = 1+r*r*s*s*T, r*r*A+s*s*B1
    p = p0*(even+odd)/(r*r*s*s)
    u,v = 2*r*s*C,2*r*s*J
    q = [t/(2*(even+odd)) for t in (even+u,odd-v,odd+v,even-u)]
    assert q[0].l > Q(1,2) and p.h < 1
    for i in order:
        assert i in "02"
        a,b,c,d = q
        if i == "2":
            b,c,d = d,b,c
        S = (a+b)*(a+b)+(c+d)*(c+d)
        q = [t/S for t in (a*a+b*b,2*c*d,c*c+d*d,2*a*b)]
        p *= S/2
    assert all(t.l > 0 for t in q) and sum(q).l <= 1 <= sum(q).h
    return p*hashing(q)


def step(d,x):
    t = x+(1-x)*d
    return 2*d*(1-x+x*d)/(1+t*t), (1+t*t)/4


X = ((2*I(2).sqrt()-1).sqrt()-1)/I(2).sqrt()


def check_constants():
    z = 2*X/(1+X*X)
    y = 1-X-z
    assert Q(".24903") < X.l < X.h < Q(".24904") < y.l < y.h < z.l < z.h < Q(".6")
    alpha = 2*log2(4/(1+X*X))
    print("x =", X, "exponent =", alpha)
    assert Q("3.82637782") < alpha.l < alpha.h < Q("3.82637783")
    gates = [100,139,193,266,360,470,590,710,800]
    for a,b in zip(gates,gates[1:]):
        assert step(I(Q(a,1000)),I(".24904"))[0].l > Q(b,1000)
    assert hashing([I(".9")]+[I(".1")/3]*3).l > Q(1,3)


def near():
    p0,A,B1,C,J,T = block(".5 .499 .01")
    f = (1+T+2*C)/(2*(1+T+A+B1))
    assert f.h < Q(".409") and C.l > 0 and J.l <= 0 <= J.h
    g = ((A-B1)*(A-B1)+4*C*C).sqrt()
    a = (1-(A-B1)/g)/2
    b = 1-a
    p = p0*(1+a*A+b*B1+a*b*T)
    d = p0*((g-A-B1)/2)/p
    assert d.l > 0 and d.h < 1
    print("N: unfiltered F", f, "filtered excess", d, "filter yield", p)
    d,m = step(d,I(1)/3)
    p *= m
    k = 0
    while d.l < Q(".8"):
        assert k < 100 and d.h < 1
        d,m = step(d,X)
        p *= m
        k += 1
    print("N: 1 +",k,"rounds; final excess",d,"; rate >= 1e-18 times",p*10**18/3)
    assert (p/3).l > Q("1.07e-19")


if __name__ == "__main__":
    check_constants()
    for name,spec,r,s,order,floor in CASES:
        w = witness(spec,r,s,order)
        print(name,w)
        assert Q(floor,10**9) < w.l <= w.h < Q(floor+1,10**9)
    # A reversed word would not certify the headline rate.
    assert witness(CASES[0][1],"1.84","1","02").h < Q(".00178")
    near()
    print("Rational enclosures passed.")
