"""Interval check of the matched multiplier in DUST.md, independent of ODE samples."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

S = 10**14


class Box:
    """Closed intervals, endpoints in units 1/S, with exact integer operations."""
    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, y):
        return Box(self.lo+y.lo, self.hi+y.hi)

    def __sub__(self, y):
        return Box(self.lo-y.hi, self.hi-y.lo)

    def __mul__(self, y):
        v = (self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return Box(min(v)//S, -((-max(v))//S))

    def __truediv__(self, y):
        assert y.lo > 0
        return self*Box(S*S//y.hi,-((-S*S)//y.lo))

    def sqrt(self):
        assert self.lo > 0
        return Box(isqrt(S*self.lo), isqrt(S*self.hi)+1)


def box(x,y=None):
    a,b = Q(str(x))*S,Q(str(x if y is None else y))*S
    assert a.denominator == b.denominator == 1
    return Box(int(a),int(b))


one,two,three,four = (box(j) for j in (1,2,3,4))
m,mu = box(.489057,.489059),box(9.391,9.402)
assert Q(1,2)*Q('0.9781151496823585') > Q('.489057')
assert Q('1.000001')/2*Q('0.9781151496823585') < Q('.489059')
assert (box(1.61)*box(1.61)*(one+box(1.61)*box(1.61))).hi < mu.lo


def forms(R,v):
    """Pairs of energy and growth coefficients, both scaled by exp(y)."""
    F = one+R*R
    d = two*m/(R*R)
    H = mu/(four*m)+d/two
    P = (H*H-F).sqrt()
    L = H+P
    rate = H/(F*P)
    # Derivatives with respect to inward radius loss, at fixed y.
    Hd = d/R
    Ld = Hd+(H*Hd+R)/P
    boost = (one+v)/(one-v)
    U,V = boost*(one-d/L),one-d*L/F
    Ud = boost*d/L*(Ld/L-two/R)
    Vd = box(0)-d*L/F*(two/R+Ld/L+two*R/F)
    a,b = (U+V)/two,(U-V)/two
    ad = (Ud+Vd)/two
    assert a.lo > 0 and U.lo > 0
    # V is positive in the exterior. Cells below the horizon are immaterial.
    V = Box(max(0,V.lo),max(0,V.hi))
    g = rate*b/R
    yield a,ad-four*g
    yield a,ad+two*g
    yield a,ad+two*(two*F-one)*g
    yield U,Ud+b/R-F*g
    yield V,Vd-b/R-F*g
    yield three*F*g


def coefficient(R,v):
    p,q,angular,plus,minus,cross = forms(R,v)
    off2 = max(cross.lo**2,cross.hi**2)
    def good(j):
        # j/10000 times energy minus growth must be positive semidefinite.
        for e,k in (p,q,angular):
            if j*e.lo < 10000*k.hi:
                return False
        aa = j*plus[0].lo - 10000*plus[1].hi
        bb = j*minus[0].lo - 10000*minus[1].hi
        return aa >= 0 and bb >= 0 and aa*bb >= off2*10000**2

    lo,hi = -1,20000
    assert good(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if good(mid):
            hi = mid
        else:
            lo = mid
    return hi


def integral(vmax):
    rates = []
    for j in range(1610,4697):
        R=Box(j*(S//1000),(j+1)*(S//1000))
        rates.append(max(coefficient(R,v) for v in (box(-.017),box(vmax))))
    return Q(sum(rates),10**7),Q(max(rates),10000)



def verify():
    def r(x):
        return Q(str(x))
    assert r(.01332)*r(5.5)<r(.074)
    assert r(.01332)*r(.48)<r(.007)
    # Collar r>=3, energy lower bounds and length in the joined x coordinates.
    assert Q(mu.hi,4*m.lo)+Q(m.hi,S)/9 < 5
    assert 4*Q(m.hi,S)*5/90 < r(.11)
    assert (1-r(.074))*r(.89)**2 > r(.82)**2*(1+r(.074))
    assert 3*(10-Q(mu.hi,S)/9)>26
    ratio=(r(4.542)-3)/(1+3*r(4.542))
    assert ratio-ratio**3/3 > r(.104)
    trace=2/(r(.82)*26*8*r(.104)*(1-8*r(.104)**2/3))
    for v,budget,outer,factor,wall in [
        (0,.112,1.143,1.279,.15),
        (.007,.130,1.156,1.317,.155),
        (.074,.511,2.431,4.053,.48)
    ]:
        val,peak=integral(v)
        assert val<r(budget)
        term=total=Q(1)
        for j in range(1,12):
            term *= r(budget)/j
            total += term
        total += term*r(budget)/(12-r(budget))
        assert r(outer)*total<r(factor)
        assert trace*r(factor)<r(wall)
        print('speed ceiling',v,'integral',float(val),'peak',float(peak),
              'annulus factor',factor,'trace factor',wall)


if __name__=='__main__':
    verify()
