"""Quantitative phase obstruction in PHASE.md for shifted finite groups."""
from fractions import Fraction as Q
from math import comb
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(f):
    assert s.cancel(f)==0,f


def identities():
    # Binomial sideband identities with paired positive and negative frequencies.
    z = s.symbols("z")
    for n in (1,2,3,8,16):
        l = 2*n-1
        B = [Q(comb(l,n-1-j),2**(l-1)) for j in range(n)]
        assert sum(B)==1 and sum((2*j+1)**2*v for j,v in enumerate(B))==l
        poly = sum(v*(z**(2*j+1)+z**(-2*j-1))/2 for j,v in enumerate(B))
        zero(poly-((z+1/z)/2)**l)

    # Origin endpoint matching and application of the new differential operator.
    w,r,v = s.symbols("old shifted other")
    a,b,c,d = s.symbols("a b c d")
    factor = (w*w-r*r)/(r*r-v*v)
    A,B,C,D = (a-factor*c,(w*b-factor*v*d)/r,(1+factor)*c,(1+factor)*d)
    zero(A+C-a-c)
    zero(r*B+v*D-w*b-v*d)
    zero((r*r-v*v)*C-(w*w-v*v)*c)
    zero((r*r-v*v)*D-(w*w-v*v)*d)
    # Projection inequality in the bisector frame.
    zero((a*c+b*d)**2+(a*c-b*d)**2-2*d*d*(a*a+b*b)-2*a*a*(c*c-d*d))


identities()
N,D,a = 16384,Q("5.5"),Q(".14")
L = 2*N-1
Tmin,Tmax = Q("5.994"),Q("6.006")
lo,hi = Q(".522"),Q(".525")
eps,b = Q("1e-8"),Q("2.001e-8")
assert Q("3.14")/Tmax-eps>lo and Q(22,7)/Tmin+eps<hi
gap = (Tmin-D)/2-a
assert gap==Q(".107")
x = lo*gap
assert 1-x*x/2+x**4/24 < Q(".9985")
assert 2*lo-2*eps>1 and eps/lo<b and (2+eps/lo)*eps<b
B0 = Q(comb(L,N-1),2**(L-1))
assert Q(".0088")<B0<Q(".0089")
# For any tested c>0 with Nc<1, (1+c)^N <= 1/(1-Nc).
assert N*b*D<1 and Q(".9985")**L/(1-N*b*D)<Q("5e-22")
assert 2*N*b<1
assert 1/(1-2*N*b)-1<Q(".000657")
assert b+(Q(".0089")+b)*(1/(1-N*b)-1) < Q(".000004")
assert hi*a<Q("3.14")/4
angle = lo*a
assert Q(".0088")*(angle-angle**3/6)-Q(".000004") > Q(".00063")

# Weighted coefficient norm before and after moving all frequencies.
assert Tmax/(4*(1-eps)) < Q("1.502")
assert Q("1.502")*Q(".0089")*(1+L*hi**2/10000)<Q(".161")**2
assert 1/(Q("1.502")*(1+(L*hi)**2/10000))>Q(".0047")**2
assert Q(".161")+Q(".000657")/Q(".0047")<Q(".31")

# Quiet-history obstruction for exact rotations and robust higher-pair errors.
assert Q("5e-22")/Q(".00063")<Q("8e-19")
assert Q(".01")*(1-Q(".0025")**2/6)>Q(".00999")
assert (Q(".00063")*Q(".00096")*Q(".00999")-Q("5e-22")*10**11)/Q(".31")>Q("1.8e-8")
print("Low and high oscillator mismatch, spectral shifts and phase obstruction passed")
