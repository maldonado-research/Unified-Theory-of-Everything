"""Enclose the first-turn causal domain. Exact rationals and outward integer rounding."""
from fractions import Fraction as Q
from math import isqrt, factorial
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def wall():
    a, V, e, u, H = s.symbols("a V e u H")
    R = e-V-u**2/2
    mu4 = H**2 + a**-2 - e*(2+e)
    dH = a**-2-2*mu4-(1+e)*(3*u**2+4*R)
    assert s.expand(dH+2*H**2+a**-2-4*V-2*V**2+2*(e-V)**2+(1+e)*u**2) == 0

    def cs(A,t):
        # Bounds through k = 12. Every subsequent term ratio < 1/2.
        terms = [(2*A*t*t)**j / factorial(2*j) for j in range(14)]
        assert 2*A*t*t < 2
        return (sum(terms[:13]), sum(terms)+terms[13],
                t*sum(terms[j]/(2*j+1) for j in range(13)),
                t*(sum(terms[j]/(2*j+1) for j in range(14))+terms[13]/27))

    A0, Ap, Am = Q(".01272"), Q(".051204"), Q(".05108")
    A = 4*A0+2*A0**2
    assert A < Ap
    r = Q("4.7")
    cl, _, _, sh = cs(Ap,Q("2.85"))
    assert 2*(Ap-1/r**2)*sh < 2*Q(".0134")*cl
    ai = Q("4.695")
    assert Q("4.699")-r*Q(".017")*Q(".044") > ai
    delta, rate = Q(".028"), Q(".0086")
    assert (delta+4*rate)/8 < Q(".009")
    assert (rate*Q(".009")+delta**2/2)/(8*Q(".32")) < Q(".000184")
    assert 4+4*A0 < Q("4.051")
    assert A-2*Q(".00051")**2-Q("4.051")*Q(".008")*(Q(".00003")+delta/8) > Am
    b = Q(".000035")
    assert Q("4.051")*Q(".008")*rate/8 < b
    _, ch, sl, _ = cs(Am,4)
    loss = 2*r*r*(b*(ch-1)/(2*Am)+Q("1.016")*Q(".000184")*ch)
    assert 2*(Am*ai**2-1)*sl-2*Q(".0149")*ai**2*ch-loss > Q(".004")
    assert Q("2.85")/(r*Q("1.016")) > Q(".596")
    assert Q("4.05")/(Q("4.542")*Q(".996")) < Q(".896")


def quadrature():
    D, N = 10**12, 10**4
    def scaled(number):
        x = D*Q(number)
        assert x.denominator == 1
        return int(x)

    def up(a,b):
        return -(-a//b)

    lo, hi = scaled("9.391"), scaled("9.402")
    a, b = scaled(".489057"), scaled(".489059")
    assert Q("0.9781151496823585")/2 > Q(a,D)
    assert Q("0.9781151496823585")*Q("1.000001")/2 < Q(b,D)
    # L sums span [2.30,4.6931], H sums [1.85,4.6966].
    # Retarded coordinate uses opposite choices of lower/upper integrals.
    ul = uh = vl = vh = il = ih = 0
    for j in range(18500,46966):
        low, high = (D//N**2)*j*j, (D//N**2)*(j+1)**2
        ilow, ihigh = D+low, D+high
        olow, ohigh = ilow-up(hi*D,low), ihigh-lo*D//high
        mil, mih = a*D//high, up(b*D,low)
        bil, bih = lo*D//(4*b)+mil, up(hi*D,4*a)+mih
        bol, boh = lo*D//(4*b)-mih, up(hi*D,4*a)-mil
        kl = isqrt(bil*bil-ihigh*D)
        kh = isqrt(bih*bih-ilow*D)+1
        assert kl>0 and bol>0 and olow>0
        assert 100*olow > 37*ihigh and 100*(bil+kl-2*mih) > 94*(bil+kl)
        if j<46931:
            ul += ((kh+bol)*D*D)//(kh*ohigh)
        if j>=23000:
            uh += up((kl+boh)*D*D, kl*olow)
            if j<46931:
                vl += D**3//(kh*(boh+kh))
                il += bil*D*D//(ihigh*kh)
        vh += up(D**3,kl*(bol+kl))
        ih += up(bih*D*D,ilow*kl)

    ul,uh,vl,vh,il,ih = [Q(x,D*N) for x in (ul,uh,vl,vh,il,ih)]
    print("Integral diagnostics",*(round(float(v),8) for v in (ul,uh,vl,vh,il,ih)))
    assert ul > Q(".907") and uh < Q(".590")
    assert il > Q(".330") and ih < Q(".4315")
    assert Q("4.542")*Q("1.013")*(vl-Q(".0008")) > Q(".60")
    assert Q("4.7")*Q("1.033")*vh < Q(".713")
    assert (Q("4.7")-Q("4.6931"))/(1+Q("4.6931")**2-Q("9.402")/Q("4.6931")**2)<Q(".0004")


def angles():
    def tan(t):
        L = sum((-1)**j*t**(2*j+1)/factorial(2*j+1) for j in range(6))
        U = sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(5))
        return L/U, (L+t**11/factorial(11))/(U-t**10/factorial(10))
    def diff(r,t):
        return (r-t)/(1+r*t)
    assert diff(Q("1.85"),Q(".75")) > tan(Q(".4315"))[1]
    assert diff(Q("2.3"),Q("1.10")) < tan(Q(".3296"))[0]
    assert diff(Q("4.6931"),Q("1.56")) > diff(Q("1.56"),Q(".75"))


def coordinates():
    bi,bo,k = s.symbols("bi bo k", positive=True)
    A = (bo-k)/(bi-k)
    B = (bo+k)/(bi+k)
    assert s.simplify(A*B*(bi**2-k**2)-(bo**2-k**2)) == 0
    y,z = s.symbols("y z")
    assert s.simplify((y/(bi-k)+z/(bi+k))-(A*y/(bo-k)+B*z/(bo+k))) == 0
    assert s.simplify((-y/(bi-k)+z/(bi+k))-(-A*y/(bo-k)+B*z/(bo+k))) == 0


def interior():
    ell,r,beta,k = s.symbols("ell r beta k", positive=True)
    m = ell*(ell+2)-3
    freq = ell+2
    A = ell+s.Rational(3,2)
    F = 1+r**2
    V = F*(-4*m**2*r**2+16*m**3+60*m**2)/(16*r**2*m**2)
    assert s.cancel(V - F*(A*(A-1)/r**2-s.Rational(1,4))) == 0
    b = A/r - r/2
    assert s.cancel(-freq**2 - (F*s.diff(b,r)+b**2) + V) == 0
    left, right = (s.I*freq-b)/2, (s.I*freq+b)/2
    tangent = left/(beta-k) + right/(beta+k)
    normal = tangent-2*left/(beta-k)
    assert s.cancel(tangent*(beta**2-k**2) - s.I*freq*beta+k*b) == 0
    assert s.cancel(normal*(beta**2-k**2) + s.I*freq*k-beta*b) == 0


if __name__ == "__main__":
    wall()
    quadrature()
    angles()
    coordinates()
    interior()
    print("First turn, causal domain and dust crossing Jacobians passed")
