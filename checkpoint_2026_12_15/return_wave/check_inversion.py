"""Invert tensor and scalar wavefront coefficients on a pressureless shell."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(expr):
    assert s.cancel(expr) == 0


# Exact identities for the kernels in SYMBOL.md.
d, B, R, x, k, l, n = s.symbols("d B R x k l n", positive=True)
H = s.Symbol("H")
k0 = 3*d/4


def tensor(k2):
    subtracted = 9*B*d/8 - 15*H*d/8 + 9*d**2/8
    exterior = (k2/R**2 + 3*(1+x/R**2) + 3*(1+(1-x)/R**2)/4)/4
    return s.expand((subtracted-exterior).subs(x, R**2*d*(2*B+d)))


def reciprocal(m):
    return s.cancel(1/(B*m/(m+6*x)))


u = -4*(tensor(l)-tensor(k))/(l-k)
z = tensor(k)+(k+s.Rational(3,4))*u/4
zero(u-R**-2)
zero((9*d**2-15-16*z)/(30*d)-H)
zero((9*d**2-15-16*(z-H*k0/2))/(36*d)-H)
zero(tensor(n)-tensor(k)-(tensor(l)-tensor(k))*(n-k)/(l-k))
zero((reciprocal(l)-reciprocal(k))/(1/l-1/k)-6*x/B)
zero((l*reciprocal(l)-k*reciprocal(k))/(l-k)-1/B)
zero(3*d*B*(1-6*x/(k+6*x))-3*d/reciprocal(k))
zero((B+d)**2-B**2-d*(2*B+d))
zero(k0.diff(d)*(-3*H*d)+3*H*k0)


# Conditioning from independent relative errors in three kernel coefficients.
def condition(first, second):
    m0, mu0, radius = map(s.Rational, (".4890575", "9.395", "4.69"))
    layer = 2*m0/radius**3
    inner = mu0/(4*m0*radius)+layer/2
    expansion = -s.sqrt(inner**2-1-radius**-2)
    assert inner-layer > -expansion > 0
    k1, k2 = (j*(j+2) for j in (first, second))
    raw = [s.cancel(expr.subs({H: expansion, R: radius, d: layer}))
           for expr in (k0, tensor(k1), tensor(k2))]
    a, b, c = s.symbols("K0 T1 T2")
    iv = -4*(c-b)/(k2-k1)
    dd = 4*a/3
    hh = (9*dd**2-15-16*(b+(k1+s.Rational(3,4))*iv/4))/(30*dd)
    rr = 1/s.sqrt(iv)
    mm = dd*rr**3/2
    mass = rr**4*dd*(2*s.sqrt(1+iv+hh**2)-dd)
    values = (rr, hh, mm, mass)
    data = (a, b, c)
    replace = dict(zip(data, raw))
    errors = []
    for out, original in zip(values, (radius, expansion, m0, mu0)):
        assert abs((out.subs(replace)-original).evalf(30)) < s.Rational(1, 10**23)
        errors.append(sum(abs(float((item*s.diff(out,item)/out).subs(replace).evalf(24)))
                          for item in data))
    print("Degrees", first, second, "condition R,H,m,mu", errors)
    return errors


if __name__ == "__main__":
    wide = condition(2,20)
    narrow = condition(20,21)
    assert wide[0] < narrow[0] and wide[1] < narrow[1]
    assert 584 < wide[1] < 585 and 65873 < narrow[1] < 65874
    print("Tensor reconstruction, consistency tests and scalar reciprocal checked")
