"""Right-normal operator comparison for three reflected angular modes."""
from math import comb

from sympy import Poly, Rational, S, diff, expand, factor, symbols

k, r, b, left, right, t = symbols('k r b lambda lambda2 t')
f = 1+r**2
V = (k+Rational(3,4))*f/r**2 - f/4
A = (k-6)/3
W = A+3+r**2
N = 6   # through relative order eight after removing the leading t^2


def dx(h):
    return expand(f*diff(h,r))


def determinant(sigma):
    """t^4 d_sigma(1/t²) for a fixed pressure slope."""
    B = (1+4*r**2/3)*(1-3*f*sigma/r**2)
    return expand((1-A*t**2)*(1-(3*B-k*f*sigma/r**2)*t**2)-2*(k-3)*t**4*B)


def quotient(num, den):
    """Formal series at t=0. Both inputs have constant coefficient one."""
    assert den.coeff(t,0) == num.coeff(t,0) == 1
    values = [S.One]
    for j in range(1,N+1):
        values.append(expand(num.coeff(t,j) -
                             sum(den.coeff(t,i)*values[j-i] for i in range(1,j+1))))
    return values


def stripped_symbols():
    # Outgoing logarithmic derivative p = -1/t + sum_i p[i] t^i.
    p = [S.Zero,-V/2]
    for j in range(2,N+1):
        p.append(expand((dx(p[j-1])+sum(p[i]*p[j-1-i] for i in range(1,j)))/2))
    wave = 1+2*r*t-W*t**2-2*r*sum(t**(2+i)*p[i] for i in range(1,N-1))
    d0, d1 = determinant(0), determinant(1)

    def cleared(rate):
        return (1+rate*t)*d1-b*t*(d1-d0)

    # Remove a common exponential E. Use left as the reference law.
    ref = quotient(expand(wave**2*(1+(left-b)*t)), expand(d0*cleared(left)))
    # In the right minus left difference d0 cancels. Divide out b*(right-left)*t².
    zero = ((1+(right-b)*t)*cleared(left)-(1+(left-b)*t)*cleared(right)
            -b*(right-left)*t**2*d0)
    assert expand(zero) == 0
    gap = quotient(expand(wave**2),expand(cleared(left)*cleared(right)))
    return p,ref,gap


def compare():
    """Solve Op(left) Op(B) = Op(right) with powers of integration on the left."""
    p,ref,gap = stripped_symbols()
    # jets[n] = E^{-1} partial_y^n (E * ref),  y=2(x-x0).
    # Derivative of log E in y is p+1/t. Truncate using order of the derivative cost.
    jets = [ref]
    for n in range(1,N+1):
        jets.append([expand(dx(jets[-1][j])/2 +
                            sum(p[i]*jets[-1][j-i] for i in range(1,j+1)))
                     for j in range(N+1-n)])
    # B = identity + b*(right-left) sum_{j>=2} I^j coeff[j].
    # Commuting m(y) through I^u contributes binom(u+n-1,n) m^(n).
    coeff = {2:S.One}
    for j in range(3,N+3):
        value = gap[j-2]
        for u in range(2,j):
            for n in range(j-u+1):
                value -= comb(u+n-1,n)*jets[n][j-u-n]*coeff[u]
        coeff[j] = expand(value)
    return coeff


def verify():
    coef = compare()
    assert all(Poly(coef[j],k).degree() <= bound
               for j,bound in enumerate((0,0,0,1,1,2,2),start=2))
    assert expand(coef[5].coeff(k) - f*(3*b-left-right-9/r)/(2*r**2)) == 0
    assert expand(coef[7].coeff(k,2) - f**2*(7*b-3*left-3*right)/(8*r**4)) == 0

    # At a simultaneous zero the product z = left*r runs from 27/2 to 18.
    z = symbols('z')
    restricted = coef[8].coeff(k,2).subs({
        left:z/r, right:(Rational(63,2)-z)/r, b:27/(2*r)})
    quad = -18*z**2+567*z
    assert expand(quad-4374-18*(z-Rational(27,2))*(18-z)) == 0
    bound = (1+r**2)*quad+440*r**6+546*r**4-3861*r**2-4023
    assert expand(restricted+f*bound/(18*r**6)) == 0
    assert 4374>4023 and 4374>3861
    for j,degree in [(5,1),(7,2)]:
        print("Order",j,"angular coefficient",factor(coef[j].coeff(k,degree)))
    print("Order eight has strictly negative quadratic coefficient at a common zero")


if __name__ == '__main__':
    verify()
