"""Exact algebra and finite part of the two-degree moment proof in THEORY.md."""
from fractions import Fraction
from sympy import Matrix, Rational, diff, expand, symbols, cancel


def verify_pairing():
    # A common wave with unit amplitude, derivative p, and adjoint derivative n.
    # The f and r powers of its two forcing coefficients are scaled out together.
    r, k, q, h, p, n, s0, s1 = symbols('r k q h p n s0 s1')
    m, f, A = k - 3, 1+r**2, (k-6)/3
    a = 1+r**2/(3*f)
    V = (k+Rational(3,4))*f/r**2-f/4

    def material(sigma):
        B = (f+r**2/3)*(r-3*f*sigma/r)
        c = 3*B/r-k*f*sigma/r**2
        d = (q-A)*(q-c)-2*m*B/r
        force = Matrix([h+p,m/r**2])
        state = Matrix([[q-c,-B],[-2*m/r,q-A]])*force
        assert all(cancel(x)==0 for x in Matrix([[q-A,B],[2*m/r,q-c]])*state-d*force)
        return state, d, c

    t0, d0, c0 = material(s0)
    t1, d1, c1 = material(s1)
    X, dZ = [cancel(y) for y in t1*d0-t0*d1]  # numerators over the common denominator d0*d1
    L = X+3*r*(f+r**2/3)*(dZ+3*X/r)/k
    L = cancel(L)
    assert cancel((3*q+k)*L-2*m*X) == 0
    pairing = (h+n)*L + m*(L-X)/(3*r)
    product = (q-A-2*r*(h+n))*(q-A-2*r*(h+p))
    assert cancel(pairing+m**2*f*(f+r**2/3)*(s1-s0)*product/r**4)==0
    C2 = -2*(A+2*r*h)-4*r**2 + 2*A+c0+c1-V/2
    simple = 2*r**2 - (s0+s1)*f*(9*f*a+k)/r**2 - V/2
    assert cancel(C2.subs(h,3*f/(2*r)-r)-simple)==0
    binary = -(79*r**2+95)/8-(Rational(75,8)+3*k/2)*f/r**2
    assert cancel(simple.subs({s0:0,s1:1})-binary)==0


def extreme(N, J):
    """Upper recurrence (N=0) or lower recurrence (N=degree+1)."""
    g, c = [Fraction(1)], [Fraction(1)]
    for j in range(1, J+1):
        t = 2*j-1
        g.append(g[-1]*Fraction(t*(t*t-4*N*N), 8*j))
        if N:
            c.append(g[j]-(N*N+8)*c[j-1])
        else:
            cj = g[j]-(4*j+2)*g[j-1]-4*c[j-1]
            if j >= 2:
                cj += 2*(2*j-3)**2*g[j-2]+32*c[j-2]
            c.append(cj)
    return g, c


def verify_laurent(N, J):
    """Check both recurrences against full Laurent coefficients through J."""
    r = symbols('r')
    k, m = N*N-1, N*N-4
    f, A = 1+r**2, Rational(k-6,3)
    V = (k+Rational(3,4))*f/r**2 - f/4
    S = A+3*f-2*r**2

    def dx(expr):
        return expand(f*diff(expr,r))

    def layer(sigma):
        B = (f+r**2/3)*(r-3*f*sigma/r)
        c = 3*B/r-k*f*sigma/r**2
        return [1,expand(-A-c),expand(A*c-2*m*B/r)]

    D = [0]*5
    for i, a in enumerate(layer(0)):
        for j, b in enumerate(layer(1)):
            D[i+j] += expand(a*b)

    g, C = [1], [1]
    _, low = extreme(N,J)
    _, high = extreme(0,J)
    for j in range(1,J+1):
        # g^2 = 1 + (g*g''/2 - (g')^2/4 - V*g^2)/q
        gj = -sum(g[i]*g[j-i] for i in range(1,j))
        for i in range(j):
            a, b = g[i], g[j-1-i]
            gj += a*dx(dx(b))/2 - dx(a)*dx(b)/4 - V*a*b
        g.append(expand(gj/2))
        a, b = g[j-1], (g[j-2] if j>=2 else 0)
        numerator = (g[j]-(2*S+4*r**2)*a-2*r*dx(a)
                     +(S**2-4*r**2*V)*b+2*r*S*dx(b)+2*r**2*dx(dx(b)))
        cj = expand(numerator-sum(D[i]*C[j-i] for i in range(1,min(j,4)+1)))
        C.append(cj)
        assert cj.coeff(r,2*j)==high[j]
        assert cj.coeff(r,-2*j)==low[j]
        assert expand(cj-sum(cj.coeff(r,2*i)*r**(2*i) for i in range(-j,j+1)))==0
    print('Degree', N-1, 'C2 =', C[1], 'verified through order', 2*J)


def verify_tail():
    J = 128
    _, high = extreme(0,J)
    g1, c1 = extreme(21,J)
    g2, c2 = extreme(49,J)
    for j in range(1,J+1):
        assert high[j] != 0 and c1[j] != c2[j]
    assert 0 < c1[J]/g1[J] < 1 and 0 < c2[J]/g2[J] < 1
    # Coefficient-wise positive polynomials in j-129 verify the two tail inequalities.
    t = symbols('t')
    j = 129+t
    R = (2*j-1)*((2*j-1)**2-4*49**2)
    for polynomial in [3000*R-(49**2+8)*8*j**3, 86*j**2-3000*(2*j+43)]:
        assert all(c>0 for c in polynomial.expand().as_poly(t).all_coeffs())
    print('Checked 128 exact determinants and the base and inequalities for induction.')


if __name__ == '__main__':
    verify_pairing()
    verify_tail()
    for degree in (20,48):
        verify_laurent(degree+1,5)
