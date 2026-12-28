"""Exact local stability and front-identification checks in RELAXATION.md."""
from math import factorial

from sympy import Matrix, Poly, Rational, S, cancel, diff, expand, symbols


r, k, b, rate, t = symbols('r k b lambda t')
m, f, A = k-3, 1+r**2, (k-6)/3
fc = f+r**2/3
H = f*(k+9*fc)/r**2
qstar = A - 6*m*fc/(k+9*fc)


def layer(sigma):
    B = fc*(r-3*f*sigma/r)
    return B, 3*B/r - k*f*sigma/r**2


def determinant(q, sigma):
    B, c = layer(sigma)
    return (q-A)*(q-c)-2*m*B/r


def material():
    s, a, q, Z, U, Zdot = symbols('s a q Z U Zdot')
    sigma = 1-a*rate/(s+rate)
    energy = ((1-a)*Z**2 + a*(Z-U)**2)/2
    edot = diff(energy, Z)*Zdot + diff(energy, U)*rate*(Z-U)
    assert expand((Z-a*U)*Zdot - edot - a*rate*(Z-U)**2) == 0
    # State equations on the homogeneous layer after eliminating the velocities.
    B, c = layer(1)
    system = Matrix([[s**2-A, B, a*3*f*fc/r],
                     [2*m/r, s**2-c, -a*H],
                     [0, -rate, s+rate]])
    assert cancel(system.det()-(s+rate)*determinant(s**2, sigma)) == 0
    assert cancel(determinant(0, a) + k*fc - a*k*f*(3*fc-A)/r**2) == 0
    assert cancel(determinant(q, 1)-determinant(q, 0)-H*(q-qstar)) == 0
    assert cancel(determinant(qstar, 0) + 4*m**2*k*fc/(k+9*fc)**2) == 0
    assert cancel(determinant(q, 1) - (q-qstar)*(q+qstar-A-c)
                  - determinant(qstar, 0)) == 0
    # A short local pulse, and only the growing eigenmode itself.
    cosine_lower = sum((-1)**j*Rational(13,10)**(2*j)/factorial(2*j) for j in range(6))
    assert cosine_lower > 0 and 14*cosine_lower**2 > 1
    assert 15+12*13 < 440 and (9408-6)//3 == 3134
    assert 2*(9408-3)*Rational(55,3) == 344850
    assert (57**2-3134)*(57**2-55) > 344850
    x = 57*Rational('0.00016857444798801247')
    assert 0 < x < 1 and 1+x+x*x/(2*(1-x)) < Rational('1.0097')
    print("Local dissipation, characteristic determinant and sign identities verified")


def dx(h):
    return expand(f*diff(h, r))


def coefficients():
    """Direct division of the transfer function with the relaxation pole cleared."""
    V = (k+Rational(3,4))*f/r**2 - f/4
    W = A + 3*f-2*r**2
    d0, d1 = [expand(t**4*determinant(t**-2, i)) for i in (0,1)]
    den = expand(d0*((1+rate*t)*d1 - b*t*(d1-d0)))
    assert den.coeff(t,0) == 1
    g, numer = [S.One], [S.One]
    for j in range(1,4):
        z = -sum(g[i]*g[j-i] for i in range(1,j))
        for i in range(j):
            v, w = g[i], g[j-1-i]
            z += v*dx(dx(w))/2 - dx(v)*dx(w)/4 - V*v*w
        g.append(expand(z/2))
        v, w = g[j-1], g[j-2] if j>=2 else S.Zero
        numer.append(expand(g[j]-(2*W+4*r**2)*v-2*r*dx(v)
                            +(W**2-4*r**2*V)*w+2*r*W*dx(w)+2*r**2*dx(dx(w))))
    raw, rows = [], []
    for j in range(8):
        val = numer[j//2] * ((rate-b) if j%2 else 1)
        raw.append(expand(val - sum(den.coeff(t,i)*raw[j-i] for i in range(1,j+1))))
        h = expand(-raw[j]/b) if j%2 else raw[j]
        row = {i:h.coeff(r, 2*i) for i in range(-(j//2), j//2+1)}
        assert expand(h-sum(c*r**(2*i) for i,c in row.items())) == 0
        rows.append(row)
    assert rows[0] == rows[1] == {0:1}
    return rows


def check_extremes(rows):
    """Test the parity recurrences against the full symbolic rows."""
    N = symbols('N')
    for side, offset, factor in [(1,8,12),(-1,N**2+8,N**2+8)]:
        gs, even, odd = [S.One], [S.One], [S.One]
        for j in range(1,4):
            z = 0 if side == 1 else N
            gs.append(gs[-1]*(2*j-1)*((2*j-1)**2-4*z**2)/(8*j))
            if side == 1:
                val = gs[j]-(4*j+2)*gs[j-1]-4*even[j-1]
                if j>=2:
                    val += 2*(2*j-3)**2*gs[j-2]+32*even[j-2]
            else:
                val = gs[j]-offset*even[j-1]
            even.append(val)
            odd.append(val-factor*sum((-offset)**i*even[j-1-i] for i in range(j)))
            for n, ref in [(2*j,even[j]),(2*j+1,odd[j])]:
                assert expand(rows[n][side*j].subs(k,N**2-1)-ref) == 0
    print("Even and odd extremes verified through order seven")


def slope(poly):
    return expand((poly.subs(k,2400)-poly.subs(k,440))/1960)


def zero(expr):
    assert cancel(expr) == 0


def identify(rows):
    """Two candidate laws, same records. Form slopes before taking differences."""
    M, U, E, D, F, G = symbols('M U E D F G')
    moments = {-3:F,-2:E,-1:M,0:1,1:U,2:D,3:G}
    p = [expand(sum(mm*moments[j] for j,mm in row.items())) for row in rows]
    zero(p[2]+(79*U+95)/8+(Rational(75,8)+3*k/2)*(1+M)-b*rate)
    zero(p[3]-p[2]+(k+9)*(1+M)+12*(1+U)-rate**2+b*rate)
    zero(p[4].coeff(k,2)-Rational(15,8)*(1+2*M+E))
    zero(slope(p[4]) - ((85563*E+171433*M+203*U+86073)/16
                        -(1+M)*(b**2+5*b*rate/2)))
    # Keys U, D, E, F now denote the corresponding midpoints.
    d, de, dd, df, L = symbols('d de dd df L')
    offsets = {rate:d/2, U:4*b*d/79, E:de*b*d/2, D:dd*b*d/2, F:df*b*d/2}
    def gap(expr):
        # G is absent from the two angular slopes in which degree three is used.
        assert not expr.has(G)
        vals = [expr.xreplace({v:(L if v==rate else v)+sign*h
                               for v,h in offsets.items()}) for sign in (1,-1)]
        return cancel((vals[0]-vals[1])/(b*d))
    zero(gap(p[2]))
    zero(gap(p[3]) - 2*L/b + Rational(175,79))
    mid = {L:175*b/158}
    def solve_linear(expr, target):
        q = expand(expr)
        v = q.coeff(target)
        assert v.is_Rational and v != 0
        h = -q.subs(target,0)/v
        zero(q.subs(target,h))
        return h
    # Through orders four and five there is only one remaining inverse mean.
    mid[de] = solve_linear(gap(slope(p[4])).subs(mid), de)
    mid[M] = solve_linear(gap(slope(p[5])).subs(mid), M)
    assert mid[M] == Rational(4208907,11488909)
    mid[de] = mid[de].subs(M,mid[M])
    mid[dd] = solve_linear(gap(p[4].subs(k,440)).subs(mid), dd)
    b2 = solve_linear(gap(p[5].subs(k,440)).subs(mid), b**2)
    assert set(Poly(b2,U,d).monoms()) == {(0,0),(1,0),(0,2)}
    assert 0 < b2.coeff(U) < 702 and 0 < b2.subs({U:0,d:0}) < 64365
    assert b2.coeff(d,2) < -21
    a6, a7 = slope(p[6]), slope(p[7])
    assert a6.coeff(F) == -Rational(3952907037,256)
    assert a7.coeff(F) == -Rational(11878709011,256)
    contrast = expand(a6 - a6.coeff(F)/a7.coeff(F)*a7)
    residual = expand(expand(gap(contrast).subs(mid)).subs(b**2,b2))
    assert set(Poly(residual,E,U,d).monoms()) == {(1,0,0),(0,1,0),(0,0,2),(0,0,0)}
    assert residual.coeff(E)<-3372 and residual.coeff(U)<-19
    assert residual.coeff(d,2)<Rational(38,100)
    assert residual.subs({E:0,U:0,d:0}) < -3573
    # |d| <= 17 b / 79 follows from both candidates having relaxation depth <= 1.
    assert Rational(17,79)**2 < Rational(1,21)
    assert Rational(38,100)*702/42 < 19 and Rational(38,100)*64365/42 < 3573
    print("Two-degree elimination verified")
    print("Forced b^2 =", b2)
    print("Incompatible residual =", residual)


if __name__ == '__main__':
    material()
    rows = coefficients()
    check_extremes(rows)
    identify(rows)
