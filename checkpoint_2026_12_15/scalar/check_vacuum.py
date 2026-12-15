"""Direct five-dimensional Einstein test of the scalar reconstruction in BULK_TEST.md."""
from functools import cache
from itertools import combinations_with_replacement as pairs
from math import comb

import sympy as s
from sympy.polys.fields import field

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def zero(expr):
    assert s.cancel(s.expand(expr)) == 0, expr


# Independent jets on S^3 in stereographic coordinates. Only impose the
# harmonic trace at the origin. The Ricci tensor uses at most two derivatives.
t, r, x, y, z, mu, m = s.symbols("t r x y z mu m")
coords = (t, r, x, y, z)
origin = dict.fromkeys((x, y, z), 0)
Y = s.Symbol("Y")
grad = s.Matrix(s.symbols("Y1:4"))
xx, xy, xz, yy, yz = s.symbols("Y11 Y12 Y13 Y22 Y23")
zz = -(m+3)*Y-xx-yy
hess = s.Matrix([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
u = s.Matrix([x, y, z])
harmonic = Y + grad.dot(u) + u.dot(hess*u)/2
gamma = s.eye(3)/(1+u.dot(u)/4)**2
f = 1+r**2-mu/r**2
base = s.diag(-f, 1/f)
free = [s.Function(name)(t, r) for name in ['TT', 'TR', 'RR', 'F']]
tt, tr, rr, angular = free
g0 = s.diag(base, r**2*gamma)
g1 = harmonic*s.diag(s.Matrix([[tt, tr], [tr, rr]]), 2*r**2*angular*gamma)
idx = range(5)
inv = s.diag(-1/f, f, (1+u.dot(u)/4)**2/r**2*s.eye(3))
dinv = -inv*g1*inv


@cache
def connection(i, j, k, order):
    out = 0
    for mat, source in ([(inv, g1), (dinv, g0)] if order else [(inv, g0)]):
        for l in idx:
            if mat[i, l] != 0:
                out += mat[i, l]*(source[k, l].diff(coords[j])+source[j, l].diff(coords[k])
                                  -source[j, k].diff(coords[l]))/2
    return out


@cache
def value(*key):
    return s.sympify(connection(*key)).xreplace(origin)


def vacuum(i, j, order):
    ric = sum((s.diff(connection(k, i, j, order), coords[k])
               - s.diff(connection(k, i, k, order), coords[j])).xreplace(origin) for k in idx)
    for a, b in ([(0, 1), (1, 0)] if order else [(0, 0)]):
        for k in idx:
            for l in idx:
                ric += value(k, k, l, a)*value(l, i, j, b)-value(k, j, l, a)*value(l, i, k, b)
    return s.expand(ric+4*(g1 if order else g0)[i, j].xreplace(origin))


for i, j in pairs(idx, 2):
    zero(vacuum(i, j, 0))

# A jet index (a, i, j) denotes i time and j radial derivatives of free[a].
keys = [(i, j) for i in range(3) for j in range(3-i)]
jets = {g.diff(t, i, r, j): s.Symbol(f"h{a}{i}{j}")
        for a, g in enumerate(free) for i, j in keys}
syms = {jets[g.diff(t, i, r, j)]: (a, i, j)
        for a, g in enumerate(free) for i, j in keys}
res = {(i, j): vacuum(i, j, 1).xreplace(jets) for i, j in pairs(idx, 2)}
eq = [res[i, j].coeff(Y) for i, j in [(0, 0), (0, 1), (1, 1)]]
eq += [res[0, 2].coeff(grad[0]), res[1, 2].coeff(grad[0]),
       res[2, 2].coeff(Y), res[2, 3].coeff(xy)]
for i, j in pairs(idx, 2):
    if j < 2:
        zero(res[i, j] - eq[i+j]*Y)
    elif i < 2:
        zero(res[i, j] - eq[3+i]*grad[j-2])
    else:
        zero(res[i, j] - eq[5]*Y*int(i == j) - eq[6]*hess[i-2, j-2])
for row in eq:
    zero(row-sum(h*row.coeff(h) for h in syms))

# Use rational functions of (r, mu, m) for the coefficient arithmetic.
K, R, M, L = field("r mu m", s.QQ)
operators = [{syms[h]: K.from_expr(row.coeff(h)) for h in syms if row.coeff(h) != 0}
             for row in eq]
X = M/R**2
F = 1+R**2-X
dF = F.diff(R)
Q = L+6*X
polynomial = ((2160*X**2-432*L*X-4*L**2)*R**2 + 1296*X**3
              + (624*L-144)*X**2 + 36*(L-12)*L*X + 16*L**3 + 60*L**2)
potential = F*polynomial/(16*R**2*Q**2)
slope = 3/(2*R)+Q.diff(R)/Q
# Right side of Omega_tt in terms of Omega and its radial derivatives.
rhs = {(0, 2): F**2, (0, 1): F*dF-2*F**2*slope,
       (0, 0): F**2*(slope**2-slope.diff(R))-F*dF*slope-potential}


def add(*terms):
    """Sparse linear combination of jets of Omega."""
    values = {}
    for coeff, obj in terms:
        for key, val in obj.items():
            values[key] = values.get(key, K.zero)+coeff*val
    return {u: v for u, v in values.items() if v}


def dr(obj):
    return add((1, {key: val.diff(R) for key, val in obj.items()}),
               (1, {(i, j+1): val for (i, j), val in obj.items()}))


def dt(obj, d=1):
    return {(i+d, j): val for (i, j), val in obj.items()}


# Reconstruct the four free metric amplitudes from Omega, then differentiate.
sph = {(0, 0): (2*Q-3*R*dF)/(12*R**3*Q), (0, 1): F/(2*R**2*Q)}
tf = {(2, 0): 1/(2*Q*R), (0, 2): F**2/(2*Q*R)}
cross = {(1, 1): 1/(Q*R), (1, 0): -dF/(2*F*Q*R)}
recon = [add((1, tf), (F, sph)), cross, add((1/F**2, tf), (-1/F, sph)), sph]
subs = {}
for a, obj in enumerate(recon):
    for j in range(3):
        for i in range(3-j):
            subs[a, i, j] = dt(obj, i)
        if j < 2:
            obj = dr(obj)

# Divide by P = Omega_tt - rhs and derivatives, highest time derivative first.
master = add((1, {(2, 0): K.one}), (-1, rhs))
derivs = [master, dr(master), dr(dr(master))]
quotients = []
for op in operators:
    original = add(*[(val, subs[key]) for key, val in op.items()])
    test = original.copy()
    quotient = {}
    for i in range(4, 1, -1):
        for j in range(5-i):
            if (i, j) in test:
                c = test[i, j]
                quotient[i-2, j] = c
                test = add((1, test), (-c, dt(derivs[j], i-2)))
    assert not test
    assert original == add(*[(val, dt(derivs[j], i)) for (i, j), val in quotient.items()])
    quotients.append(quotient)
factor = (L**2+3*L+6*L*R**2+12*L*X+72*M+54*X)/(6*R*Q**2*F)
assert quotients[5] == {(0, 0): factor} and not quotients[6]
assert quotients[3] == {(1, 0): -1/(4*R*Q*F)}
assert quotients[1] == {(1, 0): 3/(4*R**2*Q*F)}
print("Static five-dimensional vacuum, 15 components, seven scalar rows and converse passed")


# Separate rational example. Impose the original Phi equation and differentiate
# r^(3/2) q Phi by Leibniz, rather than using the transformed master residual.
r0, mu0, m0 = s.Rational(23, 5), s.Rational(47, 5), 5
radial = {mu: mu0, m: m0, r: r0}
f0 = f.subs(mu, mu0)
X0 = mu0/r**2
q0 = m0+6*X0
n = 3
# General-dimension form specialized here at n=3, K=1, lambda=-1.
poly0 = ((n**3*(n+2)*(n+1)**2*X0**2-12*n**2*(n+1)*(n-2)*m0*X0
          + 4*(n-2)*(n-4)*m0**2)*r**2
         + n**4*(n+1)**2*X0**3
         + n*(n+1)*(4*(2*n**2-3*n+4)*m0+n*(n-2)*(n-4)*(n+1))*X0**2
         - 12*n*((n-4)*m0+n*(n+1)*(n-2))*m0*X0
         + 16*m0**3 + 4*n*(n+2)*m0**2)
V0 = f0*poly0/(16*r**2*q0**2)
zero(V0-potential.as_expr().subs({mu: mu0, m: m0}))
scale = (r/r0)**s.Rational(3, 2)*q0/q0.subs(r, r0)
point = {(0, 0): 2, (0, 1): -3, (0, 2): 5, (0, 3): -7, (0, 4): 11,
         (1, 0): -13, (1, 1): 17, (1, 2): 19, (1, 3): -23}


@cache
def dval(expr, j):
    return expr.diff(r, j).subs(r, r0)


def wave(sign=1):
    phi = dict(point)
    rule = [-sign*V0, f0*f0.diff(r), f0**2]
    for i in range(3):
        for j in range(3-i):
            phi[i+2, j] = sum(comb(j, k)*dval(coeff, k)*phi[i, j-k+d]
                              for d, coeff in enumerate(rule) for k in range(j+1))
    return {(i, j): sum(comb(j, k)*dval(scale, k)*phi[i, j-k] for k in range(j+1))
            for i, j in phi}


# The degree-two zonal harmonic Y=4 cos(chi)^2-1 at cos(chi)=3/5.
cosine = s.Rational(3, 5)
sine = s.Rational(4, 5)
sample = {**radial, Y: 4*cosine**2-1, grad[0]: 8*cosine*sine,
          grad[1]: 0, grad[2]: 0, xx: 8*(sine**2-cosine**2), yy: -8*cosine**2,
          xy: 0, xz: 0, yz: 0}
assert zz.subs(sample) == sample[yy] and sample[xx] != sample[yy]


@cache
def evaluate(c):
    return c.as_expr().subs(radial)


def values(omega, flip=None):
    tab = {h: sum(evaluate(c)*omega[key] for key, c in subs[index].items())
           * (-1 if index[0] == flip else 1) for h, index in syms.items()}
    return [entry.xreplace({**sample, **tab}) for entry in res.values()]


jet = wave()
assert not any(values(jet))
assert any(values(wave(sign=-1)))
assert any(values(jet, flip=1))  # mixed metric sign
assert any(values(jet, flip=3))  # angular metric sign
for key in [(2, 0), (2, 1), (3, 0), (4, 0)]:
    bad = dict(jet)
    bad[key] += 1
    assert any(values(bad))
print("Zonal wave through fourth derivatives passed, seven deliberate changes detected")
