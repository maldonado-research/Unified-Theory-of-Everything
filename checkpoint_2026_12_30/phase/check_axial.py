"""Exact checks for constrained initial data and the local tidal inversion."""
import sympy as sp


def zero(x):
    assert sp.trigsimp(sp.cancel(sp.expand(x))) == 0, x


def same(a, b):
    for x in a-b:
        zero(x)


def constraint():
    s, t, phi, F = sp.symbols("s theta phi F", positive=True)
    r, L, b = (sp.Function(name)(s) for name in ('r', 'L', 'b'))
    st, ct = sp.sin(t), sp.cos(t)
    radial = sp.diff(r, s)
    a = b+r*sp.diff(b, s)/radial
    H = r**2*(sp.diff(L, s)+2*radial*L/r)/2
    # Verify the axial vector divergence and the nonzero symmetrized derivative.
    X = st**2*ct
    Y = (sp.diff(X, t)-2*ct/st*X)/2
    zero(Y+st**3/2)
    zero(sp.diff(st*Y, t)/st + 2*X)
    # The remaining vector and tensor divergences vanish by axisymmetry.
    Y = -st**3/2
    coframe = sp.diag(1, r, r*st)
    metric = coframe**2
    k = sp.Matrix([[a, 0, L*X], [0, b*r**2, H*Y], [L*X, H*Y, b*r**2*st**2]])
    mixed = metric.inv()*k
    raised = mixed*metric.inv()
    coords = s, t, phi
    volume = r**2*st
    tr = mixed.trace()
    zero(tr-a-2*b)
    for j in range(3):
        divergence = sum(sp.diff(volume*mixed[i, j], w) for i,w in enumerate(coords))/volume
        divergence -= (raised*sp.diff(metric, coords[j])).trace()/2
        zero(divergence-sp.diff(tr, coords[j]))

    ortho = coframe.inv()*k*coframe.inv()
    plateau = ortho.subs({L:r, b:1, t:sp.pi/4}).doit().subs(radial, sp.sqrt(F))
    target = sp.Matrix([[1, 0, sp.Rational(1,2)], [0, 1, -3*sp.sqrt(F)/8],
                        [sp.Rational(1,2), -3*sp.sqrt(F)/8, 1]])
    same(plateau, target)
    rho, eps, Lambda = sp.symbols("rho eps Lambda")
    lam = 1+eps**2*(tr**2-(mixed*mixed).trace())/(2*rho)
    K = eps*ortho
    zero(2*(rho+Lambda)+K.trace()**2-(K*K).trace()-2*(lam*rho+Lambda))
    return target, F


def differentiation():
    # At the event the coordinate coframe agrees with the parallel frame.
    eps, W = sp.symbols('eps W', positive=True)
    x = sp.Matrix(sp.symbols('p:3'))
    a, b, c, d, e, g = sp.symbols('a b c d e g')
    k = sp.Matrix([[a, d, e], [d, b, g], [e, g, c]])
    inv_dot = 2*eps*k
    vol_dot = (-inv_dot).trace()/2
    W_dot = (x.T*inv_dot*x)[0]/(2*W)
    S = x*x.T/W
    v = (x.T*k*x)[0]
    zero(W_dot-W*vol_dot-eps*(k.trace()*W+(k*S).trace()))
    same(-S*(vol_dot+W_dot/W), eps*(k.trace()*S-v*x*x.T/W**3))

    # The 4D Ricci tensor difference comes only from the stress derivative.
    # Coordinate and parallel-frame derivatives differ by common terms.
    E = sp.Matrix(3,3,sp.symbols('E:9'))
    common = sp.Matrix(3,3,sp.symbols('G:9'))
    z, ell = sp.symbols('z ell')
    def tidal(M):
        dot_stress = common-eps*ell*M
        dot_ricci = dot_stress+(z-dot_stress.trace())*sp.eye(3)/2
        return -dot_ricci+eps*(k*E+E*k)
    m = v*x*x.T/W**3
    same((tidal(m)-tidal(sp.zeros(3)))/(eps*ell), m-m.trace()*sp.eye(3)/2)


def angular(plateau, F):
    # Integrate both radial signs and the uniform tangent circle at fixed speeds.
    a,b,u,v,z,w = sp.symbols('a b u v z w')
    k = sp.Matrix([[a,0,u],[0,b,v],[u,v,b]])
    x,y,t = sp.symbols('x y t')
    P = sp.Matrix([z, w*x, w*y])
    response = (P.T*k*P)[0]*P*P.T
    def mean(entry):
        total = 0
        for (i,j,h),c in sp.Poly(entry,x,y,z).terms():
            if i%2 or j%2 or h%2:
                continue
            total += c*z**h*sp.factorial2(i-1)*sp.factorial2(j-1)/sp.factorial2(i+j)
        return sp.expand(total)
    R = response.applyfunc(mean)
    A, B, C = sp.symbols('A B C')
    def integrate(expr):
        assert sp.Poly(expr,z,w).is_homogeneous
        return expr.coeff(z,4)*A + expr.coeff(z,2).coeff(w,2)*B + expr.coeff(w,4)*C
    R = R.applyfunc(integrate)
    U = R-R.trace()*sp.eye(3)/2
    same(U,sp.Matrix([[((A-B)*a+(B-C)*b)/2,0,B*u],
                      [0,-(A*a+B*b)/2,C*v/4],[B*u,C*v/4,-(A*a+B*b)/2]]))
    U = U.subs({a:1,b:1,u:plateau[0,2],v:plateau[1,2]})
    zero(2*U[0,2]-B)
    zero(-32*U[1,2]/(3*sp.sqrt(F))-C)
    zero(-2*U[1,1]-2*U[0,2]-A)
    zero(2*U[0,0]-A+C)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    angular(*constraint())
    differentiation()
    print('Momentum and Hamiltonian constraints, kinetic derivatives, tidal map and inversion passed.')
