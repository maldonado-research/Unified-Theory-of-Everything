"""Virial, anisotropic cloud, perturbative mass matching and support checks."""
from math import atan, tan
from itertools import product
import sympy as s

if not __debug__:
    raise RuntimeError("Enable checks")


def check():
    r = s.symbols('r',positive=True)
    f = 1+r**2
    # Angular coordinates in a spatial normal chart on the unit sphere at a point.
    g = s.diag(-f,1/f,r**2,r**2,r**2)
    A = s.diag(-1,s.Rational(1,4),0,0,0)
    K = (r*g.diff(r)/4+A.T*g+g*A)/2
    weights = [s.cancel(K[i,i]/absval) for i,absval in
               enumerate([f,1/f,r**2,r**2,r**2])]
    assert s.cancel(weights[0]-sum(weights[1:]))==0
    assert s.cancel(weights[1]-1/(4*f))==0 and weights[2:]==[s.Rational(1,4)]*3
    # Reconstruct the contraction for a general symmetric stress.
    S = s.Matrix(5,5,lambda i,j:s.Symbol('T%d%d'%tuple(sorted((i,j)))))
    basis = s.eye(5)
    rhs = 0
    for j,sign in product(range(1,5),[-1,1]):
        l = basis[:,0]+sign*basis[:,j]
        rhs += weights[j]*(l.T*S*l)[0]/2
    assert s.cancel(rhs-sum(weights[i]*S[i,i] for i in range(5)))==0
    # Both signs and mixed directions determine the full tensor up to g.
    rows = []
    for j,sign in product(range(1,5),[-1,1]):
        rows.append(basis[:,0]+sign*basis[:,j])
    for i in range(1,5):
        for j in range(i+1,5):
            rows.append(basis[:,0]+(3*basis[:,i]+4*basis[:,j])/5)
    equations = [(v.T*S*v)[0] for v in rows]
    assert s.linear_eq_to_matrix(equations,sorted(S.free_symbols,key=str))[0].rank()==14

    # Static Einstein equations and conservation for the spherical mass profile.
    M = s.Function('M')(r)
    F = 1+r**2-M/r**2
    nu = (r+M/r**3)/F  # radial derivative
    energy = 3*M.diff(r)/(2*r**3)
    tt = 3*(2*(F-1)+r*F.diff(r))/(2*r**2)-6
    rr = 3*(F-1+r*F*nu)/r**2-6
    angle = F*(nu.diff(r)+nu**2+2*nu/r)+F.diff(r)*(nu/2+1/r)+(F-1)/r**2-6
    assert s.cancel(tt+energy)==s.cancel(rr)==s.cancel(angle-r*nu*energy/3)==0
    p = r*f.diff(r)/(6*f)
    assert s.cancel(3*p/r-f.diff(r)/(2*f))==0 and s.cancel(1-3*p-1/f)==0
    assert s.simplify(f.diff(r)/r-2)==0
    # The lower DEC denominator is attained on opposite tangential directions.
    D = s.diag(1,0,p,p,p)
    l, k = basis[:,0]+basis[:,2], basis[:,0]-basis[:,2]
    assert s.cancel((l.T*D*k)[0]-(1-p))==0
    Mc, bi, bo = s.symbols('M_c b_i b_o',positive=True)
    mass = r**2*(s.sqrt(bi**2-Mc/r**2)-bo)/2
    assert s.simplify(mass.diff(Mc).subs(Mc,0)+1/(4*bi))==0
    assert s.simplify((bo+2*mass/r**2)**2+Mc/r**2-bi**2)==0
    assert tan(atan(4.689)+.00003)<4.690<4.6905
    assert tan(atan(4.68)-.00003)>4.67
    print('Null virial, 14 independent contractions, spherical Einstein rows and collar passed')


if __name__=='__main__':
    check()
