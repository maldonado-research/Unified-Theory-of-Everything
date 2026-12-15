"""Exact mass-shell interpolation, orbital geometry and radial pressure controls."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import random

import sympy as s

if not __debug__:
    raise RuntimeError("Enable checks")


def check():
    a,b,r = s.symbols('a b r', positive=True)
    f = 1+r*r
    energy2, spin2 = (1+a*a)*(1+b*b), a*a*b*b
    assert s.cancel(energy2-f*(1+spin2/r**2)-(r*r-a*a)*(b*b-r*r)/r**2)==0
    assert s.simplify(s.Matrix([energy2,spin2]).jacobian([a,b]).det()-4*a*b*(a*a-b*b))==0
    gap = (b-a)**2-(r*r-a*a)*(b*b-r*r)/r**2
    assert s.cancel(gap-(r*r-a*b)**2/r**2)==0
    lo,hi = Q(465,100),Q(4692,1000)
    assert (hi-lo)**2/((1+lo*lo)*(1+hi*hi))<Q(339,10**8)
    t,h = s.symbols("t h",positive=True)
    assert s.integrate(t,(t,0,h/2))+s.integrate(h-t,(t,h/2,h))==h**2/4
    # Orthonormal principal symbol on a pure temporal covector.
    H = s.Matrix(5,5,lambda i,j: s.Symbol('h%d%d'%tuple(sorted((i,j)))))
    eta = s.diag(-1,1,1,1,1)
    xi = s.Matrix([1,0,0,0,0])
    G = (H*eta*xi*xi.T+xi*xi.T*eta*H-(xi.T*eta*xi)[0]*H
         -xi*xi.T*(H*eta).trace())
    G = (G-eta*(G*eta).trace()/2)/2
    assert all(s.expand(G[0,j])==0 for j in range(5))
    assert s.simplify(G[1,1]+sum(H[i,i] for i in (2,3,4))/2)==0

    # A finite counterpart at one radius. Sample rational points in the same
    # narrow orbital window, not arbitrary ultrarelativistic velocities.
    rng = random.Random(4167)
    r = Q(4685,1000)
    rows = []
    pairs = list(combinations_with_replacement(range(5),2))
    for j in range(24):
        # Hyperboloid via a rational ball parameter.
        # Reject directions outside the support in the invariant variables.
        for attempt in range(10000):
            vector = [rng.randint(-3000,3000),rng.randint(802000,814000),
                      rng.randint(-60000,60000),rng.randint(-60000,60000)]
            d = 10**6
            q = sum(v*v for v in vector)
            p = [Q(d*d+q,d*d-q)]+[Q(2*d*v,d*d-q) for v in vector]
            E2,L2 = (1+r*r)*p[0]**2,r*r*sum(z*z for z in p[2:])
            def poly(y):
                return y*y-(E2-1-L2)*y+L2
            tests = [poly(Q(i,10000)**2) for i in (46500,46700,46905,46920)]
            if tests[0]>0>tests[1] and tests[2]<0<tests[3]:
                break
        else:
            raise ArithmeticError("Orbital sampler failed")
        assert p[0]**2-sum(z*z for z in p[1:])==1
        rows.append(p+[p[i]*p[k] for i,k in pairs])
    # Rank over a prime field certifies rank over the rationals.
    prime = 1000000007
    residues = [[v.numerator*pow(v.denominator,-1,prime)%prime for v in row] for row in rows]
    pivots = {}
    for row in residues:
        for i in range(20):
            if row[i]==0:
                continue
            if i not in pivots:
                pivots[i] = [x*pow(row[i],-1,prime)%prime for x in row]
                break
            row = [(x-row[i]*y)%prime for x,y in zip(row,pivots[i])]
    assert len(pivots)==20
    # A signed pressure correction at unchanged current with positive total weights.
    B = s.Matrix(rows).T
    target = s.Matrix([0]*5+[int(i==k==1) for i,k in pairs])
    C = B[:,:20]
    coeff = C.inv()*target
    assert C*coeff==target
    shift = max(abs(c) for c in coeff)+1
    total = coeff+shift*s.ones(20,1)
    assert min(total)>0 and C*total-C*s.ones(20,1)*shift==target
    print('Particle moment rank',len(pivots),'from',len(rows),'rational orbit samples')


if __name__=='__main__':
    check()
