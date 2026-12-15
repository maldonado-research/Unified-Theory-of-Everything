"""Signed Brown-York form and cone tests for BOUNDARY.md."""
from fractions import Fraction as F

import sympy as s

if not __debug__:
    raise RuntimeError('Enable assertions')


def zero(matrix):
    for value in matrix:
        assert s.cancel(value)==0


q = s.diag(-1,1,1,1)
e,p1,p2,p3,x,y,z,k12,k13,k23 = s.symbols('e p1 p2 p3 x y z k12 k13 k23')
T = s.Matrix([[e,-x,-y,-z],[-x,p1,k12,k13],[-y,k12,p2,k23],[-z,k13,k23,p3]])
S = T-q
K = -3*S+(q*S).trace()*q
A = -K
B = (q*A).trace()*q-A
zero(B-3*(q-T))
zero(B.subs({v:0 for v in T.free_symbols})-3*q)

m = 1+e
j = s.Matrix([x,y,z])
D = s.eye(3)-T[1:,1:]
C = D+j*j.T/m
L = s.eye(4)
L[1:,0] = -j/m
zero(B/3-L*s.diag(-m,C)*L.T)
# Z stands in for C^{-1} in the inverse congruence.
Z = s.Matrix(3,3,s.symbols('z0:9'))
G = q*L.inv().T*s.diag(-1/m,Z)*L.inv()*q
zero(G[1:,1:]-Z)
assert s.cancel(G[0,0]+1/m-(j.T*Z*j)[0]/m**2)==0
# Determinant ratio for the rank-one subtraction D=C-jj^t/m.
assert s.cancel((s.eye(3)-Z*j*j.T/m).det()+m*G[0,0])==0

V,R,u,d,w,v = s.symbols('V R u d w v',real=True)
energy = V+R+(u**2+w)/2
transverse = -V+R/3+(u**2-w)/2
parallel = transverse+w
assert s.expand(energy-parallel-2*V-2*R/3)==0
n = s.Matrix([-v,1,0,0])
Q = (n.T*q*B*q*n)[0]/3
assert s.expand(Q+(1+e)*v**2-2*x*v-1+p1)==0
for sign in (-1,1):
    edge = Q.subs({e:energy,x:-u*d,p1:transverse+d**2,v:sign})
    assert s.expand(edge+4*R/3+(u+sign*d)**2)==0
    assert s.expand(energy-sign*u*d-(V+R+(u-sign*d)**2/2+(w-d**2)/2))==0
assert s.expand(Q.subs({x:-e,p1:e})-(1+v)*(1-e-(1+e)*v))==0
assert s.cancel(Q.subs(x,0).subs(v**2,(1-p1)/(1+e)))==0
assert parallel.subs({R:3,V:0,u:0,w:0})==1
a = F('0.016')
bound = (1-a)/(1+a)
assert bound>F('0.9685') and 3*bound**2>1
print('Signed boundary form, inverse congruence, directional symbol and bounds passed.')
