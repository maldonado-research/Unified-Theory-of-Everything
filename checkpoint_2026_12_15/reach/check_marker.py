"""Independent symbolic checks for MARKER.md."""
import sympy as sy
from series import T, np, initial, L0, u0, v, R0, kappa, B0, l, pi

if not __debug__:
    raise RuntimeError('Enable assertions')


def zero(a):
    assert sy.cancel(a)==0, a


def trunc(expr,n):
    return sum(sy.expand(expr).coeff(t,j)*t**j for j in range(n+1))


u,V,R,B,b2,nu,m,t,x,a,lapB = sy.symbols('u V R B b2 v m t x a lapB')
e = V+u*u/2+R
p = -V+u*u/2+R/3
# At the critical radius H = H_t = 0. H_tt is uniform.
H2 = -6*(1+e)*u*nu
vel = u+nu*t+(-B-m)*u*t**2/2+(-B*nu-m*nu-3*H2*u)*t**3/6
move = sy.integrate(vel, (t,0,t))
pot = V-nu*move+m*move**2/2
force = -B*u*t-B*nu*t*t/2
mat = R+sy.integrate(-2*H2*t**2*R-trunc(force*vel,2),(t,0,t))
en = trunc(pot+vel**2/2+mat,3)
pr = trunc(-pot+vel**2/2+mat/3,3)
L = trunc(en-en**2-3*(1+en)*pr,3)
zero(en.diff(B))
zero(pr.diff(B)+(u**2*t**2+2*u*nu*t**3)/3)
zero(L.coeff(t,1)-H2)
zero(L.coeff(t,2)/3-(1+e)*(m*u*u-nu**2+B*u*u/3))
div = -sy.integrate(mat.diff(B)*lapB/(4*R),(t,0,t))
diff = sy.integrate(L.diff(B)*b2,(t,0,t))+div/3
zero(diff.coeff(t,3)-u**2*((1+e)*b2-lapB/(24*R))/3)
zero(diff.coeff(t,4)-u*nu*(2*(1+e)*b2-lapB/(24*R))/4)
for j in (2,4):
    q = sy.chebyshevu(j,x)/(j+1)
    zero(q.subs(x,1)-1)
    zero((1-x*x)*q.diff(x,2)-3*x*q.diff(x)+j*(j+2)*q)
d,h,c,s = sy.symbols('d h c s')
d0 = (8+24*R*(1+e)*a*a)/(24+24*R*(1+e)*a*a)
pole = diff.subs({b2:d-1,lapB:(8-24*d)/a**2})
zero(pole.coeff(t,3).subs(d,d0))
zero(pole.coeff(t,4).subs(d,d0)-u*nu*(1+e)*(d0-1)/4)
J = sy.Matrix([h,c-2*h*h,pole.coeff(t,3)]).jacobian([h,c,d])
zero(J.det()-u*u*(1+e+1/(R*a*a))/3)
# The quadratic maximum and the next term under the rescaling t=δ+zδ^(3/2).
r,z,k,peak,A = sy.symbols('r z k peak A')
jet = -k*r**4/2-(A-peak)*r**6+k*r*r*t-k*t*t/2+A*t**3
zero(sy.expand(jet.subs(t,r**2+z*r**3)).coeff(r,6)-peak+k*z*z/2)
_,_,_,_,H0,curv,C,shift = initial(T('1e-4'),64)
angle = np.arccos(np.sqrt(T(5)/8))
fraction = (2*angle-np.sin(2*angle))/pi
dstar = (8+24*R0*l/L0)/(24+24*R0*l/L0)
assert H0<0 and 0<shift<-C/2 and 0<dstar<1
assert abs(C+.00012487405)<1.e-11
print('kappa, C at pole, uniform correction, cap fraction, d*',
      kappa,C,shift,fraction,dstar)
