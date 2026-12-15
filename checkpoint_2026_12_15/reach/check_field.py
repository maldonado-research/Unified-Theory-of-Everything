"""Uniform initial densities, quiet modes and a pole reversal. See FIELD.md."""
from fractions import Fraction as Q

import numpy as np
import sympy as sy
from scipy.optimize import brentq

if not __debug__:
    raise RuntimeError("Enable assertions")


def zero(a):
    assert sy.expand(a) == 0, a


# Directly contract Israel data, aligning the first spatial axis with D phi.
e, p, w, u, v, V, R, r, b, t = sy.symbols("e p w u v V R r b t")
g = sy.diag(-1, 1, 1, 1)
T = sy.diag(e, p+2*w/3, p-w/3, p-w/3)
T[0, 1] = T[1, 0] = u*v
S = T-g
K = -3*S+(g*S).trace()*g
Ric = -3*g+(g*K).trace()*K-K*g*K
L = (g*Ric).trace()/6
zero(Ric[0, 0]+3*L - (3*e*(2+e)-3*w*w))
zero(L - (e-e**2-3*(1+e)*p+3*u*u*v*v-w*w))
L = sy.expand(L).subs(v**2, w)
dV = sy.Symbol("dV")
D = 6*(1+e)*dV+(2*(1+e)+3*u*u-6*dV)*w-4*w**2
zero(L.subs({p:p-2*dV-2*w/3, u**2:u**2-2*dV-w})-L.subs(w,0)-D)

# Trace derivative at the pole and motion along the implicit solution.
M, lap, slope, jerk = sy.symbols("M lap slope jerk")
Lt = sy.diff(L,e)*u*lap+sy.diff(L,p)*u*(lap-2*slope)
j = Lt.subs(w,0)-M*u*lap/(4*R)
zero(j - u*(6*(1+e)*slope-(2+5*e+3*p+M/(4*R))*lap))
H, sig = sy.symbols("H sig")
trace = (e-e*e-3*(1+e)*p).subs({e:V+u*u/2+R, p:-V+u*u/2+R/3})
zero(sy.diff(trace,R)+3*u**2+4*R)
zero(sy.diff((r+H**2-e*(2+e))/r**2,r)
     - (2*e*(2+e)-r-2*H**2)/r**3)
zero(-b/4+3*b*t/4-b*t*t/2 - b*(2*t-1)*(1-t)/4)
zero(-b/4+(b/4-jerk/2)*t+jerk*t*t/2 - (t-1)*(b/4+jerk*t/2))
acc = sy.Symbol("acc")
zero(sy.diff((acc*t*t/2)**2/2,t) - acc**2*t**3/2)

# Round S^3 averages with radial variable z = sin^2 chi.
z = sy.Symbol("z")
avg = [Q(1)]
for i in range(1,10):
    avg.append(avg[-1]*Q(2*i+1,2*i+2))
assert avg[1]==Q(3,4) and avg[2]==Q(5,8)
shape = z-sig*z*z
grad2 = 4*z*(1-z)
lapshape = (6-8*z)*sy.diff(shape,z)+grad2*sy.diff(shape,z,2)
zero(lapshape.subs(z,0)-6)

# Outward rational estimates for radii, scaled mass and field terms.
A, U = Q("1e-5"), Q(".001")
Vlo, Vhi = Q(".01268186843"), Q(".01268186844")
slo, shi = Q(".0079629983149"), Q(".0079629983150")
sq = 2*Q(".01272")/Q(".0025")
d = Q(".006")-Q(".0012")-Q(".000015")
assert (400*slo+d)**2 < sq < (400*shi+d)**2
assert Vlo < 200*slo**2 < 200*shi**2 < Vhi
assert Q(".0079") < slo-A/800 and shi+A/800 < Q(".008")
Rlo, Rhi = Q(".0005"), Q(".00053")
rlo, rhi = Q(".051"), Q(".052")


def bounds(lo,hi):
    e0, e1 = Vlo+U**2/2+lo, Vhi+U**2/2+hi
    p0, p1 = -Vhi+U**2/2+lo/3, -Vlo+U**2/2+hi/3
    assert 0 < e0 < e1 < Q(".014") and -Q(".013") < p0 < p1 < 0
    l0, l1 = e0-e1**2-3*(1+e0)*p1, e1-e0**2-3*(1+e1)*p0
    return e0,e1,l0,l1


_,_,lo,hi = bounds(Rlo,Rhi)
assert rlo < lo and hi < rhi
for mat in (Rlo,Rhi):
    e0,e1,l0,l1 = bounds(mat,mat)
    if mat == Rlo:
        assert (l0-e1*(2+e1))/l1**2 > Q("9.401")
    else:
        assert (l1-e0*(2+e0))/l0**2 < Q("9.391")
assert (3*U**2+4*Rhi)*(2*Q(".014")*Q("2.014")+rhi) < 2*rlo
wmax, wxmax, wsmax = Q("2.4e-11"), Q("1.68e-10"), Q("4.8e-11")
assert rhi*4*A**2 < wmax
assert rhi*2*A**2*2*7 < wxmax
assert rhi*2*A**2*2*2 < wsmax
dv = Q(".008")*A/2
assert U**2-2*dv-wmax > Q(".00095")**2
assert U**2+2*dv < Q(".00105")**2
assert Q(".00017")*Q(".0019") > 2*Q(".008")*2*A + wxmax
assert 2*rhi*2*A*Q(".00017") < Q("4.1e-10")
assert 15*rhi*A < Q(".000009")
err = 6*Q("1.014")*Q(".00125")*A**2/4+3*wmax+4*wmax**2
ds_err = 3*wsmax+6*Q(".008")*A*wmax
assert err < Q("8e-11") and ds_err < Q("1.6e-10")
assert 6*slo*A*Q(1,8) > err
assert 6*Q(".0079")*A*avg[2] > ds_err
assert 6*slo*A > 3*4*rhi*A**2
assert 6*Q("1.014")*shi*A < Q("5e-7")
Klo = Q(".0014")
Mlo = 8*98*(Q("4.7")**2*rlo)**2
assert U*6*rlo*A*Mlo/(4*Rhi) > Klo
Koff = U*(6*Q("1.014")*shi+(2+5*Q(".014"))*6*A*rhi)
assert Koff < Q(".000049") < Klo/4
ut = Q(".000009") + Q(".008")
wt = Q("4.1e-10")
umax = Q(".00105")
et = umax*Q(".000009")+wt/2
pt = umax*(Q(".000009")+Q(".016"))+wt/6
Jbound = Q(".000052")
assert (Q("1.07")*et+3*Q("1.014")*pt+6*umax*wmax*ut
        +(3*umax**2+2*wmax)*wt) < Jbound
assert Klo/4 > 3*Jbound/2
assert Klo/32 > Q("5e-7")*Q(3,4)
assert Klo*Q(5,16) > (Q(".000049")*Q(9,8) + Q("5e-7")*Q(3,2))
print("Uniform density data, scalar pressure, mass, pole and volume checks passed.")


# Numerical illustration, separate from the rational inequalities above.
def example(count):
    phi = .006
    Vp = .0025*(phi-.001215-np.sqrt(2*.01272/.0025))
    V = 200*Vp**2
    mass = 9.39599058433817

    def initial(R):
        e = V+.5e-6+R
        p = -V+.5e-6+R/3
        return e,p,e-e**2-3*(1+e)*p

    def residual(R):
        e,p,r = initial(R)
        return (r-e*(2+e))/r**2-mass

    R = brentq(residual, .0005, .00053, xtol=1.e-18)
    e,p,r = initial(R)
    x = (np.arange(count)+.5)*np.pi/count
    z = np.sin(x)**2
    average = lambda a: np.mean(2*z*a)
    a = 1.e-5

    def fields(s):
        y = a*(z-s*z*z)
        dy = a*(1-2*s*z)
        w = 4*r*z*(1-z)*dy**2
        dV = Vp*y+.00125*y*y
        D = 6*(1+e)*dV+(2*(1+e)+3.e-6-6*dV)*w-4*w*w
        return D,y,dy,w,dV

    s = brentq(lambda s: average(fields(s)[0]),1,1.5)
    D,y,dy,w,dV = fields(s)
    u = np.sqrt(1.e-6-2*dV-w)
    gradw = 4*r*((1-2*z)*dy**2-4*z*(1-z)*a*s*dy)
    slope = Vp+.0025*y
    uz = -(2*slope*dy+gradw)/(2*u)
    wt = 8*r*z*(1-z)*dy*uz
    lap = r*((6-8*z)*dy-8*z*(1-z)*a*s)
    et,pt = u*lap+wt/2,u*(lap-2*slope)-wt/6
    Jbar = average((1-2*e-3*(p-2*dV-2*w/3))*et
                   -3*(1+e)*pt+6*u*w*(lap-slope)+(3*u*u-2*w)*wt)
    om = (2*np.arange(16384)+1)*np.pi/6
    W = np.sum(40000/(6*(om**2+10000)))
    M = 8*W*(4.7**2*r)**2
    Koff = .001*((2+5*e+3*p)*6*r*a-6*(1+e)*Vp)
    K = Koff+.001*M*6*r*a/(4*R)
    split = average((3*M*u/(4*R))**2*w)/(6*(K/4+Jbar/2))
    return np.array([R,r**(-.5),s,K,Koff,Jbar,split])


out = example(1024)
np.testing.assert_allclose(out,example(2048),rtol=2.e-11,atol=1.e-15)
assert out[3] > float(Klo) and 0 < out[4] < float(Koff)
assert abs(out[5]) < float(Jbound) and out[6]>0
print("R, radius, shape, K, uncoupled K, mean jerk, separation coefficient")
print(np.array2string(out,precision=12))
