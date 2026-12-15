"""Five scalar slopes with a common unknown gain and offset, FIVE.md."""
import itertools
import sympy as s
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")
m, x, u, d, H, t = s.symbols("m x u d H t",real=True)
q = m+6*x
B = (x*u/d-d)/2
V = (2160*x*x-432*m*x-4*m*m
     +u*(1296*x**3+12*(52*m-12)*x**2-36*(12-m)*m*x+16*m**3+60*m*m))/(64*q**2)
raw = (s.Rational(33,8)-18*x/q)*B*d-15*H*d/8+9*d*d/8-V
C = (1-15*d*d-30*H*d-15*u)/16+9*u*x/2
J = 3*x*(3*d*d-13*u*x+6*u+2)
D = 72*x*x*(u*x-u-1)
assert s.cancel(raw-(-u*m/4+C+J/q+D/q**2))==0


def abscissa(degrees):
    return [k*(k+2)-3 for k in degrees]


def invert(degrees, readings):
    z = abscissa(degrees)
    assert len(set(z))==len(z)==len(readings)==5
    w = [s.prod(i-j for j in z if j!=i) for i in z]
    poly = s.Poly(sum(y*(i+t)**2/v for y,i,v in zip(readings,z,w)),t)
    A,B0,C0 = [s.factor(poly.nth(j)) for j in (2,1,0)]
    if A == 0:
        assert B0<0
        r = -C0/B0
    else:
        disc = s.factor(B0**2-4*A*C0)
        assert disc>0
        r = s.simplify((-B0-s.sqrt(disc))/(2*A))
    assert r>0 and poly.diff().eval(r)<0
    # Interpolate in q at four points, check the fifth deterministically.
    numerator = s.Poly(s.interpolate([(i+r,y*(i+r)**2)
                        for i,y in list(zip(z,readings))[:4]],t),t)
    assert s.simplify(numerator.eval(z[-1]+r)-readings[-1]*(z[-1]+r)**2)==0
    L, _, j, b = [s.factor(numerator.nth(i)) for i in (3,2,1,0)]
    assert L<0 and b<0
    xx = r/6
    rr = s.factor(b/(288*xx**2*L)+xx-1)
    assert rr>0
    gain = -4*L*rr
    dd = s.sqrt(s.factor((j/(3*gain*xx)+13*xx/rr-6/rr-2)/3))
    assert dd>0
    bi = (xx/rr/dd+dd)/2
    hh = -s.sqrt(s.factor(bi**2-1-1/rr))
    assert hh<0 and bi-dd > -hh
    return rr,xx,dd,hh,gain


R0, M0, mu0 = map(s.Rational,('4.69','.4890575','9.395'))
d0 = 2*M0/R0**3
H0 = -s.sqrt((mu0/(4*M0*R0)+d0/2)**2-1-R0**-2)
params = {u:R0**-2,x:mu0/R0**2,H:H0,d:d0}
def exact_test():
    degrees = (2,3,5,11,48)
    for gain,offset in [(1,0),(s.Rational(7,3),-9)]:
        readings = [s.cancel(gain*raw.subs(params).subs(m,i)+offset)
                    for i in abscissa(degrees)]
        recovered = invert(degrees,readings)
        assert all(s.simplify(a-b)==0 for a,b in
                   zip(recovered,(R0**2,params[x],d0,H0,gain)))
    # Every column of the local derivative follows from polynomial
    # interpolation of q^3 times a unit input error.
    q0 = [i+6*params[x] for i in abscissa(degrees)]
    a,c = s.symbols('gain offset')
    forward = [a*raw.subs(m,i)+c for i in abscissa(degrees)]
    P = [x,u,d,a,c]
    jac = s.Matrix(forward).jacobian(P).subs({**params,a:1,c:0})
    y = np.array(q0,dtype=float)
    jac = np.array(jac.evalf(24),dtype=float)
    inv = local(y)
    np.testing.assert_allclose(inv@jac, np.eye(5)[:3], atol=1.e-8)
    print("Exact reconstruction, affine calibration and Jacobian passed")


def local(z):
    # Each row has the five q_i. Interpolation columns are q_i^3/w_i
    # times the polynomial whose roots are the other four nodes.
    x0,u0,h0 = map(float,(params[x],params[u],d0))
    j,b = float(J.subs(params)),float(D.subs(params))
    w = np.ones_like(z)
    for k in range(1,5):
        w *= z-np.roll(z,k,axis=-1)
    p4 = z**3/w
    p0 = p4*np.prod(z,axis=-1,keepdims=True)/z
    p1 = -p0*(np.sum(1/z,axis=-1,keepdims=True)-1/z)
    p2 = p4*((np.sum(z,axis=-1,keepdims=True)-z)**2
             -np.sum(z*z,axis=-1,keepdims=True)+z*z)/2
    dx = -p0/(12*b)
    db = p1+6*j*dx
    dr2 = (1/u0+1-x0)*(db/b+4*p4/u0-2*dx/x0)+dx
    du = -u0*u0*dr2
    da = -4*p4/u0-du/u0
    dd = ((p2-j*(da+dx/x0))/(3*x0)+13*u0*dx+(13*x0-6)*du)/(6*h0)
    return np.stack((dx,du,dd),axis=-2)


def conditioning(degrees):
    m0 = np.asarray(degrees,dtype=float)
    m0 = m0*(m0+2)-3
    x0,u0 = float(params[x]),float(params[u])
    z = m0+6*x0
    inputs = -m0*u0/4+float(C.subs(params))+float(J.subs(params))/z+float(D.subs(params))/z**2
    dx,du,dd = np.moveaxis(local(z),-2,0)
    rows = (dx/x0,-du/(2*u0),dd/float(d0),dd/float(d0)-1.5*du/u0,dx/x0-du/u0)
    relative = [np.sum(np.abs(row*inputs),axis=-1) for row in rows]
    scale = np.ptp(inputs,axis=-1)
    span = [np.sum(np.abs(row),axis=-1)*scale for row in rows]
    return np.stack(relative+span,axis=-1)


if __name__=='__main__':
    exact_test()
    for deg in ((2,3,4,5,6),(2,3,5,11,48),(12,13,14,15,16)):
        print(deg, conditioning(deg))
    groups = itertools.combinations(range(2,49),5)
    best = [None]*10
    count = 0
    while batch:=list(itertools.islice(groups,16000)):
        count += len(batch)
        table = conditioning(batch)
        for k,i in enumerate(np.argmin(table,axis=0)):
            trial = float(table[i,k]),batch[i]
            if best[k] is None or trial < best[k]:
                best[k] = trial
    assert count == 1533939
    print(count,best)

    assert [b[1] for b in best] == [(2,3,4,6,48)]*5+[(2,3,4,6,8)]*4+[(2,3,4,5,6)]
    assert 319560 < best[3][0] < 319561 and 3.11e6 < best[8][0] < 3.12e6
