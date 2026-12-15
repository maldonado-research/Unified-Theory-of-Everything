"""Independent finite-time wall evolution in conserved variables. See SECOND.md."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy.special import roots_jacobi

if not __debug__:
    raise RuntimeError('Enable assertions')

T = np.longdouble
delta = T('.0001')
mass = T('.0025')
phi0,u0,R0 = T('.006'),T('.001'),T('.00037')
v = mass*(T('.001215')+np.sqrt(2*T('.01272')/mass)-phi0)
e0 = R0+u0*u0/2+v*v/(2*mass)
p0 = R0/3+u0*u0/2-v*v/(2*mass)
l = 1+e0
L0 = e0-e0**2-3*l*p0
omega = np.pi*(2*np.arange(16384)+1)/6
weights = 40000/(6*(omega**2+10000))
g = np.sqrt(T(8))
iomega = 1j*omega


def grid(m):
    """Legendre-Lobatto collocation. Integrate S^3 averages by moments."""
    x = np.r_[1.,roots_jacobi(m-1,1,1)[0][::-1],-1.].astype(T)
    gap = x[:,None]-x[None,:]+np.eye(m+1)
    bary = 1/np.prod(gap,axis=1)
    D = bary[None,:]/(bary[:,None]*gap)
    D -= np.diag(D.sum(1))
    U = [np.ones_like(x),2*x]
    for j in range(2,m+1):
        U.append(2*x*U[-1]-U[-2])
    wt = np.linalg.solve(np.array(U,dtype=float),np.eye(m+1)[0]).astype(T)
    wt /= sum(wt)
    assert max(abs(D@(x*x)-2*x))<1.e-11 and abs(wt@x**2-T('.25'))<1.e-14
    return x,D,wt


def evolve(m,steps,initial=None):
    x,D,wt = grid(m)
    Dc = D.astype(complex)
    y = 1-x*x
    # Independently initialize the single harmonic marker experiment.
    shape = (1-T('.01')*(4*x*x-1)/3)**T('.75')
    norm = wt@shape
    n0 = shape/norm
    B = 8*np.sum(weights,dtype=T)/norm**(T(4)/3)
    slope = -6*l*u0*v
    c0 = L0+slope*delta
    H0 = (slope*delta**2/2 - delta**3*(
          l*(mass*u0**2-v*v+B*u0**2/3)
          - B*T('.01')*u0**2*(l+L0/(3*R0))/6))
    assert abs(c0-T('.051047840871990598587'))<1.e-16
    assert abs(H0/T('-2.4215050291142805066e-13')-1)<1.e-13

    def decode(b,W,dE,dj):
        h = c0*np.exp(-2*b)
        f = h*y
        E = R0+dE
        dR = dE-3*f*W*W/(2*E+np.sqrt(4*E*E-3*f*W*W))
        speed = W/(E+(R0+dR)/3)
        gamma = 1/np.sqrt(1-f*speed**2)
        n = (n0+dj)/gamma
        return h,f,dR,speed,n,gamma

    def rhs(A,U):
        b,H,dphi,du,dE,W,dj = A
        h,f,dR,speed,n,gamma = decode(b,W,dE,dj)
        u = u0+du
        db,dx = D@b,D@dphi
        j = n0+dj
        N = np.cbrt(n)
        F = -g*n*N*(U.real@weights)
        # Trace curvature in the Gaussian normal frame.
        dV = dphi*(mass*dphi/2-v)
        dK = du*(u0+du/2)
        grad = f*dx**2
        de = dE+dV+dK+grad/2
        dp = dE/3-dV+dK-grad/6
        dL = ((1-2*e0-3*p0-de)*de - 3*(l+de)*dp
              + 3*f*(W-u*dx)**2 - f*f*(dx*dx+W*speed)**2)
        def lap(d):
            return y*(D@d)-3*x*d
        def div(B):
            return h*(lap(B)+y*db*B)
        Ht = (dL-slope*delta-c0*np.expm1(-2*b)-2*H*H
              + h*(2*lap(db)+y*db*db)/3)
        ut = -3*H*u+div(dx)+F+v-mass*dphi
        Et = -4*H*(R0+dE)-div(W)-F*u
        Wt = (-3*H*W-h*(y*(D@(W*speed))-4*x*W*speed)
              - (D@dR)/3 + F*dx)
        jt = -3*H*j-div(j*speed)
        # Every complex oscillator is evolved explicitly, including advection.
        vel = f*speed
        Ut = iomega*U
        Ut *= np.asarray(N/gamma,float)[:,None]
        Ut += np.asarray(g*(u+vel*dx),float)[:,None]
        Ut -= np.asarray(vel,float)[:,None]*(Dc@U)
        return np.array([H,Ht,u,ut,Et,Wt,jt]),Ut

    A = np.zeros((7,m+1),dtype=T)
    A[1] = H0
    if initial is None:
        U = np.zeros((m+1,len(omega)),dtype=complex)
    else:
        U = np.array([initial(float(q)**(-1/3),float(H0)) for q in n0])
    work0 = abs(U[0])**2@weights/2
    dt = delta/steps
    means = []
    errors = []
    def read():
        b,H,dphi,du,dE,W,dj = A
        h,f,dR,speed,n,gamma = decode(b,W,dE,dj)
        volume = wt*np.exp(3*b)
        central = volume@H/volume.sum()
        pole = H[0]-h[0]*speed[0]
        work = abs(U[0])**2@weights/2-work0
        count_error = abs(wt@(n0*np.expm1(3*b)+dj*np.exp(3*b)))
        # The pole has no radial transport.
        ratio = dj[0]/n0[0]
        correction = np.expm1(T(4)/3*np.log1p(ratio))
        work_error = abs(dR[0]-R0*correction-n[0]**(T(4)/3)*work)
        force = -g*n[0]**(T(4)/3)*(U[0].real@weights)
        errors.append([count_error,work_error])
        means.append(central/delta**3)
        return np.array([central/delta**3,pole/delta**3,force,work])
    read()
    for j in range(steps+3):
        p1,q1 = rhs(A,U)
        p2,q2 = rhs(A+dt/2*p1,U+float(dt/2)*q1)
        p3,q3 = rhs(A+dt/2*p2,U+float(dt/2)*q2)
        p4,q4 = rhs(A+dt*p3,U+float(dt)*q3)
        A += dt/6*(p1+2*p2+2*p3+p4)
        U += float(dt/6)*(q1+2*q2+2*q3+q4)
        res = read()
        if j+1==steps:
            central = res
    # Locate the two crossings close to t/delta = 1, using a local quartic.
    coeffs = np.polynomial.polynomial.polyfit(
        np.arange(-3,4),np.array(means[-7:],float),4)
    roots = np.polynomial.polynomial.polyroots(coeffs)
    events = [1+z.real/steps for z in roots if abs(z.imag)<1.e-10 and abs(z.real)<3]
    assert len(events)==2 and events[0]<1<events[1]
    assert np.max(errors,axis=0)[0] < 5.e-25
    # A nonzero initial energy requires subtracting nearly equal numbers.
    assert np.max(errors,axis=0)[1] < (5.e-23 if initial is None else 5.e-18)
    print('steps',steps,'angular order',m)
    print('rates at delta, pole force and work',central)
    print('crossings',list(map(float,events)),'count and work errors',np.max(errors,axis=0))
    return central,events

def check():
    np.set_printoptions(precision=12)
    rows = [evolve(*job) for job in ((8,32),(12,64),(16,128))]
    # Read the Taylor solver only after the independent integrations.
    import series
    row = series.solution(delta=delta,order=24,size=32)
    rates,events = series.summary(row)
    reference = np.r_[rates,series.evaluate(row['force'],1)[0],
                      series.evaluate(row['energy'],1)[0]]
    for central, roots in rows:
        assert central[0]>0>central[1]
        np.testing.assert_allclose(central,reference,rtol=2.e-8,atol=0)
        np.testing.assert_allclose(roots,events,rtol=0,atol=2.e-10)
    values = np.array([central for central,_ in rows])
    ratio = abs((values[0]-values[1])/(values[1]-values[2]))
    print('Ratio of successive differences',ratio)
    assert np.all((ratio>12)&(ratio<20))
    print('Finest run relative to Taylor',values[-1]/reference-1)
    print('Difference in first Gaussian H coefficient',
          row['H'][1,0]-6*l*u0*v*delta**2+2*row['H0']**2*delta)


if __name__=='__main__':
    check()
