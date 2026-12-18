"""Check donor matching, the initial optical map and the fixed-front delay."""
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from timing import CoreRays, MU, RE, KE, BOE, TE, rr
from predict import Free
from static_cloud import Cloud

LOW, HIGH = 4.67, 4.690


def profile(mass, a=LOW, b=HIGH, n=200):
    s = np.linspace(0.,1.,n+1)
    r = a+(b-a)*s
    return Cloud(r, (s*(1-s))**2/r**3, total_mass=mass)


def check_trajectory(rays, mass):
    # Obtain speed directly from the first integral, using radius as variable.
    d = rays.dust(mass)
    m = RE**2*(np.sqrt(1+RE**2+KE**2-mass/RE**2)-BOE)/2
    assert abs(m-d.m)<2.e-14
    E = BOE+m/RE**2
    def path(r):
        f = 1+r*r-MU/r**2
        bo = E-m/r**2
        k = np.sqrt(bo*bo-f)
        bi = E+m/r**2
        return np.array([1., bo/f, bi/(1+r*r-mass/r**2)])/k
    for i in (0,len(rays.t)//2,-1):
        R = d.R[i]
        tau,To,Ti = (quad(lambda r:path(r)[j], R, RE)[0] for j in range(3))
        checks = [tau-d.tau[i], Ti-d.Ti[i],
                  To+rr.tortoise(RE,MU)-rr.tortoise(R,MU)-rays.u[i],
                  Ti+rr.tortoise(RE,mass)-rr.tortoise(R,mass)-d.L[i]]
        assert max(abs(x) for x in checks)<1.e-14
        # Recover the crossing event and compare the outgoing wall label.
        assert abs(TE+To-rr.tortoise(R,MU)-(TE-rr.tortoise(RE,MU)+rays.u[i]))<1.e-14
    print('M R_cross tau_cross Ti_cross dust mass',mass,d.R[0],d.tau[0],d.Ti[0],d.m)


def check_variation(rays):
    zero = rays.map()
    dm = rays.variation()
    assert abs(dm.m+1/(4*np.sqrt(1+RE**2+KE**2)))<2.e-15
    assert .00104<min(dm.K)<=max(dm.K)<.00115
    print('dR dL dK dm at M=0',dm.R[0],dm.L[0],dm.K[0],dm.m)
    for a,b in ((LOW,4.68),(LOW,HIGH),(4.6888,HIGH)):
        cloud = profile(1.,a,b)
        deriv = rays.derivative(cloud)
        assert max(abs(deriv.x+dm.L-cloud.linear_delay(zero.r,RE)))<2.e-17
        if b<=4.68:
            assert max(deriv.width)<0
        if a>=4.6888:
            assert min(deriv.width)>0
        # Fourth-order forward differences. Use the full mass-dependent map.
        weights = np.array([-25,48,-36,16,-3])/12
        step = .2
        profiles = [profile(j*step,a,b) for j in range(5)]
        data = np.array([rays.map(c) for c in profiles])
        fd = np.einsum('i,ijk->jk',weights,data)/step
        for A,B in zip(fd,deriv):
            assert max(abs(A/B-1))<3.e-7
        delay_derivative = weights @ [rays.delay(c) for c in profiles]/step
        assert abs(delay_derivative-rays.h*deriv.x[0]/zero.width[0])<2.e-14
        print('profile bounds, dx dr dW d(delay)',a,b,deriv.x[0],deriv.r[0],
              deriv.width[0],delay_derivative)


def check_mass(rays,mass):
    zero = rays.map()
    d = rays.dust(mass)
    outer,inner = (rays.shell(mass,a) for a in (HIGH,LOW))
    clouds = [profile(mass,a,b) for a,b in ((4.6888,HIGH),(LOW,HIGH),(LOW,4.68))]
    labels = [rays.map(c) for c in clouds]
    # Increasing enclosed mass at every radius. The innermost cloud and
    # inner limiting shell give identical optics throughout this window.
    order = np.array([outer.x]+[v.x for v in labels]+[inner.x])
    assert np.min(np.diff(order,axis=0))>-1.e-15
    assert np.max(abs(order[-1]-order[-2]))<1.e-15
    assert np.all((order-zero.x)>.00025*mass*rays.u)
    assert np.all((order-zero.x)<.00106*mass*rays.u)
    delays = [rays.delay(c) for c in clouds]
    assert 0<delays[0]<delays[1]<delays[2]
    for c,v,dt in zip(clouds,labels,delays):
        assert np.max(abs(c.travel(v.r,d.R)-d.Ti))<2.e-15
        assert abs(CubicSpline(rays.t,v.x)(dt)-zero.x[0])<2.e-15
        assert np.max(abs(v.width+rays.h*CubicSpline(rays.t,v.x)(rays.t,1)))<4.e-13
    print('M min dx/W max dx/W middle profile delay',mass,
          (outer.x[0]-zero.x[0])/zero.width[0],(inner.x[0]-zero.x[0])/zero.width[0],delays[1])


def check_thresholds(rays):
    zero = rays.map()
    for a,expected in ((LOW,6.29359),(HIGH,8.35611)):
        deriv = rays.shell_derivative(a)
        def shift(mass):
            return (rays.shell(mass,a).x[0]-zero.x[0])/zero.width[0]
        roots = [brentq(lambda m:shift(m)-f,0.,9.3) for f in (.0001,.001,.01)]
        assert abs(roots[-1]-expected)<5.e-6
        print('shell, dx/W per mass, dW/W per mass, threshold masses',a,
              deriv.x[0]/zero.width[0],deriv.width[0]/zero.width[0],*roots)


if __name__=='__main__':
    receiver = Free(20,.025,100)
    rays = CoreRays(receiver)
    assert .00029<min(rays.u)<=max(rays.u)<.000465
    assert 4.695<RE<4.696 and .489<KE<.490 and 9.39<MU<9.4
    zero, d = rays.map(), rays.dust(0.)
    assert max(abs(zero.x+receiver.Ui))<2.e-15
    assert max(abs(zero.width-rays.h*receiver.dui))<1.e-16
    assert max(abs(d.R-receiver.R))<3.e-14
    assert max(abs(zero.x-rays.map(profile(0.)).x))<1.e-15
    print('zero-mass first u R L x r W',rays.u[0],d.R[0],d.L[0],zero.x[0],zero.r[0],zero.width[0])
    check_trajectory(rays,0.)
    check_variation(rays)
    for mass in (.001,.01,.1,1.,5.,9.,9.39599):
        check_trajectory(rays,mass)
        check_mass(rays,mass)
    check_thresholds(rays)
    for mass in (-.01,MU):
        try:
            rays.dust(mass)
        except ValueError:
            continue
        raise AssertionError('Invalid jump accepted')
