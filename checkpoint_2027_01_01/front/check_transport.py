"""Ray integral of transport on the exact flat quadrupole pulse."""
from fractions import Fraction
from math import comb
import numpy as np
from numpy.polynomial.legendre import leggauss


def speed_polynomial():
    # f=(1-lambda^2)^3 lambda^4 (1-z)^3 (z^2+b z+c) (1-h J/P^2),
    # z=4 lambda^2. Orthogonality under lambda^6 (1-z)^3 dlambda.
    def moment(j):
        return sum(Fraction((-1)**i*comb(3,i),7+2*j+2*i) for i in range(4))
    m0,m1,m2,m3 = [moment(j) for j in range(4)]
    b=(m1*m2-m0*m3)/(m0*m2-m1*m1)
    c=-(m2+b*m1)/m0
    assert m3+b*m2+c*m1==0 and m2+b*m1+c*m0==0
    return float(b),float(c)


def pulse(r, t, side):
    # Z=r F''+3F'+3 F/r, F=(1-r+side*t)_+^5/30.
    x=np.maximum(1-r+side*t,0.)
    f, g, h, j, k=x**5/30,x**4/6,2*x**3/3,2*x*x,4*x
    return (r*h+3*g+3*f/r, -r*j-2*h-3*g/r-3*f/r**2,
            side*(r*j+3*h+3*g/r), side*(-r*k-2*j-3*h/r-3*g/r**2),
            r*k+3*j+3*h/r)


def integrate(d, n, scale=1):
    # Last two axes are speed and radial cosine. First is time on the ray.
    nodes,weights=leggauss(n)
    speed=(1+nodes[:,None])/4
    cosine=nodes[None,:]
    v=speed*cosine
    W=(1-speed**2)**(-0.5)
    P2=(W*speed)**2
    w=P2*(1-cosine**2)
    dp=2*np.pi*weights[:,None]*weights[None,:]/4*speed**2*W**5
    b,c=speed_polynomial()
    z=4*speed**2
    q=z*z+b*z+c
    base=(1-speed**2)**3*speed**4*(1-z)**3
    f=base*q
    fE=(base*(8*speed*(2*z+b))+f*(-6*speed*W**2+4/speed-24*speed/(1-z)))/(speed*W**3)
    weight=w**2/W**3*dp/(1-v)**2
    I0=np.sum(weight*f)
    I2=np.sum(weight*f*(1-cosine**2))
    h=scale*I0/(4*I2)
    norm=I0-h*I2
    assert I0>0 and I2>0 and norm>0
    assert abs(I0-4*h*I2-(1-scale)*I0)<1.e-12*abs(norm)
    D,N=leggauss(n//2)
    D=(1+D[:,None,None])/2
    N=N[:,None,None]/2
    lag,lagw=leggauss(8)
    # Initial radial depth changes sign at t0 at fixed speed and cosine.
    A=(1-d)*(1-v)
    t0=(2*d-d*d)/(A+np.sqrt(A*A+(1-2*v+speed**2)*(2*d-d*d)))
    assert np.all(t0>d/2) and np.all(t0<2*d)

    def segment(lo,hi,start,back):
        t=lo+(hi-lo)*D
        r=1+t-d
        b2=r*r*(1-cosine**2)
        fJ=-h*f/P2
        fe=fE*(1-h*b2)+2*h*b2*W*f/P2
        # Backward orbits in Cartesian space, with angular factors divided
        # by Y at the observation point. No subtraction of null terms.
        def source(s,side,initial=False):
            R=np.sqrt(r*r-2*r*v*s+speed**2*s*s)
            V=(r*v-speed**2*s)/R
            Y=(R+s*V)/r
            B=-s/(W*r*R)
            Z,Zr,Zt,Ztr,Ztt=pulse(R,t-s,side)
            if initial:
                Zt,Ztr,Ztt=2*Z,2*Zr,0.
            return (V*fe*B*Zt/R**4+
                    Y*((fe/(W*R**2)+2*fJ)*Ztr+2*fJ*V*Ztt)/(4*R**2))

        result=source(t,1,True) if start else 0.
        # Limit each integration interval to the support of that pulse.
        if start:
            stop=t
        else:
            B=d*(2*r+d)
            A=r+d-r*v
            stop=B/(A+np.sqrt(A*A-(1-speed**2)*B))
        if back:
            B=r*r-(1-t)**2
            A=1-t+r*v
            begin=B/(A+np.sqrt(A*A+(1-speed**2)*B))
        for a,bw in zip((lag+1)/2,lagw/2):
            result=result+bw*stop*source(a*stop,1)
            if start:
                s0=begin if back else 0.
                result=result+bw*(t-s0)*source(s0+a*(t-s0),-1)
        return -np.sum((hi-lo)*N*r**3/4*w**2/W*dp*result)

    early=segment(0,d/2,True,False)+segment(d/2,t0,True,True)+segment(t0,2*d,False,False)
    late=segment(2*d,1+d,False,False)
    return np.array([early,late,early+late])*12/(d**3*norm),h,norm


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    target=np.array([1.,-.5,.5])
    rows=[]
    print('n delay launch propagation total')
    for n in (20,28):
        table=[]
        for d in [1/100,1/200,1/400,1/800]:
            val,h,norm=integrate(d,n)
            table.append(val)
            print(n,d,*(format(x,'.10f') for x in val))
        error=np.abs(table-target)
        assert np.all((error[1:]/error[:-1]>.47)&(error[1:]/error[:-1]<.53))
        assert np.max(error[-1])<6.e-4
        assert np.max(abs(2*table[-1]-table[-2]-target))<2.e-6
        rows.append(np.array(table))
    gap=np.max(abs(rows[0]-rows[1]))
    print(f'h={h:.12g}, I(1)={norm:.12g}, maximum refinement gap {gap:.3g}')
    assert gap<5e-8
    for scale in (0,2):
        # Equal and reversed endpoint controls. Check values after linear extrapolation.
        ratio=(1-scale)/(1-scale/4)
        target=np.array([1.,(ratio-1)/2,(ratio+1)/2])
        fine=integrate(1/800,28,scale)[0]
        coarse=integrate(1/400,28,scale)[0]
        extrapolated=2*fine-coarse
        print(f'endpoint ratio {ratio:g}, extrapolated values',extrapolated)
        assert np.max(abs(extrapolated-target))<2.e-5
