"""Numerical approach to the fixed-duration, thin-tail law."""
from pulse import B0, K, Launch, rise, switch, beta, evaluate, integrate, np


def coefficient(launch,b=B0,nodes=64):
    z,w = np.polynomial.legendre.leggauss(nodes)
    t = b*(z-1)/2
    r = np.tan(launch.last+t)
    f = 1+r*r
    a = 3*(1+4*K/(3*f))**2
    assert np.all(a>4*K/(3*f)) and np.all(a>8*K*(K-3)/(15*f**2))
    d,_,_ = rise(t,b,9)
    p0 = float(launch.cauchy(np.array([launch.last]))[0,0])
    return (4/3)*p0**2*(b/2)*np.dot(w,f*a*d*d)


def acceleration(order):
    u = (order-2)/(4*order-6)
    s = (1-np.sqrt(1-4*u))/2
    value = (order-1)*np.sqrt(1-4*u)*u**(order-2)/beta(order,order)
    assert np.isclose(value,switch(s,1.,order)[2],rtol=1.e-13)
    return value


def run():
    p = Launch(.16)
    c = coefficient(p)
    assert abs(coefficient(p,nodes=32)/c-1)<1.e-12
    gain = acceleration(7)
    print('p_star, beta acceleration, sharp and beta constants',
          p.cauchy(np.array([p.last]))[0,0],gain,16*c,gain**2*c,flush=True)
    for tail,n in [(.04,120),(.02,200),(.01,320),(.005,480),(.0025,800),(.0025,1200)]:
        p = Launch(tail)
        r,val,_,_ = evaluate(p,n)
        cost = integrate(r,8*val[3])
        scale = (tail*p.width)**4
        ratio = cost*scale/(gain**2*c)
        print(tail,n,cost,ratio,flush=True)
        yield ratio


if __name__=='__main__':
    ratios = np.array(list(run()))
    assert np.all(np.diff(abs(ratios[:5]-1))<0)
    assert abs(ratios[-1]-1)<.05
    assert abs(ratios[-1]-ratios[-2])<.01


def static_limit(tail,n):
    from envelope import exact_pole
    p = Launch(tail)
    z,w = np.polynomial.legendre.leggauss(64)
    t = B0*(z-1)/2
    r = np.tan(p.last+t)
    f = 1+r*r
    a = 1+4*K/(3*f)
    v = np.zeros_like(r)
    h = np.array([v,-1-2*K/f,-2/f,1/np.sqrt(f),v,-1/np.sqrt(f)])
    density,ok = exact_pole(r,h[:,None,:])
    assert np.all(ok) and np.allclose(density[0],a/(1-r*r/(3*f)))
    coeff = B0/6*np.dot(w,r**1.5*f*density[0]*rise(t,B0,9)[0])
    coeff *= float(p.cauchy(np.array([p.last]))[0,0])
    beta_max = .25**6/beta(7,7)
    x,_,lo,hi = evaluate(p,n,dec=True)
    rel = integrate(x,np.stack([lo,hi]))*(tail*p.width)/(coeff*beta_max)
    print('DEC',tail,n,coeff,coeff*beta_max,rel)
    return rel


if __name__=='__main__':
    ratios = [static_limit(.02,160),static_limit(.01,240),static_limit(.005,480)]
    assert np.all(1.14<ratios[-1]) and np.all(ratios[-1]<1.16)
    assert np.all(np.diff(abs(np.array(ratios)-1),axis=0)<0)
