"""Resolve the missing mass anchor on part of the previous optical example."""
from waves import Window, source, np, CAP
from identify import column, recovery, shear_column
from identify import prior, C, invert
optics, Cp, cumulative, a, b = prior.optics, prior.Cp, prior.cumulative, prior.a, prior.b
from scipy.integrate import simpson
from check_diagonal import sample


def old_pair():
    r,D,m = optics(8192,1.)
    s = (r-a)/(b-a)
    def bump(left,right):
        z = np.clip((s-left)/(right-left),0.,1.)
        return (4*z*(1-z))**4
    def total(y):
        return cumulative(r,y)[-1]
    first,second,inner = bump(.630,.745),bump(.78,.89),bump(.15,.31)
    travel = lambda y: total(y/(1+r*r))
    change = 1.e-5*(first-second*travel(first)/travel(second))
    moment = lambda y: total(Cp(r)*y)
    k = -moment(change*(2*D+change))/moment(inner)
    other = np.sqrt((D+change)**2+k*inner)
    m2 = invert(r,other,-1,1.)
    band = (s>=.36)&(s<=.60)
    elapsed = cumulative(r,(other-D)/(1+r*r))
    assert np.max(abs(elapsed[band]-elapsed[-1]))<1.e-17
    assert np.min(np.diff(m2))>0.
    x,y = r[band],D[band]
    assert np.max(abs(y-other[band]))<2.e-15
    def integral(mass):
        return simpson(1/(x*x*y*(1-C(x)*mass)),x=x)
    one,two = m[band],m2[band]
    from identify import exterior_bounds
    lo,hi = exterior_bounds(x,y,1.,b)
    print("earlier pair optical bounds",lo,hi)
    assert lo<two[0]<one[0]<hi and .002<hi-lo<.0022
    delta = simpson(C(x)*(two-one)/(x*x*y*(1-C(x)*one)*(1-C(x)*two)),x=x)
    print('same-timing pair',np.mean(two-one),'two-mode column split',delta)
    assert delta<0 and abs(integral(two)-integral(one)-delta)<1.e-19
    for truth in (one,two):
        recovered,slope = recovery(x,y,integral(truth),1.)
        err = max(abs(recovered-truth))
        print('error',err,'inverse slope',1/slope)
        assert err<3.e-11


def window_test(name="AS",first=.0001):
    c = source(name)
    w = Window(c,times=np.linspace(first,.00075,801))
    r = w.start[::-1]
    m = c.enclosed(r)
    D = (1+r*r)/(c.lapse(r)*np.sqrt(c.F(r)))
    print(name,'anchor',m[0])
    for chi in (0.,.25,.5):
        diag = w.diagonal(440,chi)
        J = column(w,diag-w.diagonal(8,chi))
        mass,slope = recovery(r,D,J[-1]-J[0],CAP)
        err = max(abs(mass-m))
        print(chi,'recovered profile error',err,'slope',slope)
        assert err<3.e-8
        ratio = 1/(D*(1-C(r)*mass))
        column_rho = 1.5*np.trapezoid(ratio/r**3,x=mass)
        V = shear_column(w,diag,440)
        smooth = 15/4+440.75/r**2+2.25*mass/r**4
        implied = .25+.5*(V[-1]-V[0]-simpson(ratio*smooth,x=r))/column_rho
        print('inferred constant shear ratio from both columns',implied)
        assert abs(implied-chi)<.001
    return w,c,r,m,D,slope


def pulses(inputs,x,limit,steps):
    from check_diagonal import AREA
    w,c,r,m,D,slope = inputs
    weights = np.linalg.solve(np.array([x**j for j in range(3)]),[1.,0.,0.])
    observed = []
    durations = []
    for time in w.t[[0,-1]]:
        raw = []
        spans = []
        for dt in x*limit:
            z = Window(c,times=np.linspace(time-dt,time,steps+1))
            span = np.ptp(z.t)
            spans.append(span)
            raw.append([span*AREA*sample(z,j,.25) for j in (2,20)])
        observed.append(raw)
        durations.append(spans)
    def estimate(data):
        K = np.einsum('i,ti->t',weights,(data[:,:,1]-data[:,:,0])/(AREA*np.array(durations)))
        J = column(w,K[:,None])[[0,1],[0,-1]]
        return J[1]-J[0]
    data = np.array(observed)
    result = estimate(data)
    recovered,_ = recovery(r,D,result,CAP)
    err = max(abs(recovered-m))
    # Noise per signed reading of B/2, relative to a unit initial bump.
    gain = np.sum(abs(weights)/x)
    coeff = -2/(432*AREA*limit)*np.einsum('t,i,k->tik',
             np.array([-1.,1.])/w.dui[[0,-1]],weights/x,[-1.,1.])
    amp = np.sum(abs(coeff))
    eta = .01*m[0]*slope/amp
    # Adversarial sign choices saturate the linear functional bound.
    shifts = []
    for sign in (-1.,1.):
        biased = estimate(data+sign*eta*np.sign(coeff))
        assert abs((biased-result)/(sign*amp*eta)-1)<3.e-6
        alternative,_ = recovery(r,D,biased,CAP)
        shifts.append((alternative[0]-recovered[0])/m[0])
    assert max(abs(np.array(shifts)-[-.01,.01]))<2.e-6
    print('durations',limit*x,'weights',weights,'steps',steps,'gain',gain)
    print('estimate',recovered[0],'profile error',err,'one percent scale',eta,'shifts',shifts,flush=True)
    return gain,eta,err,recovered[0]


def optimal(n):
    j = np.arange(n)
    u = np.cos(np.pi/(2*n))
    x = (u-np.cos((j+1)*np.pi/n))/(1+u)
    lagrange = np.array([np.prod(x[j!=i]/(x[j!=i]-xi)) for i,xi in enumerate(x)])
    assert np.all(np.sign(lagrange)==(-1.)**j)
    assert max(abs(np.array([x**i for i in j])@lagrange-(j==0)))<1.e-10
    assert abs(np.sum(abs(lagrange)/x)-n/np.tan(np.pi/(4*n)))<1.e-9
    return x


def compare_designs():
    inputs = window_test()
    base = np.array([1/16,1/4,1.])
    u = np.sqrt(3)/2
    for n in range(1,13):
        optimal(n)
    best = optimal(3)
    one = pulses(inputs,base,8.e-6,120)
    two = pulses(inputs,best,8.e-6,120)
    three = pulses(inputs,best,96.e-6,120)
    four = pulses(inputs,best,96.e-6,240)
    assert abs(two[0]-6*(1+u))<1.e-12
    assert abs(two[1]/one[1]-one[0]/two[0])<1.e-10
    assert abs(three[1]/two[1]-12.)<1.e-10
    assert max(row[2] for row in (one,two,three,four))<2.e-6
    assert 5.54e-15<four[1]<5.56e-15 and four[2]<1.e-7
    from identify import exterior_bounds
    def limits(case):
        w,c,r,m,D,slope = case
        bound = exterior_bounds(r,D,CAP)
        shifted = exterior_bounds(r,D*(1.-1.e-10),CAP)
        print("anchor bounds relative to truth",bound-m[0],"with changed clock",shifted-m[0])
        assert bound[0]<=m[0]<=bound[1]
        return bound
    wide = limits(inputs)
    assert 8.e-11<np.ptp(wide)<8.3e-11
    assert all(row[3]<wide[0] for row in (one,two,three,four))
    interior = window_test(first=.0006)
    narrow = limits(interior)
    five = pulses(interior,best,96.e-6,120)
    assert narrow[0]<five[3]<narrow[1] and five[2]<1.e-7
    assert narrow[0]>five[3]*.99 and narrow[1]<five[3]*1.01


if __name__=='__main__':
    old_pair()
    compare_designs()
