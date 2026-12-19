"""Compare core propagation with a Green function and resolve the diagonal power."""
from coupling import Launch, trace, norm, K, np
from integral import kernel, column
from predict import experiment


def powers(a,tr):
    s = -(a.front+a.last)/2
    r = np.tan(-s)
    f = 1+r*r
    p,px,_ = a.cauchy(-s)
    w = r*r/(3*f)
    fixed = -1.5/np.sqrt(r)*(px+(.5*f+K/3)*p/r)
    prepared = f*K*(K-3)*p/(3*r**3.5)
    for init,z,j in [('fixed',fixed,3),('prepared',prepared,5)]:
        A = -1.5*f*(1+w)*z/(r**3.5*(6 if j==3 else 120))
        assert A<0
        v = tr.vcore[-1]
        err = []
        for h in [1.e-6,1.e-7,1.e-8,1.e-9]:
            gain = kernel(a,s+h,v,s,init,n=14)[0]/((s+h-s)**j*A)
            err.append(abs(gain-1))
        print(init,'initial coefficient',z,'power',j,'expected',A,'relative errors',err)
        assert min(np.array(err[:-1])/err[1:])>9 and err[-1]<1.e-5


def compare(a,tr):
    for init in ['prepared','fixed']:
        target = tr.r.Ui[tr.r.n//4::tr.r.n//4]
        def integrated(n):
            return np.array([column(a,u,tr.vcore[-1],init,'middle',n) for u in target])
        def propagated(n):
            return trace(a,tr,n,init)[tr.r.n//4::tr.r.n//4]
        y = integrated(24)
        check = norm(y-integrated(18))/norm(y)
        low,high = propagated(400),propagated(800)
        error = norm(y-high)/norm(y)
        extrap = norm(y-(4*high-low)/3)/norm(y)
        print(init,'four points',y,'quadrature change',check,'wave error',error,'extrapolated',extrap)
        assert check<1.e-7 and error<1.e-4 and extrap<1.e-7
        rev = trace(a,tr,200,init,s0=1.,s1=0.)
        fwd = trace(a,tr,200,init)
        mid = trace(a,tr,200,init,s1=1/3)+trace(a,tr,200,init,s0=1/3)
        assert norm(rev+fwd)<1.e-10*norm(fwd)
        assert norm(mid-fwd)<1.e-10*norm(fwd)
        assert norm(trace(a,tr,60,init,s0=.5,s1=.5))==0


if __name__=='__main__':
    launch = Launch(.16)
    with experiment(n=160) as (_,tr):
        powers(launch,tr)
        compare(launch,tr)
