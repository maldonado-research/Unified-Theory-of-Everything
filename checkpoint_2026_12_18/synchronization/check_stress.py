"""Switch different representatives of the same vacuum solution at a fixed radius."""
from predict import Free, launch, np, rr
from scipy.special import beta, eval_gegenbauer
from scipy.interpolate import CubicSpline, make_interp_spline
import sympy as sy


def symbolic():
    r,k = sy.symbols('r k',positive=True)
    u,x,y,z,v,w,t = sy.symbols('U Ux Uxx Uxxx Ut Utx Utxx')
    f,N = 1+r*r,sy.sqrt(1+r*r)
    def dx(a):
        return f*a.diff(r)+sum(a.diff(b)*c for b,c in [(u,x),(x,y),(y,z),(v,w),(w,t)])
    def dt(a):
        return a.diff(u)*v+a.diff(x)*w
    def check(a):
        assert sy.factor(a)==0
    # O=2(r^3)(k-3) U. Transform the time-space components too.
    O = 2*r**3*(k-3)*u
    J = 1/(2*r*(k-3))
    xi = -J*(dx(O)-f*O/r)
    eta = J*O
    nr = -k*u/r
    na = -x/N-4*N*u/r+2*u/(N*r)
    check(dx(f*nr)/N+3*N*f*nr/r-k*f*na/r)
    for c in (0,1):
        time = -J*dt(O)+c*2*r*f*u
        D = 2*r*N*(v+c*(x+f*u/r))
        E = 2*c*f*u
        check((2*J*(dx(dt(O))-r*dt(O))+dt(xi)+dx(time)-2*r*time)/N-D)
        check((dt(eta)+time)/r-E)
        R = (3*N*D-k*E)/(r*f)
        M = -2*v/N-(dx(E)/N+D/r-N*E/r)/(2*f)
        B = (2*k*v+dx(D)/N+2*N*D/r-k*E/r)/f
        T = (2*v-E/r)/f
        check(dt(nr)-dx(N*R)/N-f*(3*R-3*B+k*T)/r+k*N*M/r)
        check(dt(na)-dx(N*M)/N-4*f*M/r-N*(B+(2-k)*T)/r)


def data(n):
    r = Free(20,.025,n)
    r.h = rr.WIDTH/(.01*r.init[4]**2)
    x = -r.Ui[::-1]
    p = launch(r,'local')[0][::-1]
    return (x[0]+x[-1])/2,make_interp_spline(x,p,k=5),r.m


def stresses(inputs, steps, shrink):
    # Same shrinking-domain evolution as ../emitter/check_clocks.py,
    # with the new Cauchy data and all three designs on one solution.
    x, field, m = inputs
    b = 2.4e-5/shrink
    h = b/steps
    grid = x+h*np.arange(-steps-3,steps+4)
    assert min(grid)>field.t[0] and max(grid)<field.t[-1]
    pot = (m+3.75)/np.sin(grid)**2-.25/np.cos(grid)**2
    dpot = -2*(m+3.75)*np.cos(grid)/np.sin(grid)**3-.5*np.sin(grid)/np.cos(grid)**3
    ddpot = ((m+3.75)*(6/np.sin(grid)**4-4/np.sin(grid)**2)
             -.25*(6/np.cos(grid)**4-4/np.cos(grid)**2))
    old = np.array([field(grid,i) for i in range(3)])
    yt = -np.array([field(grid,i) for i in range(1,4)])

    def advance(y, j):
        a,c,_ = y[:,1:-1]
        sl = slice(j+1,-j-1)
        source = pot[sl]*y[:,1:-1]
        source[1] += dpot[sl]*a
        source[2] += 2*dpot[sl]*c+ddpot[sl]*a
        return y[:,2:]+y[:,:-2]-h*h*source

    y = .5*advance(old,0)-h*yt[:,1:-1]
    jets = [old[:,steps+3],y[:,steps+2]]
    for j in range(1,steps+1):
        y,old = advance(y,j)-old[:,2:-2],y
        jets.append(y[:,steps+2-j])
    values = np.array(jets)
    rates = np.vstack([yt[:,steps+3],(values[:-2]-values[2:])/(2*h)])
    phi,px,pxx = values[:-1].T
    vt,vx = rates.T[:2]
    r = np.tan(x)
    f,k = 1+r*r,m+3
    N,J = np.sqrt(f),1/(2*r*m)
    a,ax = 1.5*f/r,1.5*f*(1-1/r**2)
    W = f*(r*r-m)/(2*r*r)
    g = m*r**1.5
    o,j,l = g*phi,g*(px+a*phi),g*(pxx+2*a*px+(a*a+ax)*phi)
    v,w = g*vt,g*(vx+a*vt)
    F = J*((m/(3*r*r)-1)*o+j/r)
    C = -F/2+J*(l-(a+r)*j+W*o)/f
    A,B = -3*F/f,-(C+2*F)/f
    s = np.linspace(1.,0.,steps+1)
    d = (s*(1-s))**8/(b*beta(9,9))
    dd = 8*(1-2*s)*(s*(1-s))**7/(b*b*beta(9,9))
    # Columns rr, II isotropic, angular Hessian, rI, nr and nI.
    out = [[A*dd-2*J*m*v*d/(f*r*r),B*dd+2*J*(w/r-v)*d/f**2,
            d*0,-J*(w-r*v)*d/(r*N**3),-J*k*(j-r*o)*d/(f*r*r),N*B*d/r]]
    scale = .5/r**1.5
    u,q = phi*scale,scale*(px-a*phi)
    xx = scale*(pxx-2*a*px+(a*a-ax)*phi)
    ut,tx = scale*vt,scale*(vx-a*vt)
    for c in (0,1):
        W = ut+c*(q+f*u/r)
        D = 2*r*N*W
        Dx = 2*N*((f+r*r)*W+r*(tx+c*(xx+f*q/r+f*(1-1/r**2)*u)))
        E,Ex = 2*c*f*u,2*c*f*(q+2*r*u)
        out.append([(3*N*D-k*E)*d/(r*f),
                    (k*u*dd+(2*k*ut+Dx/N+2*N*D/r-k*E/r)*d)/f,
                    (u*dd+(2*ut-E/r)*d)/f,
                    -u*dd/N+(-2*ut/N-(Ex/N+D/r-N*E/r)/(2*f))*d,
                    -k*u*d/r,(-q/N-4*N*u/r+2*u/(N*r))*d])
    return np.array(out),s,b


def test(inputs,steps,shrink):
    out,s,b = stresses(inputs,steps,shrink)
    # Time in units of b. Orientation at polar angle theta.
    th = np.linspace(0,np.pi/2,steps+1)
    z = np.cos(th)
    k = inputs[2]+3
    Y = eval_gegenbauer(20,1,z)/21
    grad = -np.sin(th)*2*eval_gegenbauer(19,2,z)/21
    hess = -z*2*eval_gegenbauer(19,2,z)/21
    tf = (-k*Y-2*hess)**2+2*hess**2-k*k*Y*Y/3
    assert min(tf)>-1.e-7
    rows = []
    for a in out:
        R,B,T,M,nr,na = CubicSpline(s[::-1],a[:,::-1],axis=1)(s,1)
        weights = np.stack([R*R+3*(B-k*T/3)**2+2*nr**2,T*T,2*(M*M+na*na)])
        rows.append(np.sqrt((weights.T @ np.stack([Y*Y,tf,grad**2])).max())/b)
    values = b**3*np.array(rows)
    print('steps',steps,'shrink',shrink,'scaled rates',*values,'squared ratios',*(values[0]/values[1:])**2,flush=True)
    return values


if __name__=='__main__':
    symbolic()
    results = []
    for n in (400,800,1600):
        inputs = data(n)
        results.append([test(inputs,n,sh) for sh in (1,8,64)])
    print('relative changes',np.array(results)[:-1]/results[-1]-1)
    assert np.max(abs(np.array(results)[:-1]/results[-1]-1))<.0002
    direct,first,second = results[-1][0]
    assert 97800<direct<97830 and 1.84<first<1.86 and .01117<second<.01119
