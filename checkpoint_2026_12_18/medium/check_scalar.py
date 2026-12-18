"""Scalar gravitational forcing of a dilute stack of fluid layers."""
from functools import lru_cache
from pathlib import Path
import sys
import sympy as s
import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.interpolate import CubicSpline

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'budget'))
from pulse import Launch, K, potential


def zero(v):
    assert s.cancel(s.expand(v))==0, s.factor(v)


def conservation():
    # Direct covariant divergence in zonal coordinates. The last two axes
    # are normal coordinates on the unit two-sphere at the evaluation point.
    T,r,x,y,z,k = s.symbols('T r x y z k')
    coords = T,r,x,y,z
    Y = s.Function('Y')(x)
    Yx = Y.diff(x)
    F,N,rho,p = [s.Function(name)(r) for name in 'F N rho p'.split()]
    A,B,C,H,d,c,q,u,h = [s.Function(name)(T,r) for name in 'A B C H d c q u h'.split()]
    D = range(5)
    gam = s.diag(1,s.sin(x)**2,s.sin(x)**2)
    g = s.diag(-N**2,1/F,r**2*gam)
    gi = g.inv()
    dg = Y*s.diag(s.Matrix([[-2*N**2*A,B],[B,2*C/F]]),2*H*r**2*gam)
    dgi = -gi*dg*gi
    stress = s.diag(-rho,0,p,p,p)
    ds = Y*s.diag(-d,0,c,c,c)
    R = F*(rho*B-N**2*q)
    ds[0,1],ds[1,0] = q*Y,R*Y
    ds[0,2],ds[2,0] = u*Yx,-N**2*u*Yx/r**2
    ds[1,2],ds[2,1] = h*Yx,h*Yx/(F*r**2)
    cov = dg*stress+g*ds
    for a in D:
        for b in D:
            zero(cov[a,b]-cov[b,a])

    @lru_cache(None)
    def gamma(a,b,c,order):
        pairs = [(gi,g)] if order==0 else [(gi,dg),(dgi,g)]
        return sum(M[a,l]*(G[c,l].diff(coords[b])+G[b,l].diff(coords[c])-
                           G[b,c].diff(coords[l]))/2
                   for M,G in pairs for l in D if M[a,l]!=0)

    def ward(i):
        total = sum(ds[a,i].diff(coords[a]) for a in D)
        for a in D:
            for b in D:
                for j,v in [(0,ds),(1,stress)]:
                    if v[b,i]!=0:
                        total += gamma(a,a,b,j)*v[b,i]
                    if v[a,b]!=0:
                        total -= gamma(b,a,i,j)*v[a,b]
        return total.subs(Y.diff(x,2),-k*Y-2*s.cos(x)/s.sin(x)*Yx)

    nr = N.diff(r)/N
    lam = F.diff(r)/(2*F)
    L = nr-lam+3/r
    energy = -d.diff(T)+R.diff(r)+L*R+k*N**2*u/r**2-rho*C.diff(T)-3*(rho+p)*H.diff(T)
    radial = q.diff(T)+nr*d-3*c/r-k*h/(F*r**2)+rho*A.diff(r)-3*p*H.diff(r)
    angular = u.diff(T)+h.diff(r)+L*h+c+(rho+p)*A+p*C
    for i,expected in enumerate((Y*energy,Y*radial,Yx*angular,0,0)):
        zero(ward(i)-expected)

    # Spatial constraints on a static slice with zero material momentum.
    # Divergence of a spatial mixed tensor minus the gradient of its trace.
    spatial = range(1,5)
    def momentum(a,b,tau):
        M = Y*s.diag(0,a,b,b,b)
        M[1,2],M[2,1] = tau*Yx,tau*Yx/(F*r**2)
        result = []
        for i in spatial:
            eq = sum(M[j,i].diff(coords[j]) for j in spatial)-M.trace().diff(coords[i])
            for j in spatial:
                for l in spatial:
                    if M[l,i]!=0:
                        eq += gamma(j,j,l,0)*M[l,i]
                    if M[j,l]!=0:
                        eq -= gamma(l,j,i,0)*M[j,l]
            result.append(s.simplify(eq.subs(Y.diff(x,2),-k*Y-2*s.cos(x)/s.sin(x)*Yx)))
        return result
    v = momentum(A,C,B)
    zero(v[0]-Y*(-3*C.diff(r)+3*(A-C)/r-k*B/(F*r*r)))
    zero(v[1]-Yx*(B.diff(r)+(3/r-lam)*B-A-2*C))
    assert v[2:]==[0,0]
    v = momentum(2*C,2*H,0)
    V = -6*H.diff(r)+6*(C-H)/r
    zero(v[0]-Y*V)
    zero(v[1]+Yx*(2*C+4*H))
    # Direct trace of linear Ricci from the spatial Christoffel symbols.
    dRic = 0
    for i in spatial:
        for j in spatial:
            dRic += gi[i,i]*(gamma(j,i,i,1).diff(coords[j])-gamma(j,i,j,1).diff(coords[i]))
            for l in spatial:
                for j1,j2 in [(1,0),(0,1)]:
                    dRic += gi[i,i]*(gamma(j,j,l,j1)*gamma(l,i,i,j2)
                                      -gamma(j,i,l,j1)*gamma(l,i,j,j2))
    # This contraction varies Ricci only. Intrinsic two-sphere curvature
    # cancels from the varied connection, but enters the index-raising term.
    expected = F*V.diff(r)+(3*F/r+F.diff(r)/2)*V+k*(2*C+4*H)/r**2
    zero(dRic.subs(Y.diff(x,2),-k*Y-2*s.cos(x)/s.sin(x)*Yx)-Y*expected)
    zero(expected.diff(H.diff(r,2))+6*F)
    print('Hamiltonian derivative terms and both momentum constraints verified')

    X,E = [s.Function(name)(T,r) for name in ('X','E')]
    sigma = s.Function('sigma')(r)
    Z = -3*H-3*X/r+k*E
    Zr = -C-X.diff(r)+lam*X
    w = r*nr/3
    sub = {d:rho*Zr+(rho+p)*Z-X*rho.diff(r), c:p*Zr+sigma*(rho+p)*Z-X*p.diff(r),
           q:rho*(X.diff(T)/F+B)/N**2,u:(rho+p)*r*r*E.diff(T)/N**2,h:p*X}
    def sheet(value):
        return value.xreplace(sub).subs(p,w*rho).doit()
    zero(sheet(energy))
    Dr = nr.diff(r)+nr/r-k*w/(F*r**2)
    zero(sheet(radial)-rho*((X.diff(T,2)+F*B.diff(T))/(F*N**2)+Dr*X
         +(1+w)*(nr-3*sigma/r)*Z + A.diff(r)-3*w*H.diff(r)))
    zero(sheet(angular)-rho*(1+w)*(r*r*E.diff(T,2)/N**2+A+nr*X+sigma*Z))
    zero(sheet((c-p*d/rho+X*(p.diff(r)-p*rho.diff(r)/rho))/rho)-
         (sigma-w)*(1+w)*Z)
    print('five Ward rows, symmetry and sheet equations verified')


def gravity():
    # Free AdS reconstruction from BULK_TEST.md, independent scalar jets.
    r,m,O,R,Q,T,L,sigma = s.symbols('r m O R Q T L sigma')
    f,k,J = 1+r*r,m+3,1/(2*r*m)
    w,v = r*r/(3*f),r/f
    def dr(expr):
        return s.diff(expr,r)+R*s.diff(expr,O)+Q*s.diff(expr,R)+L*s.diff(expr,T)
    def red(expr):
        return s.factor(expr.subs(Q,(T/f+(r+3/r)*R+(m/r**2-1)*O)/f))
    H = J*((m/(3*r**2)-1)*O+f*R/r)
    W = J*(T+f*f*Q)
    A = red(-(W/f+H)/2)
    C = red((W/f-H)/2)
    Bt = 2*J*(L-v*T)
    X = J*f*(-R+O/r)
    E = J*O/r**2
    Z = red(k*E-3*X/r-3*H)
    zero(Z)
    zero(red(-C-dr(X)+v*X)-2*k*E/3)
    zero(A+C+H)
    Dr = dr(v)+v/r-k*w/(f*r*r)
    d11 = f*f*Dr
    d12 = f*f*(1+w)*(v-3*sigma/r)
    d21 = -3*d11/r+k*f*v/r**2
    d22 = -3*d12/r+k*f*sigma/r**2
    zero(d11-(6-k)/3)
    zero(d21-2*m/r)
    zero(d11*d22-d21*d12-k*(sigma*f*(12*f-m)-r*r*(4*r*r+3))/(3*r*r))
    # In displacement coordinates the kinetic metric symmetrizes the matrix.
    zero(k*d12/f-k*(1+w)*r*r*f/r**2*(v-3*sigma/r))
    fr = red(-f*Bt-f*f*(dr(A)-3*w*dr(H)+Dr*X)-J*f*(-L+T/r))
    fa = red(-f/r**2*(A+v*X)-J*T/r**2)
    zero(fr-2*k*f*J/(3*r**2)*(f*R-r*O))
    zero(fa-2*f/r**2*H)
    zero(k*fa-3*fr/r-f*k*O/(3*r**5))
    print('metric cancellation, symmetry, determinant and regular forcing verified')


def constitutive():
    # Compare two versions of the label law in ELASTIC.md at identical strain.
    rho,p,G,b,n,c1,c2 = s.symbols('rho p G b n c1 c2',positive=True)
    def energy(c):
        return rho*(b+1)/2+3*G*(n**s.Rational(2,3)-1)/2+(
              rho+p-G)*(n**(1+c)-1)/(1+c)
    diff = energy(c2)-energy(c1)
    eq = {b:1,n:1}
    for term in (diff,2*b*diff.diff(b)-diff):
        for v in (term,term.diff(b),term.diff(n)):
            zero(v.subs(eq))
    dp = n*diff.diff(n)-diff
    zero(dp.subs(eq))
    zero(dp.diff(b).subs(eq))
    zero(dp.diff(n).subs(eq)-(c2-c1)*(rho+p-G))
    # Sheet law: radial number multiplier a and angular number n.
    a,c = s.symbols('a c', positive=True)
    W = a*(rho+(rho+p)*(n**(1+c)-1)/(1+c))
    zero(a*W.diff(a)-W)
    pp = n*W.diff(n)-W
    zero(pp.subs({a:1,n:1})-p)
    zero((pp.diff(n)-c*W.diff(n)).subs(n,1))
    print('pressure derivatives, radial degeneracy and angular response difference verified')


def independent(a,n):
    # Separate leapfrog on a shrinking diamond. The first derivative at
    # its top is centered using one guard point on each side.
    mid = (a.front+a.last)/2
    h = (a.front-a.last)/(2*n)
    x = mid+h*np.arange(-n-1,n+2)
    V = potential(x)[0]
    y,xder,_ = a.cauchy(x)
    def advance(field,i):
        return field[2:]+field[:-2]-h*h*V[i:-i]*field[1:-1]
    def point(field):
        j = len(field)//2
        return [field[j],(field[j+1]-field[j-1])/(2*h)]
    z = .5*advance(y,1)-h*xder[1:-1]
    history = [point(y),point(z)]
    for i in range(2,n+1):
        z,y = advance(z,i)-y[2:-2],z
        history.append(point(z))
    return np.array(history).T


def vacuum(a,n):
    # Forward vacuum transport in the characteristic diamond at the band middle.
    x0 = (a.front+a.last)/2
    span = (a.front-a.last)/2
    step = span/n
    x = x0+np.arange(-n,n+1)*step
    p = a.cauchy(x)[:2]
    C = np.zeros_like(p)
    V,Vx = potential(x)[:2]
    b = step/2
    history = []
    for i in range(n+1):
        history.append(p[:,n-i])
        if i==n:
            break
        left = (p+b*C)[:,:-2]
        right = (C-b*V*p)[:,2:]
        right[1] -= b*(Vx*p[0])[2:]
        V,Vx = V[1:-1],Vx[1:-1]
        new = (left+b*right)/(1+b*b*V)
        right[1] -= b*Vx*new[0]
        new[1] = (left[1]+b*right[1])/(1+b*b*V)
        p,C = new,right-b*V*new
    return np.tan(x0),np.linspace(0.,span,n+1),np.array(history).T


def response(a,n,compare=False):
    r,t,(p,px) = vacuum(a,n)
    f,m = 1+r*r,K-3
    w = r*r/(3*f)
    O = m*r**1.5*p
    Ox = m*r**1.5*(px+1.5*f/r*p)
    forcing = np.stack([K*f/(3*r**3*m)*(Ox-r*O), f*K*O/(3*r**5)])
    assert 12*f<m and forcing[1,0]>0
    if compare:
        H0 = ((m/(3*r*r)-1)*O[0]+Ox[0]/r)/(2*r*m)
        delta = 2*(1+w-.25)*H0
        print('H0, elastic curvature difference',H0,delta)
        assert -2.26566<delta<-2.26564
        print('radius, duration, w, p(0), angular forcing(0)',r,t[-1],w,p[0],forcing[1,0])
    out = []
    for sigma in (0.,1/3,1.):
        d11 = (6-K)/3
        d12 = f*f*(1+w)*(r/f-3*sigma/r)
        d21 = 2*m/r
        d22 = -3*d12/r+K*f*sigma/r**2
        matrix = np.array([[d11,d12],[d21,d22]])
        val,P = np.linalg.eig(matrix)
        assert val.min()<0<val.max()
        base = np.linalg.solve(P,forcing)
        times = t[-1]-t
        kernel = np.array([(np.sin if lam>0 else np.sinh)(np.sqrt(abs(lam))*times)/
                           np.sqrt(abs(lam)) for lam in val])
        sol = P@simpson(kernel*base,x=t,axis=-1)
        if compare:
            source = CubicSpline(t,forcing.T)
            def rhs(u,y):
                return np.r_[y[2:],source(u)-matrix@y[:2]]
            trial = solve_ivp(rhs,(0,t[-1]),np.zeros(4),method='DOP853',
                              rtol=1.e-11,atol=1.e-23,max_step=t[-1]/100)
            assert trial.success and np.max(abs(trial.y[:2,-1]/sol-1))<5.e-8
        shift = (1+w)*(sigma-w)*sol[1]
        out.append([*sol,shift])
        if compare:
            print('sigma, lambda, growth, zeta, Z, ratio shift',sigma,val,
                  np.sqrt(-val.min()),*sol,shift)
    print('intervals',n,'Z',out[0][1])
    return np.array(out)


if __name__=='__main__':
    constitutive()
    conservation()
    gravity()
    pulse = Launch(.16)
    rows = np.array([response(pulse,n,n==640) for n in (160,320,640)])
    print('grid relative changes',np.max(abs(rows[:-1]/rows[-1]-1),axis=(1,2)))

    assert np.max(abs(rows[:-1]/rows[-1]-1))<2.e-7
    assert np.all((7.355e-9<rows[-1,:,1]) & (rows[-1,:,1]<7.357e-9))
    assert rows[-1,0,2]<0<rows[-1,1,2]<rows[-1,2,2]
    for n in (160,320,640):
        _,t,v = vacuum(pulse,n)
        err = np.max(abs(independent(pulse,n)-v),axis=1)/np.max(abs(v),axis=1)
        print('leapfrog comparison at',n,err)
        if n==640:
            assert err[0]<4.e-7 and err[1]<9.e-6
