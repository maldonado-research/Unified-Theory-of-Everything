"""Linear Einstein–Vlasov evolution in an outgoing strip. No predicted I used in the solver."""
from contextlib import contextmanager
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix
from scipy.special import roots_jacobi, roots_legendre

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'checkpoint_2026_12_30'/'phase'))
from sphere import solve, density, pressure
from check_replay import center, conv

SCALE=1.e-9


@contextmanager
def compile_stream():
    compiler=shutil.which('g++') or shutil.which('clang++')
    if not compiler:
        raise RuntimeError('Install a C++17 compiler (g++ or clang++) for the coupled test')
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/'stream.so'
        subprocess.run([compiler,'-O3','-std=c++17','-fPIC','-shared',str(here/'stream.cpp'),
                        '-o',str(lib)],check=True)
        dll=ct.CDLL(str(lib))
        vec=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        dll.build_kernel.argtypes=([ct.c_int]*5+[ct.c_double]*3+[vec]*2+[ct.c_int]*3+
                                   [vec]*4+[ct.c_int,vec])
        dll.build_kernel.restype=ct.c_void_p
        dll.apply_kernel.argtypes=[ct.c_void_p,vec,vec]
        dll.apply_kernel.restype=None
        dll.release_kernel.argtypes=[ct.c_void_p]
        dll.release_kernel.restype=None
        yield dll


@lru_cache(None)
def coefficients():
    # g_l(q)=(a-q)^(11/2-l) polynomial(a-q), using the independent center expansion.
    with mp.workdps(66):
        y,_=center(64)
        a=mp.mpf(6)/5
        def value(z):
            return mp.polyval(y[::-1],a-z-1)/(a-z)
        series=mp.chebyfit(value,[0,a-1],24)[::-1]
        def norm(l,j):
            return 1/(11*mp.pi*mp.beta(mp.mpf('1.5'),l+1)*
                      mp.beta(l+mp.mpf('2.5'),j-l-mp.mpf('1.5')))
        coeff=np.zeros((3,47))
        for l,seq in enumerate([conv(series,series),[-2*t for t in series],[1]]):
            for i,v in enumerate(seq):
                coeff[l,i]=v*norm(l,i+8)*mp.mpf('1.25e8')
        return np.array([[float(norm(0,4))]]),coeff


@lru_cache(None)
def initial_sphere(x):
    y,d=solve()(x)
    return np.sqrt(y),x,d*y**1.5


def background(x,delay,dz):
    state=initial_sphere(x)
    def rhs(z,q):
        r,X,m=q
        F=1-2*m/r
        rp=np.sqrt(X*F)
        P=pressure(X) if X<2 else 0.
        rho=density(X) if X<2 else 0.
        return [rp,2*X*rp*(m/r**2+r*P/2)/F,rp*r*r*rho/2]
    def surface(z,q):
        return q[1]-2
    # Include the extension of each test orbit (the path is cut at the front).
    zlo=-np.ceil((5*delay+.001)/dz)*dz
    if -zlo >= .92*state[0]:
        raise ValueError("Orbit table would approach the center")
    past=solve_ivp(rhs,[0,zlo],state,method='DOP853',rtol=3e-13,atol=1e-15,
                   max_step=.008,dense_output=True)
    future=solve_ivp(rhs,[0,9],state,method='DOP853',rtol=3e-13,atol=1e-15,
                     max_step=.012,events=surface,dense_output=True)
    assert past.success and future.success
    edge=future.t_events[0][0]
    def fetch(z):
        z=np.asarray(z)
        a=z.ravel()
        q=np.empty((3,len(a)))
        for sol,mask in ((past,a<0),(future,a>=0)):
            if mask.any():
                q[:,mask]=sol.sol(a[mask])
        r,X,m=q
        F=1-2*m/r
        rp=np.sqrt(X*F)
        n=rp*(m/r**2+r*pressure(np.minimum(2,X))/2)/F
        return tuple(v.reshape(z.shape) for v in (r,X,rp,n))
    table=np.ascontiguousarray(np.array(fetch(np.arange(zlo,9,dz))).T)
    return fetch,edge,zlo,table


def times_for(D,edge,res):
    # Resolve launch first, then grow steps at most geometrically.
    times=list(np.linspace(0,4*D,4*res+1))
    h=D/res
    for stop in [edge,edge+.25+D,edge+1.25+D]:
        while times[-1]+1.5*h<stop:
            times.append(times[-1]+h)
            h=min(.64/res,h*(1+1.6/res))
        times.append(stop)
    t=np.array(times)
    assert (np.diff(t)>0).all() and t[-1]<8.99
    return t


def rule(n,alpha=0.,beta=0.):
    z,w=roots_jacobi(n,alpha,beta)
    return np.column_stack(((z+1)/2,w/2**(alpha+beta+1)))


def weights(grid,x,order):
    first=np.clip(np.searchsorted(grid,x,side='right')-order//2,0,len(grid)-order)
    index=first[...,None]+np.arange(order)
    pts=grid[index]
    w=np.ones_like(pts)
    for j in range(order):
        denom=pts-pts[...,j,None]
        denom[...,j]=1.
        term=(x[...,None]-pts[...,j,None])/denom
        term[...,j]=1.
        w*=term
    return index,w


def operators(times,depths,order):
    # Exact on each interpolation polynomial. R uses cumulative time integration.
    n=len(depths)
    z,w=rule(order//2).T
    h=np.diff(times)
    i,b=weights(times,times[:-1,None]+z*h[:,None],order)
    i=i[:,0]
    b=np.einsum('ijk,j,i->ik',b,w,h)
    def outward(q):
        row=q.reshape(-1,n)
        a=np.einsum('ijk,ij->ik',row[i],b)
        return np.vstack((np.zeros(n),np.cumsum(a,axis=0))).ravel()
    # S and Z use backward lags along speeds -1 and 0.
    t,d=[a.ravel() for a in np.meshgrid(times,depths,indexing='ij')]
    def integrate(speed):
        rows=np.arange(len(t))
        A=csr_matrix((len(t),len(t)))
        span=np.minimum(t,d/speed)
        for lag,wt in rule(order):
            i,u=weights(times,t-lag*span,order)
            j,v=weights(depths,d-speed*lag*span,order)
            cols=i[:,:,None]*n+j[:,None,:]
            val=u[:,:,None]*v[:,None,:]*(span*wt)[:,None,None]
            A+=csr_matrix((val.ravel(),(np.repeat(rows,order**2),cols.ravel())),shape=A.shape)
        return A.dot
    return t,d,outward,integrate(2),integrate(1)


def evolve(dll,x,D,res=8,ne=10,nm=10,nl=5,order=4,steps=3,dz=1/4096,terms=0):
    """Return exterior results with feedback, one material response and frozen currents."""
    if not (1.004 <= x <= 1.1 and 0 < D <= .02 and 1e-5 <= dz <= .001 and min(ne,nm,nl)>=2):
        raise ValueError("Parameters outside the tested table domain")
    if not (order in (4,6,8) and order<=res+1 and 1<=steps<=16 and res%2==0):
        raise ValueError("Unsupported stencil or path grid")
    fetch,edge,zlo,table=background(x,D,dz)
    times=times_for(D,edge,res)
    depths=np.linspace(0,D,res+1)
    t,d,outward,inward,vertical=operators(times,depths,order)
    r,X,rp,n=fetch(t-d)
    rate=rp/r
    def pulse(u):
        y,_,v,_=fetch(-u)
        return (v*u-1.5*y)*(u/D)**2
    f=np.maximum(d-t,0.)
    free=np.column_stack((pulse(d),pulse(np.maximum(d-2*t,0.)),
                          -2*fetch(-f)[0]**2*f*(f/D)**2))
    def metric(fields,U,L):
        R,S,Z=(fields[:,i] for i in range(3))
        A=-X*U/r
        B=X*Z/r**3
        return np.column_stack((outward(A-B+rate*S),inward(A+B-rate*R),
                                vertical(2*r**2*L+2*r*(R-S))))
    detectors=[np.argmin(abs(t-(edge+a+D))+abs(d-D)) for a in (.25,1.25)]
    assert all(d[i]==D and X[i]>2 for i in detectors)
    # Contraction is rapid in the outgoing strip. Test relative residuals on
    # the separately scaled fields, including the much smaller difference.
    def residual(a,b):
        return np.max(abs(a-b))/max(1.e-100,np.max(abs(a)))
    def iterate(initial, forcing):
        q=np.zeros_like(free)
        for k in range(60):
            new=metric(q+initial,*forcing(q))
            err=residual(new,q)
            q=new
            if err<3e-13:
                return q,k+1,err
        raise RuntimeError(('iteration failed',err))
    zero=np.zeros((len(t),2))
    no_response=lambda q:zero.T
    frozen,_,_=iterate(free,no_response)
    ptr=[]
    try:
        direct=[]
        for kind in range(2):
            fixed=np.zeros_like(zero)
            coeff=coefficients()[kind]
            K=dll.build_kernel(kind,len(times),res,order,steps,D,zlo,1/dz,times,table,
                ne,nm,nl,rule(ne,2.5 if kind else .5,.5),np.column_stack(roots_legendre(nm)),
                rule(nl),coeff,coeff.shape[1],fixed)
            ptr.append(K)
            direct.append(fixed)
        def action(i,q):
            assert q.shape==free.shape
            out=np.empty_like(zero)
            dll.apply_kernel(ptr[i],q,out)
            return out
        primary,np0,ep=iterate(free,lambda q:(direct[0]+action(0,q)).T)
        # First response to the common frozen metric. No return through the particles.
        once=(direct[1]+action(1,frozen)).T
        single,ns,es=iterate(0,lambda q:once)
        source=direct[1]+action(1,primary)
        def currents(q):
            return (source+action(0,q)+SCALE*action(1,q)).T
        contrast,nc,ec=iterate(0,currents)
        if terms:
            # Isolate orders without subtracting nearly equal partial sums.
            decomp=[]
            prev=frozen
            delta=np.zeros_like(free)
            for j in range(1,terms+1):
                u=action(0,prev)
                v=action(1,prev)+action(0,delta)+SCALE*action(1,delta)
                if j==1:
                    u+=direct[0]
                    v+=direct[1]
                prev,_,_=iterate(0,lambda q:u.T)
                delta,_,_=iterate(0,lambda q:v.T)
                decomp.append((prev,delta))
    finally:
        for K in ptr:
            dll.release_kernel(K)
    rstar=initial_sphere(x)[0]
    def measure(q,i):
        # Time-integrated tide in vacuum. Undo the launch factors, retaining delay dependence.
        R,S,Z=q[i]
        return -64*SCALE*(R+S+n[i]*Z/(2*r[i]))/(rstar*x*D**2)
    def constraint(q,i):
        # Z_z at fixed t is minus its depth derivative. Vacuum L_t is zero.
        idx=np.arange(i-order+1,i+1)
        c=np.arange(1-order,1,dtype=float)
        w=np.linalg.solve(c**np.arange(order)[:,None],(np.arange(order)==1).astype(float))
        grad=w@q[idx,2]*res/D
        target=2*r[i]*(q[i,0]+q[i,1])
        return (grad-target)/target
    result=[]
    for i in detectors:
        full=measure(contrast,i)
        first=measure(single,i)
        common=measure(free+primary,i)/SCALE
        uncoupled=measure(free+frozen,i)/SCALE
        result.append(dict(x=x,D=D,res=res,ne=ne,nm=nm,nl=nl,order=order,steps=steps,
                           dz=dz,nt=len(times),radius=r[i],time=t[i],full=full,first=first,
                           feedback=full-first,common=common,frozen=uncoupled,
                           constraint=constraint(contrast,i),common_constraint=constraint(free+primary,i),
                           iterations=max(nc,np0,ns),residual=max(ep,ec,es)))
        if terms:
            for j,(prev,delta) in enumerate(decomp,1):
                result[-1]['R'+str(j)]=prev[i,0]/D**j
                result[-1]['F'+str(j)]=measure(delta,i)/D**(j-1)
    return result


if __name__=='__main__':
    with compile_stream() as dll:
        for D in (.02,.01,.005):
            print(*evolve(dll,1.025,D),sep='\n',flush=True)
