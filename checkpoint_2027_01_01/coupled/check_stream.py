"""Compare both C++ memory channels to straight particle motion in polar coordinates."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import roots_legendre

from evolve import compile_stream, rule


D=.08
r0=1.2
times=np.array([0.,.011,.027,.043,.05,.13,.18,.32,.43])
depths=np.linspace(0.,D,5)
# Cover launch, crossing of the incoming edge and truncation at the outgoing front.
cases=[(1,2),(1,3),(2,3),(2,4),(3,4),(5,1),(6,2),(7,3),(7,4)]
coeffs=[np.array([[.781]]),np.array([[1.,.1,.03],[.45,-.67,1.35],[-.2,-.31,.01]])]


def residual(t,d):
    return (1+.75*t-2*t*d+.7*d**2, -.2+t**2-d*t**3, .75+d**3-3*t**2*d)


def distribution(kind,E,J):
    gap=(1.2 if kind else 2.)-E**2
    if not kind:
        return .781*E*gap**1.5
    return E*gap**3.5*(gap**2*(1+.1*gap+.03*gap**2)
           +J*gap*(.45-.67*gap+1.35*gap**2)
           +J**2*(-.2-.31*gap+.01*gap**2))


def independent(kind,t,d,n):
    # Integrate in p=pmax sin(u) rather than squared energy. All angles at the endpoint.
    r=r0+t-d
    nodes,weights=leggauss(n)
    mu=nodes[None,:,None]
    angle=np.pi*(1+nodes[:,None,None])/4
    pmax=np.sqrt(.2 if kind else 1.)
    p=pmax*np.sin(angle)
    E=np.sqrt(1+p*p)
    speed=p/E
    v=speed*mu
    J=r*r*p*p*(1-mu*mu)
    # Complex-step derivatives at fixed conserved quantities.
    eps=1.e-22
    fE=distribution(kind,E+1j*eps,J).imag/eps
    fJ=distribution(kind,E,J+1j*eps).imag/eps
    # Intersection of |x - velocity*s| = r0+t-s with the straight orbit.
    C=(r0+t)**2-r*r
    A=r0+t-r*v
    root=C/(A+np.sqrt(A**2-(1-speed**2)*C))
    end=np.minimum(t,root)
    if 2*t>d and t<d/(1+1/np.sqrt(2.)):
        # Incoming free front crosses the trajectory before the initial slice.
        B=r0-t+r*v
        H=r*r-(r0-t)**2
        split=H/(B+np.sqrt(B**2+(1-speed**2)*H))
        assert np.all((split>0)&(split<end))
        s=np.concatenate((split*(1+nodes)/2,split+(end-split)*(1+nodes)/2),axis=-1)
        ds=np.concatenate((split*weights/2,(end-split)*weights/2),axis=-1)
    else:
        s=end*(1+nodes)/2
        ds=end*weights/2
    tau=t-s
    rad=np.sqrt(r*r-2*r*v*s+(speed*s)**2)
    V=(r*v-speed**2*s)/rad
    depth=r0+tau-rad
    assert depth.min()>0
    # The cosine and sine divided by sqrt(J) follow from the dot and cross products.
    cosine=(r-v*s)/rad
    sine=s/(r*E*rad)
    volume=2*np.pi*p**2*pmax*np.cos(angle)*np.pi/4*weights[:,None,None]*weights[None,:,None]
    measure=volume*ds
    def integrate(R,S,Z):
        ht=rad*(S+R)/2
        hz=rad*(S-R)/2
        b=V*fE*Z/rad**4
        a=-(fE*ht/(E*rad**2)+2*fJ*(ht+V*hz))/rad**2
        B=b*cosine+J*a*sine
        Y=a*cosine-b*sine
        return [np.sum(measure*J**2*Y/(4*E)),np.sum(measure*v*J*B/2)]
    def edge(u):
        q=np.maximum(0.,u)
        return (q-1.5*(r0-q))*(q/D)**2
    free=integrate(edge(depth),edge(depth-2*tau),-2*rad**2*np.maximum(r0-rad,0.)**3/D**2)
    return np.array([free,integrate(*residual(tau,depth))])


def solve(dll,kind,steps):
    z=np.arange(-.5,.76,.005)
    table=np.column_stack((r0+z,np.ones_like(z),np.ones_like(z),np.zeros_like(z)))
    ne,nm,nl=16,20,12
    shape=(len(times),len(depths),2)
    launch=np.zeros(shape)
    coeff=coeffs[kind]
    memory=dll.build_kernel(kind,len(times),len(depths)-1,4,steps,D,z[0],200.,times,table,
             ne,nm,nl,rule(ne,2.5 if kind else .5,.5),np.column_stack(roots_legendre(nm)),
             rule(nl),coeff,coeff.shape[1],launch)
    try:
        fields=np.stack(residual(*np.meshgrid(times,depths,indexing='ij')),axis=-1)
        forced=np.empty_like(launch)
        dll.apply_kernel(memory,fields,forced)
    finally:
        dll.release_kernel(memory)
    assert np.all(launch[:,0]==0) and np.all(forced[0]==0)
    return np.array([[launch[i,j],forced[i,j]] for i,j in cases])


def run():
    with compile_stream() as dll:
        for kind in (0,1):
            def reference(n):
                return np.array([independent(kind,times[i],depths[j],n) for i,j in cases])
            fine=reference(32)
            coarse=reference(24)
            assert np.all(fine!=0)
            assert np.max(abs(coarse/fine-1))<5e-12
            errors=[]
            for k in (4,8,16):
                values=solve(dll,kind,k)
                diff=np.max(abs(values/fine-1),axis=0)
                errors.append(float(np.max(diff)))
            assert errors[-1]<5e-9
            assert all(11<a/b<21 for a,b in zip(errors,errors[1:]))
            print('Memory branch',kind,'maximum relative differences',*[format(q,'.3g') for q in errors])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run()
