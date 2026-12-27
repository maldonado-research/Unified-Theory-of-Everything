"""Recompute the three transmitted signals. Pass --fine to halve the wall step."""
from pathlib import Path
import sys
import numpy as np
from front import grid, mass, wall, CLOUD


def compute(fine=False):
    t=None
    ys=[]
    for ell in (20,48,96):
        t,q,e = wall(ell,28,88,320) if fine else wall(ell)
        ys.extend([q.T,e.T])
    return np.column_stack([t]+ys)


def assess(x,y):
    assert np.max(abs(x[:,0]-y[:,0]))<1.e-15
    z,_,_,w=grid(86)
    r=np.tan(CLOUD[0]+(CLOUD[1]-CLOUD[0])*z)
    f=1+r*r
    moments=mass(z)@(w*f*f*(1+r*r/(3*f))/r**7)
    weights=moments/moments.sum()
    A,B=[],[]
    for i in (4,10,16):
        p,q=x[:,i:i+3],y[:,i:i+3]
        A.append(p/max(abs(p).flat))
        B.append(q/max(abs(p).flat))
        for signal in (p,q):
            ratio=signal[-1]/signal[-1].sum()
            bias=abs(ratio-weights).sum()/2
            assert min(ratio)>0 and bias<7.e-7
            print('Final normalized weights',ratio,'cube bias',bias)
        for j in (i-3,i):
            rel=np.max(abs(x[:,j:j+3]-y[:,j:j+3]),axis=0)/np.max(abs(y[:,j:j+3]),axis=0)
            assert max(rel)<(1.e-11 if j==i-3 else 1.e-8)
    return np.vstack(A),np.vstack(B)


if __name__=='__main__':
    fine='--fine' in sys.argv
    if '--export' in sys.argv:
        fields=['time']+[f'{l}_{s}_{p}' for l in [20,48,96] for s in ('collar','wall')
                         for p in ('inner','middle','outer')]
        np.savetxt(sys.stdout,compute(),delimiter=',',header=','.join(fields),comments='',fmt='%.17g')
    else:
        ref=np.loadtxt(Path(__file__).with_name('signals.csv'),delimiter=',',skiprows=1)
        A,B=assess(ref,compute(fine)[::2 if fine else 1])
        if fine:
            alpha=np.array([.2,.8,.4])
            fit,_,rank,sv=np.linalg.lstsq(A,B@alpha,rcond=None)
            print('Singular values',sv,'unconstrained fit',fit)
            assert rank==3 and sv[0]/sv[-1]>1.e11
            assert min(fit)<-1 and max(fit)>2
