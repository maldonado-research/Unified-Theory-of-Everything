"""Recompute both laws and profile sets. Cross-test margins on each new grid."""
import numpy as np
from check_design import DESIGNS, table, normalized, certify
from tides import tides


if __name__=='__main__':
    M = table()
    A = normalized(M)
    C = np.asarray(M,dtype=float)
    for n,ns in [(20,56),(27,74)]:
        t,T=tides(n=n,ns=ns)
        assert np.max(abs(t-np.arange(81)/80))<2.e-16
        relative=np.max(abs(C-T.T),axis=0)/C[-1]
        print(n,ns,'scaled changes',relative)
        assert max(relative)<1.e-10
        B=(T/T[:,-1:]).T
        B[:,[3,4,5,7]]*=-1
        delta=np.max(abs(B-np.asarray(A,dtype=float)))
        assert delta<1.e-10
        for design in DESIGNS:
            W,g,p=certify(A,*design)
            v=np.asarray(W,dtype=float).ravel()
            dots=v@B
            margin=np.min(dots[:2*design[0]])
            assert abs(margin-float(g))<1.e-10
            if design[0]==3:
                assert dots[6]<0
            print(design[:2],margin*1.e6,'ppm on this grid')
