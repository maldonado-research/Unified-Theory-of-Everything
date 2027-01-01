"""Quadrupole contrast of the initial extrinsic-curvature experiment, p=3."""
import csv
import sys
from math import sqrt

import numpy as np
from signals import solve, leggauss, pressure, a


def values(step=1/256, tol=5e-13, n=72):
    profile=solve(step,tol)
    yq,dq=profile(2.)
    Ninf=sqrt(2/(1-2*yq*dq))
    z,w=leggauss(n)
    rows=[]
    for i in range(41):
        x=1+i/200
        y=profile(x)[0]
        # I = 2/x integral of A P. Alpha=1/8 included.
        base=(2-x)*2/x*(w@pressure(x+(2-x)*(z+1)/2))
        t=x+(a-x)*(z+1)/2
        s=profile(t)[0]
        change=(a-x)/x*(w@(2*(6*y*y-6*y*s+s*s)*(a-t)**8/(88*t**4)))
        far=-sqrt(y)*x*change/(32*Ninf**5)
        if i:
            rows.append((x,sqrt(y),sqrt(y/profile(a)[0]),base,change,change/base,far))
    return np.array(rows)


if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('x r core_fraction baseline_I change_I relative_change_I far_tide'.split())
    for row in values():
        w.writerow([format(x,'.16g') for x in row])
