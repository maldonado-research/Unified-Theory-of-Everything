"""Linear exterior front coefficients for the two compact Einstein–Vlasov spheres."""
import csv
from math import prod, factorial, sqrt
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

phase=Path(__file__).resolve().parents[2]/'checkpoint_2026_12_30'/'phase'
sys.path.insert(0,str(phase))
from sphere import solve, pressure, a

columns='x r core_fraction base1 base2 change1 change2 far1 far2 ratio_change'.split()


def factor(j):
    return prod(range(1,2*j,2))/(2**(j-1)*factorial(j))


def moment(j,x,y,profile,rule,change):
    """M_(j+2,2) of baseline or actual change, including alpha = 1/8."""
    nodes,weights=rule
    upper=a if change else 2.
    t=x+(upper-x)*(1+nodes)/2
    if change:
        s=profile(t)[0]
        projected=2*(6*y*y-6*y*s+s*s)*(a-t)**8/(88*t**4)
    else:
        projected=2*pressure(t)
    kernel=((t-x)/t)**j*t**(-1.5)
    return factor(j)*sqrt(x)*(upper-x)/2*(weights@(kernel*projected))


def data(step=1/256,tol=5e-13,n=72):
    profile=solve(step,tol)
    Y,D=profile(2.)
    Ninf2=2/(1-2*Y*D)
    rule=leggauss(n)
    rows=[]
    for i in range(1,41):
        x=1+i/200
        y=profile(x)[0]
        r=sqrt(y)
        b,c,m,l=[moment(j,x,y,profile,rule,change) for change in (False,True) for j in (1,2)]
        # r_obs times the frame electric curvature divided by the harmonic
        # evaluated as a coefficient in proper retarded time, p=2.
        far=-r*x/(8*Ninf2**2)
        ratio=(l*b-m*c)/(b*(b+m))
        rows.append([x,r,r/sqrt(profile(a)[0]),b,c,m,l,far*m,far*l,ratio])
    return np.array(rows)


if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(columns)
    for row in data():
        w.writerow([format(x,'.16g') for x in row])
