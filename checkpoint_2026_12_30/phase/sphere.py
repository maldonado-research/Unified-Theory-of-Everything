"""Regular 4D sphere and fourth moments per unit augmented pressure perturbation."""
import csv
import sys
import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss

a=1.2
names='x y F rho P A B C tail'.split()


def pressure(x):
    return (2-x)**4/(11*x*x)


def density(x):
    return 3*pressure(x)+8*(2-x)**3/(11*x)


def solve(step=1/256, tol=5e-13):
    # Use x as coordinate. d=m/r³ has the regular limit ρ(1)/6.
    def evolution(x,z):
        y,d=z
        speed=(1-2*y*d)/(x*(d+pressure(x)/2))
        delta=(density(x)-6*d)*speed/(4*y) if y else -50/110
        return [speed,delta]
    sol=solve_ivp(evolution,(1.,2.),[0.,1/6],method="DOP853",
                  rtol=tol,atol=tol/100,max_step=step,dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.sol


def data(profile,n=64):
    nodes,weights=leggauss(n)
    rows=[]
    for i in range(41):
        x=1+i/200
        y,d=profile(x)
        t=x+(a-x)*(1+nodes)/2
        h=(a-t)**8/(11*t**4)
        w=weights*(a-x)/2*h*t**(-1.5)
        distance=profile(t)[0]-y
        l0,l1,l2=(w@distance**k for k in range(3))
        D=1.5*np.sqrt(x)
        A=D*l2
        B=2/3*D*(l2-2*y*l1)
        C=8/3*D*(l2-4*y*l1+y*y*l0)
        rows.append([x,y,1-2*y*d,density(x),pressure(x),A,B,C,l0])
    return np.array(rows)


if __name__=='__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(names)
    for row in data(solve()):
        writer.writerow([format(x,'.16g') for x in row])
