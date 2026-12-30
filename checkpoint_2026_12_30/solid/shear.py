"""Two-port Laplace experiment. The two planes lie at the cloud edges."""
import numpy as np
from scipy.integrate import solve_ivp
import csv
import sys

width = .02
inner = 4.67
# First three entries are a reweighted cloud, last is the uniform comparison.
eigen = np.array([54.,34.,44.,42.])/315
fields = ['mass','s','length','R0','R1','R2','Ru','T0','T1','T2','Tu','Rfront','Tfront','deltaR','deltaT']


def metric(t,mass,beta):
    r = inner+width*t
    M = mass*t**3*(10+t*(-15+6*t))
    dM = mass*30*t**2*(1-t)**2/width
    F = 1+r*r-M/r**2
    u = (r*r+M/r**2)/F
    rho = 1.5*dM/r**3
    N2 = F*np.exp(-2*beta)
    dx = width/np.sqrt(N2*F)
    k2 = N2/F*(4*(1-3*M/r**2-M**2/r**6)+(1+2*r*r)*dM/r**3)
    a = N2*rho*u**2
    b = np.sqrt(N2*F)*(3.5-2*u)/r
    V = N2*(15/4+35/(4*r*r)+9*M/(4*r**4)+rho*(2*u/3-.5))
    return dx, -.5*width*dM/(r*r*F), k2, a, b, V


def data(mass,s,tol=4.e-13):
    """Integrate from the right plane. Z/s is the reduced spatial flux."""
    def backward(t,y):
        dx,db,k2,a,b,V=metric(t,mass,y[0])
        A=eigen*a
        wave,flux=y[2:6],y[6:10]
        mem=A/(s*s+k2-A)*(s*flux-b*wave)
        dw=s*flux+mem
        df=s*wave+((V-A)*wave+b*mem)/s
        return np.r_[db,dx,dx*dw,dx*df]

    def integrate(fun,state,bounds):
        sol=solve_ivp(fun,bounds,state,rtol=tol,atol=tol*1e-5,method='DOP853',max_step=1/64)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[:,-1]

    y=integrate(backward,[0.,0.,1.,1.,1.,1.,-1.,-1.,-1.,-1.],(1.,0.))
    length=-y[1]
    inc=(y[2:6]-y[6:])/2
    reflection=(y[2:6]+y[6:])/(2*inc)
    transmission=np.exp(s*length)/inc
    # Leading returns and first nonzero transmitted correction, channel 0 minus 1.
    def forward(t,y):
        dx,db,k2,a,b,V=metric(t,mass,y[0])
        weight=dx*a*(eigen[0]-eigen[1])
        # V is the common part. A is retained in the subleading expansion.
        return [db,dx,weight*np.exp(-2*s*y[1])/s,
                weight*(k2+b*b-V)/(2*s**3)]
    z=integrate(forward,[y[0],0.,0.,0.],(0.,1.))
    assert abs(length-z[1])<1e-11 and abs(z[0])<1e-10
    # Use traveling amplitudes for small differences. Remove the common part
    # of log(incident) analytically before integration, then use expm1.
    def ratio(t,y):
        dx,db,k2,a,b,V=metric(t,mass,y[0])
        A=eigen[:2]*a
        J=A/(s*s+k2-A)
        d0=V/(2*s)
        deviation=-J*(k2+b*b-A)/(2*s)
        d=d0+deviation
        R=y[1:3]
        Q=d+(b-s)*J
        return np.r_[db, dx*(d-(s+b)*J+2*(s+d)*R+Q*R*R),
                     dx*(-deviation-Q*R)]
    p=integrate(ratio,np.zeros(5),(1.,0.))
    deltaR=p[1]-p[2]
    deltaT=transmission[1]*np.expm1(p[4]-p[3])
    assert np.max(abs(reflection[:2]-p[1:3]))<2e-13
    assert abs(deltaT-(transmission[0]-transmission[1]))<2e-13
    return np.r_[mass,s,length,reflection,transmission,z[2:],deltaR,deltaT]


def table():
    return np.array([data(m,s) for m in [1.,4.,7.] for s in 2.**np.arange(3,14)])


if __name__=='__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(fields)
    for row in table():
        writer.writerow([format(x,'.16g') for x in row])
