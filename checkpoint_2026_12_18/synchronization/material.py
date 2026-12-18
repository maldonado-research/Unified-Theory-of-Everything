"""Two material histories and an affine propagation correction.

Use activation constants and the gate at specified initial labels. No
measured contrast, targeted waveform or inverse boundary solve is used.
"""
from predict import rr, np, CubicSpline
from scipy.integrate import solve_ivp
from next_order import propagation


def local(r,z):
    a0,H0,phi0,u0,X0,d0,Z0,E0 = r.init[:8]
    J0 = 0.
    dx0,dd0 = r.init[17:19]
    def rhs(t,y,read=False):
        a,H,phi,u,X,d,Z,E,chi,s,dx,dd,dZ,J = y
        c = a/4.7
        V,Vp = rr.donor.potential(phi)
        B,Bp,Bd,_,_,Vpp = r.law(phi,d,0)
        F = (X*B-Z)/c**4
        R = (.5*X*X+d+rr.R0+E)/c**4
        beta = -1-R-V-u*u/2
        hm = 4*R/3
        du = F-Vp-3*H*u
        dJ = -4*H*J-2*u*s/3+4*Vp*chi/3
        if read:
            M = J+u*chi
            dM = dJ+du*chi+u*s
            B0 = 1/(3*a*a*hm)
            return [a,-3*beta*J,-B0*M,
                    -3*beta*dJ-9*H*(hm+u*u)*J,-B0*(dM+(2*H+u*F/R)*M)]
        dB = Bp*chi+Bd*dd
        ds = -3*H*s-Vpp*chi+4*F/3+(X*dB+B*dx-dZ)/c**4
        return [a*H,a**-2-2*rr.MU/a**4+beta*(3*u*u+4*R),u,du,-.01*X-B*u,
                .01*X**2,100*(u-Z/c),Z*u,s,ds,-.01*dx-B*s-u*dB,
                .02*X*dx,100*(s-(dZ+Z/3)/c),dJ]

    ext,dust,core,mu = propagation(r)
    t = r.h*z*(1-r.h*mu*z)
    init = [a0,H0,phi0,u0,X0,d0,Z0,E0,0.,0.,dx0,dd0,0.,J0]
    sol = solve_ivp(rhs,(0.,t[-1]),init,t_eval=t,method='DOP853',max_step=r.h/120,
                    rtol=5.e-13,atol=2.e-21)
    assert sol.success
    a,P,Q,dP,dQ = np.array([rhs(ti,y,True) for ti,y in zip(t,sol.y.T)]).T
    k = r.m+3
    x = rr.MU/a0**2
    eta = 12*x/(r.m+6*x)
    beta = -1-(.5*X0**2+d0+rr.R0+E0)/(a0/4.7)**4
    diag = ext+dust+core-(.5-eta)*beta+(2+eta)*H0
    p = (dP+k*dQ+diag*(P+k*Q))*(9*a**3.5)/(2*k*r.m)
    dp = CubicSpline(z,p,bc_type=((1,0.),'not-a-knot'))(z,1)
    return p,dp
