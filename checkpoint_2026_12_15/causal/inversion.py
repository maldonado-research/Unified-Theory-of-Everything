"""Gaussian matter evolution, with an alternative inverse for zero local expansion contrast."""
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid


sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'memory'))
from memory import (MU, R0, OFFSET, advance, couplings, donor, equations, potential,
                    radial, trajectory)

if not __debug__:
    raise RuntimeError('Enable checks')


def wall_law(ell, hide, coupling_law=couplings):
    k = ell*(ell+2)
    m = k-3
    assert m > 0

    def rate(y, phase, integral, read=False):
        # The direct input is the time integral of the arriving characteristic derivative.
        a,H,phi,u,X,d,Z,E,_ = y[:9]
        D,C,chi,s,de,mom,N,dz,dx,dd,dE,unused = y[9:]
        c = a/4.7
        V,Vp = donor.potential(phi)
        B,Bphi,Bd,g,gp,Vpp = coupling_law(phi,d,phase)
        F = (X*B-g*Z)/c**4
        R = (.5*X*X+d+R0+E)/c**4
        hm = 4*R/3
        h = hm+u*u
        beta = -1-R-V-u*u/2
        x = MU/a**2
        q = m+6*x
        wave = a**1.5*q
        G = 1.5-12*x/q
        K = k/a**2
        L = .5/(a*q)
        J = mom-u*chi
        v = mom/hm
        delta = de-3*H*J
        r = de-u*s-Vp*chi
        dp = u*s-Vp*chi+r/3
        dmom = -3*H*mom-r/3+F*chi
        source = 6*a**3*L*(3*h+(.5-G)*beta)*delta
        gain = k*m/(3*a**3*q*q)
        if hide:
            # Impose theta=0. Differentiate only the algebraic readout.
            C = 3*a*a/q*(3*beta*J+K*v/3)
            Jdot = -3*H*J-dp
            vdot = dmom/hm+(4*H+u*F/R)*v
            Cdot = ((2+12*x/q)*H*C
                    +3*a*a/q*(9*H*h*J+3*beta*Jdot+K*(vdot-2*H*v)/3))
            Y = -(Cdot+source)/gain
            integral = (Y/wave-D)/2
            theta = 0.
        else:
            Y = wave*(D+2*integral)
            Cdot = -gain*Y-source
            theta = q*C/(3*a*a)-3*beta*J-K*v/3
        z = beta*Y-6*a**3*delta
        bdot = theta+K*v/3
        if read:
            dr = (X*dx+dd-4*R0/3+dE)/c**4+hm*N
            psi_c = -(a**.5)*K*(Y/wave)/6 + 6*a**3*L*beta*delta + H*(C-J/h)
            return [integral,Y/wave,theta,delta,r-dr,C,chi,s,mom,N,psi_c]
        dF = 4*F*N/3+(B*dx+X*(Bphi*chi+Bd*dd)-g*dz-gp*chi*Z)/c**4
        ds = -3*H*s-(K+Vpp)*chi-3*u*bdot+dF
        de_t = -3*H*(de+dp)-3*h*bdot+K*J
        dD = (G*beta*Y-z)/wave
        # advance() uses slot 7 for the mode clock and the final slot for lapse.
        return np.array([0.]*9+[dD,Cdot,s,ds,de_t,dmom,-3*theta,0.,
                    -.01*dx-B*s-u*(Bphi*chi+Bd*dd),.02*X*dx,g*(Z*s+u*dz),0.])
    return rate


def trace(geom, ell, trace_input=None, marker=True):
    blocks, data, (U,V,cut,_), report = geom
    law = wall_law(ell, trace_input is None)
    state = equations(ell)[1][9:].copy()
    mem = np.zeros(max(1,report['n']),complex)
    out = []
    start = np.searchsorted(np.array([y[-1] for y in data]),report['joins'][0])
    assert cut[-1] < V[start]  # this whole triangle lies outside the dust
    state[8:10] = -2*data[start][4]/3, -4*data[start][5]/3
    if not marker:
        state.fill(0.)
    if trace_input is None:
        trace_input = np.zeros(len(data)-start)
    for j,y in enumerate(data[start:]):
        if j:
            state = advance(law,state,mem,blocks[start+j-1],*trace_input[j-1:j+1])
        out.append(law(np.r_[y[:9],state],0,trace_input[j],True))
    return np.asarray(out).T


def triangle(geom, ell, stride=1):
    """Integrals on s>=t in proper wall time, integrated with respect to U,V."""
    _, data, (U,V,cut,_), report = geom
    time = np.array([y[-1] for y in data])
    i = np.searchsorted(time,report['joins'][0])
    idx = np.unique(np.r_[np.arange(i,len(time),stride),len(time)-1])
    us, vs = U[idx],V[idx]
    R = radial()(OFFSET+(us[:,None]-vs[None,:])/2)
    ker = potential(R,ell*(ell+2)-3)/4
    ker[np.triu_indices(len(idx),1)] = 0.
    assert np.isfinite(ker).all()

    def propagate(arrive,y):
        # Inverse integral from the wall. Forward initial data use the same triangle.
        base = np.tril(y[None,:]+arrive[:,None]-arrive[None,:])
        field = base
        for _ in range(9):
            along = cumulative_trapezoid(ker*field,vs,axis=1,initial=0.)
            kernel = along.diagonal()[:,None]-along
            raw = cumulative_trapezoid(kernel,us,axis=0,initial=0.)
            nxt = base+np.tril(raw-raw.diagonal()[None,:])
            if np.max(abs(nxt-field)) < 5e-15*np.max(abs(field)):
                return nxt[:,0],nxt
            field = nxt
        raise ArithmeticError('null inversion failed')

    def forward(incident,y):
        base = np.tril(y[None,:]+incident[:,None]-incident[None,:])
        field = base
        for _ in range(9):
            along = cumulative_trapezoid(ker*field,vs,axis=1,initial=0.)
            raw = cumulative_trapezoid(along,us,axis=0,initial=0.)
            nxt = base-np.tril(raw-raw.diagonal()[None,:])
            if np.max(abs(nxt-field)) < 5e-15*np.max(abs(field)):
                return incident-cumulative_trapezoid(along.diagonal(),us,initial=0.),nxt
            field = nxt
        raise ArithmeticError('null propagation failed')
    return idx-i, time[i:], propagate, forward
