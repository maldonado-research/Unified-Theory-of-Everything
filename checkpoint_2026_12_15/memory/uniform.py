"""Uniform pulse solved with explicit oscillator rotations, UNIFORM.md."""
import json
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

if not __debug__:
    raise RuntimeError("Enable assertions")

HERE = Path(__file__).resolve().parent
START = HERE.parents[1]/"checkpoint_2026_12_12/autonomous/AUTONOMOUS.json"
CENTER = json.loads(START.read_text())["guarded"][0]
assert CENTER['name']=='center'
MU = CENTER["mu"]
WIDTH, TOP, SHOULDER, HEIGHT = .00004, .0012, .00003, .01272
BARRIER = np.sqrt(2*HEIGHT/.0025)
GATE, RISE = 2.4e-6, 2e-7
DIM = 16384
FREQ = 2*np.pi*(np.arange(DIM)+.5)/6
WT = 40000/(6*(FREQ**2+10000))
EPS = 1.e-22


def coefficients(p,d,branch):
    """Choose one polynomial piece while taking the complex-step tangent."""
    if branch<5:
        z = p/TOP
        V = HEIGHT*z*z*(3-2*z)
        slope = 6*HEIGHT/TOP*z*(1-z)
        g = 1.
    elif branch==5:
        z = (p-TOP)/SHOULDER
        r = BARRIER-SHOULDER*z**3*(1-z/2)
        V = .00125*r*r
        slope = -.0025*r*z*z*(3-2*z)
        g = np.sqrt(1+7*z)
    else:
        r = BARRIER-(p-TOP-SHOULDER/2)
        V, slope, g = .00125*r*r, -.0025*r, np.sqrt(8.)
    transfer = 0.
    if 1<=branch<=3:
        y = (d-GATE)/RISE if branch==1 else 1.
        z = p/WIDTH
        transfer = 50*y*y*(3-2*y)*(1-z)**2*(1+2*z)
        if branch==3:
            v = (z-.04)/.96
            transfer += 30*.161/(WIDTH*.96)*v*v*(1-v)**2
    return V,slope,g,transfer


def simulate(multiplier=1., refine=1, drude=False):
    """For a complex marker, encode the derivative on the imaginary axis.
    The rotations themselves are complex so require two independent rows.
    """
    freq,wt = (np.array([100j]),np.array([100.])) if drude else (FREQ,WT)
    m = len(freq)
    tangent = np.iscomplexobj(multiplier)
    a_ref = 4.7*multiplier**(1/3)
    c0 = CENTER['a']/a_ref
    r0 = c0**4*CENTER['rho']
    eta = 0.
    y = np.array([0.,c0,CENTER['H'],0.,0.,c0*c0*CENTER['x'],c0**4*CENTER['D'],0.])
    x = np.zeros((2 if tangent else 1,m),complex)
    z = 0.
    errors = np.zeros(4)
    samples = []

    def rates(state,Z,audit=False):
        t,c,H,phi,P,X,d,E = state
        a = c*a_ref
        v = P/c**2
        u = v/c
        V,slope,g,B = coefficients(phi,d,branch)
        R = (.5*X*X+d+r0+E)/c**4
        e = V+.5*u*u+R
        acceleration = 1/a**2-2*MU/a**4-(1+e)*(3*u*u+4*R)
        if audit:
            constraint = H*H+1/a**2-MU/a**4-e*(2+e)
            return constraint, np.array([t,phi,acceleration,e,R/3+.5*u*u-V,np.log(R),a,E,u])
        f = g*v
        return np.array([c,c*c*H,c*acceleration,v,B*X-g*Z-c**4*slope,
                         -.01*c*X-B*v,.01*c*X*X,f*Z]),f

    def weights(h):
        third = np.exp(1j*h*freq/3)
        two = third*third
        full = third*two
        proj = wt*np.array([third,two,full])
        return third,two,full,proj,proj.real.sum(axis=1),wt.sum()

    def combined(r):
        return r[0].real+1j*EPS*r[1].real if tangent else r[0].real

    def stage(h,block):
        # RK 3/8 in the interaction picture. The source at an earlier
        # stage contributes via the kernel at the intervening lag.
        _,_,_,projection,(m1,m2,m3),m0 = block
        z1,z2,z3 = combined(x@projection.T)
        k1,f1 = rates(y,z)
        k2,f2 = rates(y+h/3*k1, z1+h/3*m1*f1)
        k3,f3 = rates(y+h*(k2-k1/3), z2+h*(m1*f2-m2*f1/3))
        k4,f4 = rates(y+h*(k1-k2+k3), z3+h*(m3*f1-m2*f2+m1*f3))
        inc = h/8*f1, 3*h/8*f2, 3*h/8*f3, h/8*f4
        state = y+h/8*(k1+3*(k2+k3)+k4)
        return state,z3+m3*inc[0]+m2*inc[1]+m1*inc[2]+m0*inc[3],inc

    # Segments end at trigger, pilot saturation, main start, end of
    # transfer, crest, shoulder and first upward crossing of H=0.
    for branch,(idx,goal,h) in enumerate([
            (6,GATE,.0002),(6,GATE+RISE,.000004),(3,.04*WIDTH,.000002),
            (3,WIDTH,2.e-7),(3,TOP,.00002),(3,TOP+SHOULDER,.000008),(2,0.,.00012)]):
        h /= refine
        w = weights(h)
        assert y[idx].real < goal
        while True:
            state,signal,inc = stage(h,w)
            hit = state[idx].real>=goal
            if hit:
                def residual(s):
                    return stage(s,weights(s))[0][idx].real-goal
                h = brentq(residual,0,h,xtol=1.e-18)
                w = weights(h)
                state,signal,inc = stage(h,w)
            third,two,full = w[:3]
            a,b,c,d = inc
            x *= full
            x[0] += a.real*full+b.real*two+c.real*third+d.real
            if tangent:
                x[1] += ((a.imag/EPS)*full+(b.imag/EPS)*two
                         +(c.imag/EPS)*third+d.imag/EPS)
            y,z = state,signal
            eta += h
            assert eta<4.
            if hit:
                break
        defect = rates(y,z,True)[0]
        if drude:
            delta = 0.
        else:
            work = (wt@abs(x[0])**2)/2
            if tangent:
                work += 1j*EPS*(wt@(x[0].conj()*x[1]).real)
            delta = y[7]-work
        errors = np.maximum(errors,np.abs([defect.real,delta.real,defect.imag/EPS,delta.imag/EPS]))
        rebuilt = combined(x@wt.astype(complex))
        assert abs((rebuilt-z).real)<1.e-11 and abs((rebuilt-z).imag/EPS)<1.e-10
        deriv,f = rates(y,z)
        assert deriv[idx].real>0
        # Endpoints use the event surface, not the fixed-clock derivatives.
        if branch in (3,6):
            shift = -(y[idx]-goal)/deriv[idx]
            projected = y+shift*deriv
            dz = (wt*(1j*freq*x[0]+f.real)).sum().real
            sample = rates(projected,z,True)[1]
            samples.append(np.append(sample,[z+shift*dz,eta+shift]))
        if branch==0:
            t0 = -50*np.log1p(-2*(GATE-c0**4*CENTER['D'])/(c0**4*CENTER['x']**2))
            assert abs(y[0].real-t0.real)<1.e-12
        if branch==1:
            assert y[3].real<.04*WIDTH
    assert abs(y[2].real)<1.e-12
    arr = np.asarray(samples)
    return arr.real,arr.imag/EPS,errors


if __name__=='__main__':
    np.set_printoptions(precision=15)
    background = []
    tangent = []
    for n in (1,2,4):
        y,d,err = simulate(1+1j*EPS,n)
        print(n,y,d,err,flush=True)
        assert err.max() < {1:5.e-10,2:2.e-11,4:2.e-12}[n]
        background.append(y)
        tangent.append(d)
    y0,d0,e0 = simulate(1+1j*EPS,1,True)
    print("Drude",y0,d0,e0,flush=True)
    h = .0001
    fd = (simulate(1+h)[0]-simulate(1-h)[0])/(2*h)
    print("paired",fd,flush=True)
    close = np.testing.assert_allclose
    close(background[1],background[2],rtol=1.e-6)
    close(tangent[1],tangent[2],rtol=1.e-4,atol=1.e-16)
    close(fd,tangent[0],rtol=1.e-3,atol=1.e-16)
    close(fd[0,[7,9]],tangent[0][0,[7,9]],rtol=2.e-5)
    close(y[1,[0,2]],[3.19634332,.00380862372],rtol=2.e-7)
    close(d[1,[0,2]],[.10690159,.00005070265],rtol=2.e-6)
    assert e0.max()<1.e-10
    drift = y[0,[7,9]]/y0[0,[7,9]]-1
    response = d[0,[7,9]]/d0[0,[7,9]]-1
    print("Fractional changes at transfer exit, E and Z",drift,response)
    close(drift,[-.00010211,.000040647],rtol=1.e-4)
    close(response,[-.0425472,-.0291554],rtol=1.e-4)
