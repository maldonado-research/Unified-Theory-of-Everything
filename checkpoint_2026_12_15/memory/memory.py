"""Conformal-time integration with explicit harmonic rotations. See SOLVER.md."""
from pathlib import Path
import json
import sys
from math import sqrt
from typing import NamedTuple

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import brentq
from scipy.linalg.blas import zaxpy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'return_wave'))
from coupled import (MU, START, RISE, W, PATH, OFFSET, bath, cumulative, dust,
                     equations, path, potential, radial, tortoise)
from transfer import couplings, donor, ROW

if not __debug__:
    raise RuntimeError('Enable assertions')
R0 = (ROW['a']/4.7)**4*ROW['rho']


def spectrum(n):
    if n == 0:
        return np.array([-100.+0j]),np.array([100.])
    omega = np.pi*(np.arange(n)*2+1)/6
    return 1j*omega, 40000/(6*(omega**2+10000))


class Panel(NamedTuple):
    step: float
    half: np.ndarray
    full: np.ndarray
    projections: np.ndarray
    K: np.ndarray
    Kp: np.ndarray
    modes: np.ndarray


def panel(h,z,w):
    half = np.exp(z*(h/2))
    full = half*half
    rot = np.array([np.ones_like(z),half,full])
    modes = np.concatenate([rot,rot*z])
    projections = modes*w
    k = projections.real.sum(axis=1)
    return Panel(h,half,full,projections,k[:3],k[3:],modes)


def background(y,Z,phase):
    a,H,phi,u,X,d,_,E,_,R,_,t = y
    c = a/4.7
    V,Vp = donor.potential(phi)
    B,_,_,g,_,_ = couplings(phi,d,phase)
    radiation = (.5*X*X+d+R0+E)/c**4
    beta = -(1+V+u*u/2+radiation)
    Tdot = -a*beta/(1+a*a-MU/a**2)
    bo,bi,speed = path(R)
    ds = (bo-speed)/(a*(-beta+H))
    return c*np.array([a*H, a**-2-2*MU/a**4+beta*(3*u*u+4*radiation),u,
                       (X*B-g*Z)/c**4-Vp-3*H*u,-.01*X-B*u,.01*X*X,0.,g*Z*u,
                       Tdot,-speed*ds,ds/(bi+speed),1.]), c*g*u


def bg_step(y,psi,phase,p):
    h,half,full,proj,K,Kp,_ = p
    z0,zm,ze,c0,cm,ce = (proj@psi).real
    k1,f1 = background(y,z0,phase)
    b = y+h/2*k1
    b[6] = zm+h/2*K[1]*f1
    k2,f2 = background(b,b[6],phase)
    c = y+h/2*k2
    c[6] = zm+h/2*K[0]*f2
    k3,f3 = background(c,c[6],phase)
    d = y+h*k3
    d[6] = ze+h*K[1]*f3
    k4,f4 = background(d,d[6],phase)
    a1,a2,a3 = h/6*f1,h/3*(f2+f3),h/6*f4
    end = y+h/6*(k1+2*k2+2*k3+k4)
    end[6] = ze+K[2]*a1+K[1]*a2+K[0]*a3
    clocks = (c0,cm+h/2*Kp[1]*f1,cm+h/2*Kp[0]*f2,ce+h*Kp[1]*f3)
    return end,(y,b,c,d),(f1,f2,f3,f4),clocks,(a1,a2,a3)


def trajectory(n,refine,group=18,early=False):
    z,w = spectrum(n)
    psi = np.zeros(len(z),complex)
    y = np.r_[equations(2)[1][:9],PATH['R_emission'],0.,0.]
    blocks, knots = [], [y]
    eta = 0.
    errors = np.zeros(3)
    joins = []
    release = None
    for i,(idx,goal,step,stride) in enumerate([
            (5,START,.00019,1),(5,START+RISE,.000009,3),
            (2,.04*W,.000004,2),(2,W,4.e-7,4),
            (2,bath.CREST,.000032,5),(2,bath.SHOULDER,.000012,3),
            (1,0.,.00016,group)]):
        phase = max(0,i-4)
        step /= refine
        p = panel(step,z,w)
        steps = []
        while True:
            end,stages,drive,clocks,inc = bg_step(y,psi,phase,p)
            hit = end[idx]>=goal
            if hit:
                def residual(h):
                    return bg_step(y,psi,phase,panel(h,z,w))[0][idx]-goal
                h = brentq(residual,0.,step,xtol=1.e-18)
                p = panel(h,z,w)
                end,stages,drive,clocks,inc = bg_step(y,psi,phase,p)
            assert 0<p.step<=step
            steps.append((p,stages,drive,clocks))
            psi *= p.full
            zaxpy(p.full,psi,a=inc[0])
            zaxpy(p.half,psi,a=inc[1])
            psi += inc[2]
            y = end
            eta += p.step
            if hit or len(steps)==stride:
                blocks.append((phase,steps,sum(a.step for a,*_ in steps)))
                knots.append(y)
                steps = []
            assert eta < 4.2
            if hit:
                break
        a,H,phi,u,X,D,Z,E = y[:8]
        e = (.5*X**2+D+R0+E)/(a/4.7)**4+u*u/2+donor.potential(phi)[0]
        constraint = H**2+a**-2-MU/a**4-e*(2+e)
        energy = E-.5*w@(abs(psi)**2) if n else 0.
        errors = np.maximum(errors,abs(np.array([constraint,energy,Z-w@psi.real])))
        joins.append(float(y[-1]))
        if i==3:
            release = (len(blocks),float(Z),float(E),float((p.projections[3]@psi).real))
            if early:
                break
    a,H,T,R,vi = np.array(knots)[:,[0,1,8,9,10]].T
    U,V = T-tortoise(a,MU),T+tortoise(a,MU)
    cut = U+2*tortoise(R,MU)
    assert min(V[:-1]-cut[1:])>0
    assert all(min(np.diff(q))>0 for q in (U,V,vi,cut))
    out = dict(n=n,refine=refine,release=release,eta=eta,joins=joins,endpoint=y.tolist(),
               errors=errors.tolist(),rows=len(blocks),steps=sum(len(b) for _,b,_ in blocks))
    return blocks, knots, (U,V,cut,vi), out


class History:
    """Exact discrete trigonometric kernel at late RK nodes, blocked causal sum."""
    def __init__(self,mem,step,count):
        self.n = 0
        self.count = count
        self.step = step
        self.z,self.w = spectrum(len(mem))
        self.size = int(round(24/step))
        assert abs(self.size*step-24)<1.e-13
        assert 4*len(mem)<self.size and 2*count+1<self.size
        self.pos = slice(1,2*len(mem),2)
        length = 2*count+1
        def project(coef):
            x = np.zeros(self.size,complex)
            x[self.pos] = self.w*coef
            return np.fft.ifft(x,norm='forward').real[:length].copy()
        self.free = project(mem)
        self.initial = self.free.copy()
        self.kernel = np.array([project(1.),project(self.z)])
        self.impulse = np.zeros_like(self.kernel)
        self.block = 128
        self.join = np.zeros((2,1+length//self.block))

    def sample(self):
        # Steps in this leaf affect the following steps by direct summation.
        k = 2*self.n
        a = k-k%self.block
        read = self.free[k:k+3].copy()
        if k>a:
            impulse = self.impulse[:,a:k+1].copy()
            impulse[:,0] -= self.join[:,a//self.block]
            for r in range(3):
                read[r] += np.sum(self.kernel[:,r:k-a+r+1]*impulse[:,::-1])
        return read

    def update(self,mem,coeff):
        from scipy.signal import fftconvolve
        k = 2*self.n
        self.impulse[:,k:k+3] += coeff.reshape(2,3)[:,::-1]
        self.n += 1
        stop = k+2
        if self.n==self.count:
            # Rotate back into frequency space for the shortened final step.
            sums = np.fft.fft(self.impulse,n=self.size,axis=1)[:,self.pos]
            mem += sums[0]+self.z*sums[1]
            mem *= np.exp(self.z*(self.n*self.step))
        elif stop%self.block==0:
            # Each completed left dyadic sibling supplies just its right half.
            width = stop & -stop
            start = stop-width
            end = min(stop+width,2*self.count)
            chunk = self.impulse[:,start:stop+1].copy()
            chunk[:,0] -= self.join[:,start//self.block]
            ker = self.kernel[:,:end-start+1]
            for row,kernel in zip(chunk,ker):
                conv = fftconvolve(row,kernel) if width>512 else np.convolve(row,kernel)
                self.free[stop+1:end+1] += conv[width+1:end-start+1]
            # This node was also the end of the preceding leaf. Overwrite
            # its old prefix once with the entire completed causal sum.
            self.free[stop] = self.initial[stop]+np.sum(
                self.kernel[:,:stop+1]*self.impulse[:,stop::-1])
            # The endpoint is shared. Its completed contribution has moved
            # into free but must also be retained for higher dyadic parents.
            self.join[:,stop//self.block] = self.impulse[:,stop]


def advance(wall,y,mem,block,qa,qb,history=None):
    """Integrating-factor tangent, with local conformal clock stored in slot 7."""
    phase,steps,total = block
    elapsed = 0.
    for p,bg,f,C in steps:
        h,half,full,proj,K,Kp,modes = p
        use_fft = history is not None and history.n < history.count
        if use_fft:
            assert h==history.step
            first,mid,end = history.sample()
        else:
            first,mid,end = (proj[:3]@mem).real
        q = qa+(qb-qa)*elapsed/total
        dq = (qb-qa)*h/total

        def rate(stage,v,z,source):
            b = bg[stage]
            c = b[0]/4.7
            vec = np.concatenate((b[:9],v))
            vec[16] = z+v[7]*C[stage]
            dy = wall(vec,phase,source)[9:]
            dy[7] = (dy[-1]+v[6]/3)/c
            g = bath.g(b[2])
            gp = 3.5/(donor.SHOULDER*g) if phase==1 else 0.
            return c*dy,c*(g*dy[2]+gp*b[3]*v[2]),-v[7]*f[stage]

        k1,r1,s1 = rate(0,y,first,q)
        z2 = mid+h/2*(K[1]*r1+Kp[1]*s1)
        k2,r2,s2 = rate(1,y+h/2*k1,z2,q+dq/2)
        z3 = mid+h/2*(K[0]*r2+Kp[0]*s2)
        k3,r3,s3 = rate(2,y+h/2*k2,z3,q+dq/2)
        z4 = end+h*(K[1]*r3+Kp[1]*s3)
        k4,r4,s4 = rate(3,y+h*k3,z4,q+dq)
        y = y+h/6*(k1+2*k2+2*k3+k4)
        coeff = h/6*np.array([r4,2*(r2+r3),r1,s4,2*(s2+s3),s1])
        if use_fft:
            history.update(mem,coeff)
        else:
            mem *= full
            for a,mode in zip(coeff,modes):
                zaxpy(mode,mem,a=a)
        elapsed += h
    return y


def result(obs,y):
    return dict(energy=obs[3],material=obs[9],proper_shift=obs[11]+y[-1],
                acceleration=obs[8],field=obs[10],pressure=obs[4]+obs[14]*obs[11])


def homogeneous(geom):
    blocks,knots,_,out = geom
    wall,y = equations(0)
    y = y[9:]
    mem = np.zeros(max(1,out['n']),complex)
    for block in blocks:
        y = advance(wall,y,mem,block,0.,0.)
    obs = wall(np.r_[knots[-1][:9],y],2,0.,True)
    return result(obs,y),obs[1:3].tolist()


def evolve(geom, ell, control=False, fast=True):
    """Second-order characteristic method of return_wave/coupled.py with a
    multirate wall. Only the endpoint predictor uses a lagged wall state.
    """
    blocks, data, (u,v,cut,vi), report = geom
    t = np.array([b[-1] for b in data])
    mem = np.zeros(max(1,report['n']),complex)
    m = ell*(ell+2)-3
    wall, init = equations(ell)
    if control:
        vi = cut
    dv, di = np.diff(v),np.diff(vi)
    radius = radial()
    po = np.zeros(len(t))
    pi = np.zeros(len(t))
    y, state = init[9:], np.zeros(5)
    err = np.zeros(4)
    peak = 0.
    qi = 0.
    sd = np.zeros(5)
    history = None
    for k, dt in enumerate(np.diff(t), 1):
        phase = blocks[k-1][0]
        end = data[k]
        a,H,R = end[0], end[1], end[9]
        bo,bi,speed = path(R)
        if control:
            bi = bo
        f = 1+a*a-MU/a**2
        norm = np.sqrt(f+a*a*H**2)
        du, dw = 1/(norm+a*H),1/(norm-a*H)
        ds = du*(bo-speed)
        root = np.sqrt(R)
        wave = a**1.5*(m+6*MU/a**2)
        ro = radius(OFFSET+(u[k]-v[:k+1])/2)
        if control:
            ri = radius(OFFSET+(u[k]-vi[:k+1])/2)
            vi4 = potential(ri, m)/4
        else:
            ri = np.tan(np.arctan(R)+(vi[:k+1]-vi[k])/2)
            vi4 = (1+ri**2)*((m+3.75)/ri**2-.25)/4
        vo4 = potential(ro,m)/4
        j = v.searchsorted(cut[k])
        assert j < k
        if j:
            lhs, rhs = cut[k]-v[j-1], v[j]-cut[k]
            ratio = lhs/dv[j-1]
        else:
            rhs = v[0]-cut[k]

        def sample(p):
            return p[j-1]*(1-ratio)+p[j]*ratio if j else 0.

        def integral(p):
            # Retain just the one extra column needed to interpolate the cut.
            i = max(0,j-1)
            c = cumulative(p[i:],dv[i:k])
            res = np.zeros_like(p)
            res[i:] = c-c[j-i]+(rhs/2)*(sample(p)+p[j])
            return res

        def evaluate(w,s,outer,inner):
            # The inward datum at the dust is already known. Its transmitted
            # derivative is independent of the interior datum on this row.
            Io = root*sample(outer)/(bo+speed)
            into = dust(m,R,s,Io,0.,control)[2]
            inner[k] = into*(bi+speed)/root
            phi = cumulative(inner,di[:k])
            phi += 2*s[1]/root-phi[-1]
            inward = -vi4*phi
            Ii = root*cumulative(inward,di[:k])[-1]/(bi-speed)
            rates, out, _ = dust(m,R,s,Io,Ii,control)
            # Eliminate the last trapezoid's dependence on P_o(wall).
            outer[k] = 0.
            field = 2*s[0]/root+integral(outer)
            q = out*(bo-speed)/root-integral(vo4*field)[-1]
            full = np.concatenate((end[:9],w))
            # The outgoing Y rate and observations do not use the force variation.
            base = wall(full,phase,0.)
            G = 1.5-12*(MU/a**2)/(m+6*MU/a**2)
            offset = (base[9]-G*H*w[0])/wave
            h = dv[k-1]
            outer[k] = (offset+du*q)/(dw+du*vo4[k]*h*h/4)
            field[-1] += h*outer[k]/2
            q -= vo4[k]*h*h*outer[k]/4
            flux = -du*vo4*field
            flux[:max(0,j-1)] = 0.
            return (q, ds*rates, flux, ds/(bi-speed)*inward,
                    (field[-1]-w[0]/wave,phi[0]))

        if k==1:
            do, din = np.zeros(1), np.zeros(1)
        pred = [np.r_[p[:k]+dt*dp,0.] for p,dp in ((po,do),(pi,din))]
        qe, se, oe, ie, _ = evaluate(y,state+dt*sd,*pred)
        po[:k] += dt/2*(do+oe[:k])
        pi[:k] += dt/2*(din+ie[:k])
        state += dt/2*(sd+se)
        if fast and phase==2 and history is None and report['n']:
            count = sum(len(b) for p,b,_ in blocks if p==2)-1
            history = History(mem,blocks[k-1][1][0][0].step,count)
        y = advance(wall,y,mem,blocks[k-1],qi,qe,history)
        if k==report['release'][0]:
            _,Z,E,Zeta = report['release']
            shift = -y[2]/end[3]
            dz = (blocks[k-1][1][-1][0].projections[0]@mem).real+Zeta*y[7]
            # Time shift uses the full derivative, including the instantaneous drive.
            Zt = Zeta*4.7/a + blocks[k-1][1][-1][0].K[0]*end[3]
            exit_data = [float(dz+Zt*shift),float(y[10]+Z*end[3]*shift)]
            if k==len(blocks):
                return exit_data
        qi, sd, do, din, gap = evaluate(y,state,po[:k+1],pi[:k+1])
        obs = wall(np.r_[end[:9],y],phase,qi,True)
        err = np.maximum(err,np.abs([*gap,obs[1],obs[2]]))
        peak = max(peak,abs(y[0]/wave))
    return dict(ell=ell,control=control,n=report['n'],refine=report['refine'],
                **result(obs,y),release=exit_data,peak=peak,errors=err.tolist())


def run(n,refine,ells):
    geom = trajectory(n,refine)
    report = geom[-1]
    print(json.dumps(report),flush=True)
    report['waves'] = []
    for ell in ells:
        for control in (True,False):
            entry = evolve(geom,ell,control)
            print(json.dumps(entry),flush=True)
            report['waves'].append(entry)
    return report
