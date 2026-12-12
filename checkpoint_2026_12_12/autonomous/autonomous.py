"""Physical-density solver, analytic switches split for numerical resolution."""
from math import asinh, atan2, cos, exp, log, pi, sin, sinh, sqrt
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'wave_capture'))
import simulate as donor

CAP, LAMBDA, DELTA = 220., .01, .0001
W, AREA, SEED, START, RISE = .00004, .161, 50., 2.4e-6, .2e-6
END = 4*pi/donor.OMEGA
CASES = dict(center=donor.ANGLE0, offset=donor.ANGLE1,
             orthogonal=donor.ANGLE0+pi/2, cubic=atan2(-donor.G1,4*donor.G2),
             antipode=donor.ANGLE0+pi)
CASES.update({f'sector{i}':i*pi/8 for i in range(8)})


def smooth(y):
    z = min(1.,max(y,0.))
    return z*z*(3-2*z)


def coupling(x, j, cap=CAP):
    m = max(abs(x), DELTA, abs(j)/cap)
    return (j/m)/((x/m)**32 + (DELTA/m)**32 + (j/(m*cap))**32)**(1/32)


def b_field(phi, D, M, start, rise, seed, gap=0.):
    q = min(1., max(phi/W, 0.))
    gate = smooth((D/(M*M)-start)/rise)
    r = max(0., (q-gap)/(1-gap))
    return M*(30*AREA/(W*(1-gap))*r*r*(1-r)**2 + seed*gate*(1-smooth(q)))


def load_pulse(name, angle, fine, cap=CAP):
    def incident(y):
        a,H,e,R,alpha,X1,X2,v1,v2 = y[:9]
        m = donor.E0*(1+X1*X1+X2*X2+v1*v1+v2*v2)/2
        v = sqrt(1+R*R)*sinh(alpha+log(m/donor.E0))
        beta = sqrt(1+R*R+v*v)
        mu = 4*m*(beta-m/R**2)
        sigma = (beta+v-2*m/R**2)/(a*(1+e+H))
        q = -donor.G1*v1-donor.G2*v2
        j = sigma*sqrt(donor.E0/a**3)*q
        return mu,m,v,beta,sigma,q,j

    def rhs(s, y):
        a,H,e,R,alpha,X1,X2,v1,v2,x,D,rho,t = y
        mu,m,v,beta,sigma,q,j = incident(y)
        f = coupling(x,j,cap)
        return [H*a/sigma,(a**-2-2*mu/a**4-4*(1+e)*e-j*j)/sigma,
                (j*j-4*H*e)/sigma, v, -R*beta/(1+R*R)-2*m/R**3,
                donor.OMEGA*v1, 4*donor.OMEGA*v2,
                -donor.OMEGA*X1+donor.G1*q/2, -4*donor.OMEGA*X2+donor.G2*q/2,
                (2*f*j-f*f*x-(2*H+LAMBDA)*x)/sigma, (LAMBDA*x*x-4*H*D)/sigma,
                ((j-f*x)**2-4*H*rho)/sigma, 1/sigma]

    beta0 = donor.MU0/(4*donor.E0)+donor.E0/donor.R0**2
    alpha = asinh(sqrt(beta0**2-1-donor.R0**2)/sqrt(1+donor.R0**2))
    initial = [*donor.arrive(),0.,donor.R0,alpha,cos(angle),sin(angle),0.,0.,0.,0.,0.,0.]
    sol = solve_ivp(rhs, (0., END), initial, method='DOP853',
                    rtol=3e-12 if fine else 2e-10, atol=1e-17 if fine else 2e-15,
                    max_step=END/(640 if fine else 240))
    assert sol.success
    a,H,e,R,alpha,X1,X2,v1,v2,x,D,rho,t = sol.y
    mu = np.array([incident(r)[0] for r in sol.y.T])
    balance = max(abs(e-.5*x*x-D-rho))
    constraint = max(abs(H**2+a**-2-e*(2+e)-mu/a**4))
    assert balance < 2e-10 and constraint < 1e-10
    assert min(a-R)>0 and max(H)<0 and min(D)>=0 and max(D)<2.30e-6
    assert min(rho)>-1e-12 and min(x)>-1e-12 and min(np.diff(D))>=-1e-13
    eta = x[-1]**2/(2*e[-1])
    if cap >= CAP:
        assert eta > .9955
    return dict(name=name,angle=angle,a=a[-1],H=H[-1],e=e[-1],mu=mu[-1],elapsed=t[-1],
                x=x[-1],D=D[-1],rho=rho[-1],eta=eta,load_balance=balance,
                load_constraint=constraint,cap=cap)


def release(row, volume, fine, start=START, rise=RISE, seed=SEED, gap=0.):
    mu = row['mu']
    waiting = True
    def scale(a):
        return (4.7/a)**2 if volume else 1.
    def rhs(t,y):
        a,H,phi,u,x,D,rho = y
        V,dV = donor.potential(phi)
        e = V+(x*x+u*u)/2+D+rho
        gamma = 1+7*min(1.,max(0.,(phi-donor.WIDTH)/donor.SHOULDER))
        b = 0. if waiting else b_field(phi,D,scale(a),start,rise,seed,gap)
        return [a*H,a**-2-2*mu/a**4-(1+e)*(3*u*u+2*x*x+4*(D+rho)),
                u,b*x-dV-(3*H+gamma)*u,-b*u-(2*H+LAMBDA)*x,
                LAMBDA*x*x-4*H*D, gamma*u*u-4*H*rho]

    def target(index, value, direction=1):
        def event(t,y):
            return y[index]-value
        event.direction = direction
        event.terminal = True
        return event

    def gate(t,y):
        return y[5]/scale(y[0])**2-start
    gate.terminal = True
    gate.direction = 1
    y0 = [row['a'],row['H'],0.,0.,row['x'],row['D'],row['rho']]
    t0 = 0.
    assert gate(t0,y0)<0
    data = dict(row, start_density=start, rise=rise, seed=seed, gap=gap)
    residual = 0.

    def evolve(end,dt,events):
        nonlocal y0,t0,residual
        sol = solve_ivp(rhs,(t0,end),y0,method='DOP853',events=events,
                        max_step=dt if fine else dt*2, rtol=1e-11 if fine else 3e-10,
                        atol=2e-16 if fine else 1e-14)
        assert sol.success
        a,H,phi,u,x,D,rho = sol.y
        E = np.array([donor.potential(p)[0] for p in phi])+(x*x+u*u)/2+D+rho
        residual = max(residual, max(abs(H*H+a**-2-E*(2+E)-mu/a**4)))
        assert residual < 1e-9 and min(D)>0 and min(rho)>0
        t0,y0 = sol.t[-1],sol.y[:,-1]
        return sol

    ev = evolve(.3,.00035,[gate])
    waiting = False
    assert ev.status==1 and y0[1]<0 and y0[2]==y0[3]==0
    data['start']=t0
    if seed==0.:
        assert evolve(80.,.025,[target(0,sqrt(2*mu),-1)]).status==1
        assert y0[1]<0 and y0[2]==y0[3]==0
        return dict(data,status='locked',stop=t0,constraint=residual)
    for key,level,step in [('exit',W,7e-6),('crest',donor.WIDTH,6e-5),
                           ('shoulder',donor.WIDTH+donor.SHOULDER,2e-5)]:
        ev = evolve(t0+.2,step,[target(2,level),target(3,0.,-1)])
        assert ev.status==1 and max(ev.y[1])<0
        if len(ev.t_events[1]):
            return dict(data,status='stall',stop=t0,constraint=residual)
        data[key]=t0
        if key=='exit':
            data['remainder']=y0[4]
        if key=='shoulder':
            data['inward']=-y0[1]
    ev = evolve(90.,.04,[target(1,0.),target(0,sqrt(2*mu),-1)])
    assert ev.status==1
    if len(ev.t_events[0]):
        return dict(data,status='turn',turn=t0,radius=y0[0],slope=rhs(t0,y0)[1],
                    constraint=residual)
    return dict(data,status='contracts',stop=t0,constraint=residual)


def calculate(fine):
    output = {'standard':[],'volume':[],'guarded':[],'controls':[]}
    for name,angle in CASES.items():
        row = load_pulse(name,angle,fine)
        for volume,key,gap in [(False,'standard',0.),(True,'volume',0.),(True,'guarded',.04)]:
            result = release(row,volume,fine,gap=gap)
            assert result['status']=='turn' and result['shoulder']<.044
            assert result['turn']<4.604 and result['radius']>4.549 and result['slope']>.0024
            assert result['inward']<.0149 and abs(result['remainder'])<.004
            output[key].append(result)
            for start,rise,seed in [(.00000230,1e-7,20.),(.00000275,3e-7,100.)]:
                trial = release(row,volume,fine,start,rise,seed,gap)
                assert trial['status']=='turn' and trial['turn']<4.604
                output['controls'].append(dict(trial,volume=volume))
            if name in ('center','offset'):
                for start,seed in [(START,0.),(2e-5,SEED),(5e-5,SEED)]:
                    trial = release(row,volume,fine,start=start,seed=seed,gap=gap)
                    output['controls'].append(dict(trial,volume=volume))
    return output


def compare(first,second):
    assert first.keys()==second.keys()
    for group,runs in first.items():
        for row,ref in zip(runs,second[group],strict=True):
            assert row.keys()==ref.keys()
            for k,v in row.items():
                if isinstance(v,str):
                    assert v==ref[k]
                elif k not in ('constraint','load_balance','load_constraint'):
                    np.testing.assert_allclose(v, ref[k], rtol=2e-6,atol=1e-10)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    coarse,fine=calculate(False),calculate(True)
    compare(coarse,fine)
    path=HERE/'AUTONOMOUS.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(fine,indent=2,allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        compare(fine,json.loads(path.read_text()))
    else:
        raise SystemExit('usage: autonomous.py [--write]')
    print('Two resolution comparison', {k:len(v) for k,v in fine.items()})
