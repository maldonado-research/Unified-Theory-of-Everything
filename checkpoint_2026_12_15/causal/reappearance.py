"""Response left by removing just the jump in the incident profile's second derivative."""
import numpy as np
from check_jump_trace import jump
from inversion import MU, trace, trajectory, triangle


def reappear(geom, ell):
    blocks, data, rays, meta = geom
    grid = meta['refine']
    ypp, _, discrepancy, *_ = jump(grid,ell,geom)
    times = np.array([row[-1] for row in data])
    i,j = np.searchsorted(times,meta['joins'][1:3])
    # At saturation the difference of the two matter and bulk solutions starts at zero.
    # The triangular time interval ends at phi=0.04 W, using the left limit.
    short = blocks[i:j],data[i:j+1],tuple(r[i:j+1] for r in rays),dict(meta,joins=[times[i]])
    ids,t,_,forward = triangle(short,ell)
    tau = t-t[0]
    a = data[i][0]
    k = ell*(ell+2)
    q = k-3+6*MU/a**2
    fpp = ypp/(2*a**1.5*q)
    A = k*(k-3)*fpp/(27*a**3.5)
    incident = -.5*fpp*tau**2
    arrive = incident.copy()
    for _ in range(5):
        sol = trace(short,ell,arrive,marker=False)
        upd,_ = forward(incident,sol[1])
        if max(abs(upd-arrive)) <= 2e-14*max(abs(incident)):
            return tau,sol[2],A,fpp,discrepancy
        arrive = upd
    raise ArithmeticError('scattering failed to converge')


if __name__ == '__main__':
    for grid in (1,2,4):
        geom = trajectory(0,grid,early=True)
        for ell in (2,20,48):
            t,rate,A,J,err = reappear(geom,ell)
            print(grid,ell,float(A),float(J),float(t[-1]),float(rate[-1]),float(rate[-1]/(A*t[-1]**3)),float(err))
        del geom
