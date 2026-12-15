"""Check the reappearing rate on three angular and three time scales."""
from reappearance import reappear, trajectory
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

last = {}
for r in (1,2,4):
    g = trajectory(0,r,early=True)
    for ell,reference in [(2,6.725e-8),(20,3.024e-6),(48,1.644e-5)]:
        t,rate,A,J,err = reappear(g,ell)
        assert J > 0 and A > 800 and abs(err) < 5e-5
        assert np.all(rate[1:] > 0)
        assert abs(rate[-1]/reference-1) < 1.e-3
        end = rate[-1]/(A*t[-1]**3)
        assert abs(end-1) < 1.1e-3/r**2
        if r == 4:
            assert 3.8 < (last[ell][0]-last[ell][1])/(last[ell][1]-end) < 4.2
        last.setdefault(ell,[]).append(end)
        print(r,ell,"cubic",float(A),"endpoint",float(rate[-1]),"ratio",float(end))
    del g
