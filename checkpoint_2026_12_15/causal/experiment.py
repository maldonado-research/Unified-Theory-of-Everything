"""Propagate both the reconstructed initial wave and zero initial data, including scattering."""
import numpy as np
from inversion import trace, triangle


def solve(geom,ell,save=None):
    r = geom[3]['refine']
    ids,t,back,go = triangle(geom,ell)
    a = trace(geom,ell)
    inc,field = back(a[0,ids],a[1,ids])
    p,f = go(inc,a[1,ids])
    scale = max(abs(inc))
    assert max(abs(p-a[0,ids])) < 2e-13*scale
    assert np.max(abs(f-field)) < 2e-13*scale
    del f,field
    def run(h):
        # Couple the forward solution to the material, starting without scattering.
        wave = h.copy()
        for _ in range(5):
            out = trace(geom,ell,np.interp(t,t[ids],wave))
            update,_ = go(h,out[1,ids])
            if np.max(abs(wave-update)) < 2e-12*max(abs(out[1])):
                return out
            wave = update
        raise ArithmeticError('failed to close incoming wave')
    under = run(inc)
    quiet = run(np.zeros_like(inc))
    peak = np.max(abs(quiet[2]))
    if save:
        np.savez(save,t=t,ids=ids,inc=inc,under=under,quiet=quiet,a=a)
    return dict(n=geom[3]['n'],ell=ell,grid=r,end=quiet[2,-1],peak=peak,
                comoving=quiet[3,-1],peak_inc=scale,at_exit=inc[-1],
                error=np.max(abs(under[2]))/peak,
                energy_identity=max(np.max(abs(v[4])) for v in (under,a,quiet)),
                field_error=np.max(abs(under[1]-a[1]))/scale,
                wall_peak=np.max(abs(quiet[1])),
                max_abs_C=np.max(abs(a[5])),max_abs_psi=np.max(abs(a[10])))
