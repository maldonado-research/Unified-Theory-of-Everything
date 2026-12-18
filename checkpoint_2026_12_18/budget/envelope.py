"""Pointwise bounds for a static spherical DEC completion. See DEC.md."""
from math import isqrt
import numpy as np


def _angular(B, T, k, ell, c1, c2):
    """Bound the two tangential eigenvalues plus c_i times Y' squared."""
    def majorant(c, axis):
        z = (2*k/3)*c
        den = np.where(z > 0, z, 1.)
        total = 0.
        for j in range(ell % 2, ell+1, 2):
            lam = j*j if axis == 1 else (k-j*j)/2
            q = np.abs(B-lam*T)
            if j:
                e = np.maximum(z-q, 0.)
                total += 2*q + e*(e/den)
            else:
                total += q
        return total/(ell+1)
    return np.maximum(majorant(c1, 1), majorant(c2, 2))


def _inputs(r, rows, k, signs):
    r = np.asarray(r, dtype=float)
    rows = np.asarray(rows, dtype=float)
    if r.ndim != 1 or rows.ndim != 3 or rows.shape[::2] != (6, len(r)) or not rows.shape[1]:
        raise ValueError("expected r (nx,) and rows (6,nt,nx)")
    if not np.all(np.isfinite(rows)) or not np.all(np.isfinite(r)) or np.any(r < 0):
        raise ValueError("require finite stresses and finite nonnegative radii")
    ell = isqrt(k+1)-1
    if signs != 'both' or ell < 2 or ell*(ell+2) != k:
        raise ValueError("require signs='both' and k=ell(ell+2), ell >= 2")
    return r, rows, ell


def bounds(r, rows, k=440, signs='both'):
    """Return two (nx,) arrays bracketing the least common density.

    Each column uses all supplied times, all angles and both stress signs.
    rows has shape (6,nt,nx) ordered as R, B, T, M, nr, na in pulse.py.
    """
    r, rows, ell = _inputs(r, rows, k, signs)
    R, B, T, M, a, b = rows
    p = r*r/(3*(1+r*r))
    w = k/3
    d = np.abs(B-w*T)
    lower = np.maximum(d/(1-p), np.abs(R)+2*np.abs(a)).max(axis=0)

    # A norm bound independent of the slack needed for the tighter test.
    ang = np.maximum(np.abs(B), np.abs(B-k*T))
    pressure = np.maximum(np.abs(R), ang) + np.sqrt(w)*np.abs(M)
    flux = np.maximum(np.abs(a), np.sqrt(w)*np.abs(b))
    backup = (pressure+2*flux)/(1-p)

    # Normalize each time and radius by the trial density. The floor
    # controls element sizes even when all pole stresses vanish.
    trial = np.maximum(lower, .01*backup)
    scale = np.where(trial > 0, trial, 1.)
    R, B, T, M, a, b = (x/scale for x in rows)
    L = .5*(1-np.abs(R))
    alpha = a*a/np.maximum(L, 1.e-14)
    beta = b*b/(2*np.maximum(p, 1.e-14))
    K = L-alpha-w*beta
    ok = (p > 1.e-14) & (L > 1.e-14) & (K > 1.e-14)
    D = _angular(B, T, k, ell, beta+M*M/np.maximum(K, 1.e-14), beta)
    tight = trial*np.maximum(1., (D+alpha)/(1-p))
    upper = np.where(ok, np.minimum(backup, tight), backup).max(axis=0)
    return lower, np.maximum(upper, lower)


def exact_pole(r, rows, k=440, signs='both'):
    """Return the exact density and a sufficient-test mask, both (nt,nx).

    Values outside the mask are placeholders (zero). Use bounds on
    those stresses separately before maximizing over all given times.
    """
    r, rows, ell = _inputs(r, rows, k, signs)
    p = r*r/(3*(1+r*r))
    w = k/3
    # Normalize to test each time independently of all other times.
    unit = np.max(np.abs(rows), axis=0)
    R, B, T, M, a, b = rows/np.where(unit > 0, unit, 1.)
    C = B-w*T
    d, s = np.abs(C), np.sign(C)
    q = np.minimum(s*B, s*(B-ell**2*T))
    base = d/(1-p)
    ok = (base > np.abs(R)+2*np.abs(a)) & (p > 0)

    # Rationalize the nonnegative root to keep small tilt corrections.
    L = np.where(ok, base+s*R, 1.)
    alpha = 2*a*a/(L+np.sqrt(L*L+4*p*a*a/(1-p)))
    rho = base+alpha/(1-p)
    bar = 2*a*a/np.where(ok, rho-np.abs(R), 1.)
    beta = b*b/np.where(ok, p*rho, 1.)
    K = rho-np.abs(R)-bar-beta*w
    ok &= K > 0
    mix = M*M/np.where(ok, K, 1.)
    ok &= (d+bar+w*mix <= rho) & (q >= bar-alpha+2*w*(beta+mix))
    return np.where(ok, rho*unit, 0.), ok | (unit == 0)
