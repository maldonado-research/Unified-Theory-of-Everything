"""Reversing the control of an AdS master wave. See RELATED.md for assumptions."""
from fractions import Fraction as R
from math import comb, factorial
from pathlib import Path
import json
import re

import numpy as np
from numpy.polynomial import legendre as leg

D = R('0.00016857444798801247')
X = R(3, 10)
# Upper bound on the derivative ratio, enclosures for returned fraction and cutoff error.
BOUNDS = {
    20: ('1.797e-5', '2.781e-11', '2.789e-11', '7.913e-11', '7.932e-11'),
    48: ('9.789e-5', '8.253e-10', '8.275e-10', '2.347e-9', '2.354e-9'),
    96: ('3.839e-4', '1.267e-8', '1.273e-8', '3.605e-8', '3.618e-8')
}


def bound(ell):
    """Rational enclosures using alternating Taylor bounds for sine and cosine."""
    k = ell*(ell+2)

    def trig(x, parity, last):
        return sum((-1)**i * x**(2*i+parity)/factorial(2*i+parity)
                   for i in range(last+1))

    def potential(x, upper):
        s = trig(x, 1, 5 if upper else 4)
        c = trig(x, 0, 4 if upper else 5)
        assert s > 0 and c > 0
        return ((4*k+3)/s**2 - 1/c**2)/16

    lo, hi = potential(X, False), potential(X-D, True)
    eps = hi * D**2
    ratio = hi*eps/(2*lo*(1-eps))
    assert 0 < lo < hi and 0 < eps < R('0.000767')
    beta = lambda j: R(factorial(j-1)**2, factorial(2*j-1))
    area = D*4**5*beta(6)
    # Continuous launch perturbation with no inward canonical master flux.
    eta, alpha = R('0.165'), R('0.36')
    mean = 4**5*sum((-1)**j*comb(5, j)*alpha**(5+j)/(6+j) for j in range(6))
    assert min(mean, area/D) > R('0.1704')
    assert lo*R('0.1704') > hi*eta/(1-eps)
    assert (eta+eps)/(1-eps) < R('0.166')
    assert (4*alpha*(1-alpha))**5 < R('0.665') < 1-2*R('0.166')
    sq = D*4**10*beta(11)
    grad = 25*4**10*(beta(9)-4*beta(10))/D
    assert grad*D == R(2621440, 415701)
    net = (grad+lo*sq, grad+hi*sq)
    assert net[0] > 0
    frac = (D*(lo*area)**2*(1-ratio**2)/net[1], D*(hi*area/(1-eps))**2/net[0])
    lost = ((1-eps/2)*lo**2*area*D**3/6, hi**2*area*D**3/(6*(1-eps)))
    r, a, b, c, e = map(R, BOUNDS[ell])
    assert ratio < r and a < frac[0] < frac[1] < b and c < lost[0] < lost[1] < e
    return float(ratio), tuple(map(float, frac)), tuple(map(float, lost))


def quadrature(ell, n):
    """Integrate the backward and forward equations separately on polynomial panels."""
    d = float(D)
    k = ell*(ell+2)
    xi, w = leg.leggauss(n)
    inv = np.linalg.inv(leg.legvander(xi, n-1))
    primitive = leg.legint(inv, lbnd=-1)
    integral = lambda a: leg.legvander(a, n) @ primitive
    # s=u/d on [0,1] and [1,2], t=z/d on [0,2].
    s = np.r_[(1+xi)/2, (3+xi)/2]
    t = xi+1
    A = integral(xi)/2
    A = np.block([[A, np.zeros_like(A)], [np.tile(w/2, (n, 1)), A]])
    B = integral(xi)
    C = integral(1-s)  # integrate in t from 0 to 2-s
    L = leg.legvander(1-s, n-1) @ inv  # evaluate at t=2-s
    weights = np.tile(w/2, 2)
    q = lambda x: d*d*((4*k+3)/np.sin(x)**2-1/np.cos(x)**2)/16
    Q = q(float(X)-d*(s[:, None]+t)/2)
    g = np.maximum(4*s*(1-s), 0.)
    G = g**5
    Gp = 20*(1-2*s)*g**4
    rowdot = lambda v, z: np.sum(v*z, axis=1)
    H = G[:, None]
    for _ in range(10):
        H = G[:, None] + (A @ (Q*H)) @ B.T
    U = Gp + rowdot(Q*H, C)
    S = rowdot(A @ (Q*H), L)
    assert max(abs(U[n:]/S[n:])) < float(BOUNDS[ell][0])
    assert min(U[n:]) > 0 and min(S[n:]) > 0
    net = weights @ (U*U-S*S)
    through = weights @ (Gp**2 + q(float(X)-d*s/2)*G**2)
    assert abs(net/through-1) < 2e-13
    returned = (w/2 @ (S[n:]**2-U[n:]**2))/net

    def replay(drive):
        field = np.zeros_like(H)
        for _ in range(10):
            src = Q*field
            field = (A @ (drive-rowdot(src, C)))[:, None] + (A @ src) @ B.T
        null = drive-rowdot(Q*field, C)
        return A @ null, weights @ null

    front, stop = replay(U)
    assert max(abs(front-G)) < 1e-12 and abs(stop) < 1e-12
    # Propagate just the omitted part to avoid subtracting large signals.
    omitted = np.r_[np.zeros(n), U[n:]]
    _, error = replay(omitted)
    return returned, error


def inventory():
    """Internal checks of the frozen public snapshot. No network calls."""
    data = json.loads(Path(__file__).with_name('INVENTORY.json').read_text())
    z = data['zenodo']
    concepts = z['concept_inventory']
    ids = [i for a in concepts for i in a['versions']]
    assert len(concepts) == len({a['concept'] for a in concepts}) == 9
    assert len(ids) == len(set(ids)) == 233
    assert all(a['latest_version'] in a['versions'] for a in concepts)
    assert {a['latest_version'] for a in concepts} == set(z['latest_search']['versions'])
    for q, n in ((z, 233), (z['cross_check'], 233), (z['orcid_search'], 223)):
        assert q['versions'] == sum(q['page_lengths']) == n
    extra = {a['version'] for a in z['added']}
    assert len(extra) == 16 and 25401842 in extra and not z['removed']
    assert sum(a['title'].startswith('HDblast') for a in z['added']) == 15
    assert len(set(z['name_only_matches'])) == 10
    assert extra <= set(ids)-set(z['name_only_matches'])
    repos = data['github']
    changes = {'Unified-Theory-of-Everything':4, 'HDblast':37}
    assert len(repos) == 7
    for name, repo in repos.items():
        assert repo['new_commits'] == changes.get(name, 0)
        assert (repo['baseline'] == repo['commit']) == (name not in changes)
        assert repo['url'].endswith(repo['commit'])
        assert all(re.fullmatch('[0-9a-f]{40}', f['git_blob_sha1'])
                   for f in repo['selected_files'])
    print('Checked internal counts for 233 public versions and seven GitHub branches')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    inventory()
    for ell in BOUNDS:
        ratio, frac, lost = bound(ell)
        a, b = quadrature(ell, 18)
        c, e = quadrature(ell, 26)
        assert frac[0] < c < frac[1] and lost[0] < e < lost[1]
        assert abs(a/c-1) < 2e-10 and abs(b/e-1) < 2e-10
        print(f'ell={ell}, ratio bound {ratio:.8g}, returned/net {c:.10g}, '
              f'truncation error magnitude {e:.10g}')
