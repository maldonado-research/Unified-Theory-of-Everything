"""Reproduce the S³ shear example and check the scope of the saved inventory offline."""
import json
from pathlib import Path

import sympy as sp


def average(expr, n):
    """Integrate polynomials with normalized area on the unit two-sphere."""
    result = 0
    for powers, coeff in sp.Poly(expr, *n).terms():
        if all(p % 2 == 0 for p in powers):
            result += coeff * sp.prod(sp.factorial2(p - 1) for p in powers) / sp.factorial2(sum(powers) + 1)
    return sp.expand(result)


def shear():
    n = sp.Matrix(sp.symbols('x y z', real=True))
    x, y, z = n
    a, u = sp.symbols('a u', real=True)
    p = sp.legendre(4, z)
    assert sp.expand(p + sp.Rational(3, 7) - 35 * (z**2 - sp.Rational(3, 7))**2 / 8) == 0

    def mean(expr):
        return average(expr * (1 + a*p), n)

    assert mean(1) == 1 and n.applyfunc(mean) == sp.zeros(3, 1)
    assert (n*n.T).applyfunc(mean) == sp.eye(3)/3
    basis = [sp.diag(-1, -1, 2), sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
             sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]), sp.diag(1, -1, 0),
             sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])]
    # The frame connection on the unit round S³ is epsilon_ijk.
    connection = [sp.Matrix(3, 3, lambda i, j: sp.LeviCivita(k, j, i)) for k in range(3)]
    assert sum((n[i]*c*n for i, c in enumerate(connection)), sp.zeros(3, 1)) == sp.zeros(3, 1)
    coeffs = []
    for tensor, shift in zip(basis, [12, -8, -8, 2, 2], strict=True):
        deriv = [c*tensor - tensor*c for c in connection]
        assert tensor.trace() == 0
        assert sum((d[i, :] for i, d in enumerate(deriv)), sp.zeros(1, 3)) == sp.zeros(1, 3)
        lap = sum((c*d - d*c for c, d in zip(connection, deriv)), sp.zeros(3))
        assert lap == -6*tensor
        coeff = (42 + a*shift)/315
        fourth = (n*n.T * n.dot(tensor*n)).applyfunc(mean)
        assert fourth == tensor*coeff
        coeffs.append(coeff)
        drift = n.cross(tensor*n)
        assert n.dot(drift).expand() == 0
        assert drift.applyfunc(mean) == sp.zeros(3, 1)
        assert (drift*n.T + n*drift.T).applyfunc(mean) == sp.zeros(3)
        g = n.dot(tensor*n)
        assert mean(g) == 0 and (n*g).applyfunc(mean) == sp.zeros(3, 1)
        assert sp.simplify(mean(g*g) - coeff*sp.trace(tensor**2)) == 0
        assert average(g*g*sp.legendre(6, z), n) == 0
    assert sp.simplify(coeffs[0] + coeffs[1] - 2*coeffs[3]) == 0
    assert sp.simplify(sum(coeffs) - sp.Rational(2, 3)) == 0
    half = sp.Rational(1, 2)
    local = 2*u/3 - u**2 * coeffs[0] - half
    assert local.subs({a: 1, u: 1}) == -sp.Rational(1, 210)
    assert sp.diff(local, u).subs({a: 1, u: 1}) > 0
    lower = 467**2 / sp.Integer(467**2 + 100**2)
    assert local.subs({a: 0, u: lower}) > sp.Rational(1554, 100000)
    assert sp.diff(local, u).subs({a: 0, u: 1}) > 0

    assert (2*lower/3 - lower**2*coeffs[3].subs(a, 1) - half) > 0
    r, j, k, t = sp.symbols('r j k t', positive=True)
    field = sp.Function('H')(r)
    c = sp.sqrt(1+r**2)*j**2/(r**2*sp.sqrt(1+j**2/r**2))
    force = sp.diff(c*field, r).subs(j, r**2)
    assert sp.simplify(force - r**2*field.diff(r) + 2*r*field/(1+r**2)) == 0
    kernel = sp.sin(k*t)/k
    assert kernel.subs(t, 0) == 0 and kernel.diff(t).subs(t, 0) == 1
    assert sp.simplify(kernel.diff(t, 2) + k**2*kernel) == 0


def inventory():
    data = json.loads(Path(__file__).with_name('CONTEXT.json').read_text(encoding='utf-8'))
    lit = data['literature']
    ids = [i for row in lit['searches'] for i in row['arxiv_hits']]
    assert (len(lit['searches']), len(ids), len(set(ids))) == (13, 130, 89)
    assert len(lit['pdfs']) == 16 and sum(bool(p['cited_sections']) for p in lit['pdfs']) == 9
    assert all(p['version'].rsplit('v', 1)[0] in ids for p in lit['pdfs'])
    port = data['portfolio']
    zen = port['zenodo']
    entries = zen['concept_inventory']
    all_ids = [i for e in entries for i in e['versions']]
    assert len(entries) == 9 and len(all_ids) == len(set(all_ids)) == 249
    assert {e['latest_version'] for e in entries} == set(zen['latest_search']['versions'])
    for entry in entries:
        assert entry['latest_version'] in entry['versions']
    for row, count in [(zen, 249), (zen['cross_check'], 249), (zen['orcid_search'], 239)]:
        assert sum(row['page_lengths']) == row['versions'] == count
    assert len(zen['name_only_matches']) == 10 and set(all_ids).issuperset(zen['name_only_matches'])
    new = {r['version'] for r in zen['added']}
    assert len(new) == 14 and not zen['removed'] and new.issubset(all_ids)
    assert {25701682, 25743776, 25702407}.issubset(new)
    assert sum(r['title'].startswith('HDblast') for r in zen['added']) == 13
    branches = port['github']
    assert len(branches) == 7 and branches['HDblast']['new_commits'] == 32
    assert {r for r, v in branches.items() if v['base'] != v['head']} == {
        'HDblast', 'Unified-Theory-of-Everything'}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    shear()
    inventory()
    print('Five shear responses, angular drift, radial kernel and offline inventory checks passed.')
