"""Exact local comparison and internal consistency of the frozen search record."""
from pathlib import Path
import json

import sympy as sp


def bulk():
    # Linear equations for (fractional energy change, velocity, two bulk stresses).
    c, a, b, u, v, s, z = sp.symbols('c a b u v s z', positive=True)
    A = sp.Matrix([[0, 1, 0, 0], [c, 0, 1, 1], [0, a, 0, 0], [0, b, 0, 0]])
    D = sp.diag(0, 0, u, v)
    H = sp.diag(c, 1, 1/a, 1/b)
    assert H*A == A.T*H
    assert H*D == sp.diag(0, 0, u/a, v/b)
    assert sp.expand((z*sp.eye(4)-A).det()-z**2*(z**2-c-a-b)) == 0
    # c denotes the equilibrium slope. With one mode, fix c=1-a.
    M = c+a*s/(s+u)
    assert sp.cancel(M.subs(c, 1-a)-(1-a*u/(s+u))) == 0
    assert sp.cancel((a/u)/(1-c).subs(c, 1-a)-1/u) == 0
    assert sp.simplify(sp.inverse_laplace_transform(M/s, s, z) - (c+a*sp.exp(-u*z))) == 0
    # In the one-mode limit remove the second stress from the system.
    A1 = A[:3, :3].subs(c, 1-a)
    assert sp.expand((z*sp.eye(3)-A1).det()-z*(z**2-1)) == 0


def rates():
    weights, frequencies = sp.symbols('a:3', positive=True), sp.symbols('l:3', positive=True)
    def moment(j):
        return sum(w*l**j for w, l in zip(weights, frequencies))
    pairs = sum(weights[i]*weights[j]*frequencies[i]*frequencies[j]
                *(frequencies[i]-frequencies[j])**2 for i in range(3) for j in range(i))
    assert sp.expand(moment(1)*moment(3)-moment(2)**2-pairs) == 0
    R = sp.Rational
    s, t = sp.symbols('s t', positive=True)
    two = 1-R(1, 4)/(s+1)-R(3, 4)/(s+3)
    one = 1-R(2, 5)*R(5, 2)/(s+R(5, 2))
    assert sp.cancel((one-two)*(s+1)*(s+3)*(s+R(5, 2))) == R(3, 4)
    assert sp.series((1-two).subs(s, 1/t), t, 0, 4).removeO() == t-R(5, 2)*t**2+7*t**3
    common = R(17, 20)
    cosines = [common, common/3]
    assert [common/q for q in cosines] == [1, 3]
    assert all(0.40 < float(sp.acos(q)) < 1.30 for q in cosines)
    mean = sum((1-common/(2*(q*s+common)))/2 for q in cosines)
    assert sp.cancel(mean-two) == 0


def record():
    # Test the recorded scope offline. This does not repeat external searches.
    data = json.loads((Path(__file__).parent/'CONTEXT.json').read_text())
    lit = data['literature']
    ids = [x for row in lit['searches'] for x in row['arxiv_hits']]
    assert (len(lit['searches']), len(ids), len(set(ids))) == (8, 72, 42)
    assert len(lit['pdfs']) == 11 and sum(bool(p['cited_sections']) for p in lit['pdfs']) == 7
    assert all(p['version'].rsplit('v', 1)[0] in ids for p in lit['pdfs'])
    port = data['portfolio']
    zen = port['zenodo']
    entries = zen['concept_inventory']
    all_ids = [i for e in entries for i in e['versions']]
    assert len(entries) == 9 and len(all_ids) == len(set(all_ids)) == 235
    for row, count in [(zen, 235), (zen['cross_check'], 235), (zen['orcid_search'], 225)]:
        assert sum(row['page_lengths']) == row['versions'] == count
    assert len(zen['name_only_matches']) == 10 and set(all_ids).issuperset(zen['name_only_matches'])
    assert {r['version'] for r in zen['added']} == {25695030, 25695401} and not zen['removed']
    branches = port['github']
    assert len(branches) == 7 and branches['HDblast']['new_commits'] == 3
    assert {r for r,v in branches.items() if v['base'] != v['head']} == {
        'HDblast', 'Unified-Theory-of-Everything'}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    bulk()
    rates()
    record()
    print('Local speed, rate ambiguity and offline inventory checks passed.')
