"""Variance of three local kinetic estimators and the offline source inventory."""
import csv
import json
import re
from functools import lru_cache
from pathlib import Path
import sys

import mpmath as mp

front = Path(__file__).resolve().parents[1] / 'front'
phase = front.parents[1] / 'checkpoint_2026_12_30/phase'
sys.path.insert(0, str(phase))
from check_replay import build, center


@lru_cache(None)
def angles(n, precision):
    nodes, weights = mp.gauss_quadrature(n, 'legendre')
    return [(nodes[j]**2, 2*weights[j]) for j in range(n//2, n)]


def integrate(x, y, uniform, delta, count):
    # Density, I, second moment before and after radial pairing,
    # and linear contrast contribution to the unpaired second moment.
    out = [mp.mpf(0)]*5
    rule = angles(count, mp.mp.dps)
    end = mp.mpf(6)/5 if delta else 2
    for j in range(1, count+1):
        theta = mp.pi*j/(count+1)
        q = x+(end-x)*(1+mp.cos(theta))/2
        dq = (end-x)*mp.pi*mp.sin(theta)/(2*(count+1))
        p2 = q/x-1
        norm = uniform(q)[0]
        coeffs = delta(q)[::-1] if delta else None
        base = mp.pi*mp.sqrt(p2)*dq*mp.sqrt(q/x)*mp.sqrt(q)*norm/x
        for mu2, weight in rule:
            transverse = p2*(1-mu2)
            v2 = p2*mu2/(1+p2)
            mass = weight*base
            ratio = mp.polyval(coeffs, y*transverse)/(8*norm) if delta else 1
            amp = ratio*(transverse/(1+p2))**2/(1-v2)**2
            out[0] += mass*ratio
            out[1] += mass*amp*(1+v2)
            out[2] += mass*amp**2*(1+6*v2+v2**2)
            out[3] += mass*amp**2*(1+v2)**2
            if delta:
                out[4] += mass*amp*(transverse/(1+p2))**2/(1-v2)**2*(1+6*v2+v2**2)
    return out


def noise(j, count, Y, delta, uniform):
    x = 1+mp.mpf(j)/200
    y = mp.polyval(Y[::-1], x-1)
    b = integrate(x, y, uniform, None, count)
    d = integrate(x, y, uniform, delta, count)
    rho = (2-x)**3*(6+5*x)/(11*x*x)
    assert abs(b[0]-rho)<mp.mpf('1e-36') and abs(d[0])<mp.mpf('1e-32')
    with (front/'geometry.csv').open(encoding='utf-8') as fp:
        row = list(csv.DictReader(fp))[j-1]
    for key, value in [('baseline_I', b[1]), ('change_I', d[1])]:
        assert abs(value/mp.mpf(row[key])-1)<mp.mpf('1e-11')
    # independent A and B vs common draws vs signed draws paired in opposite directions
    costs = [(rho*(2*b[2]+d[4])-b[1]**2-(b[1]+d[1])**2)/d[1]**2,
             rho*d[2]/d[1]**2-1, rho*d[3]/d[1]**2-1]
    print(j,count,*[mp.nstr(c,14) for c in costs])
    return costs



def sampling():
    targets = {1:(4.53533e19, 133.887, 128.757),
               5:(8.55786e19, 147.264, 144.048),
               36:(5.57133e32, 1838.59, 1835.07)}
    with mp.workdps(48):
        Y, _ = center(64)
        delta, uniform = build(Y, 23)
        for j, expected in targets.items():
            small = noise(j, 32, Y, delta, uniform)
            large = noise(j, 48, Y, delta, uniform)
            assert large[0] > large[1] > large[2] > 0
            for a, b, c in zip(small, large, expected):
                assert abs(a/b-1)<mp.mpf('1e-14') and abs(b/c-1)<mp.mpf('5e-6')


def inventory():
    data = json.loads(Path(__file__).with_name('CONTEXT.json').read_text(encoding='utf-8'))
    lit = data['literature']
    ids = [i for row in lit['searches'] for i in row['arxiv_hits']]
    assert (len(lit['searches']), len(ids), len(set(ids))) == (31, 310, 181)
    assert all(len(row['arxiv_hits']) == row['limit'] == 10 for row in lit['searches'])
    pdfs = lit['pdfs']
    assert len(pdfs) == len({p['sha256'] for p in pdfs}) == 26
    assert len({p['version'] for p in pdfs}) == 26
    assert sum(bool(p['cited_sections']) for p in pdfs) == 12
    assert all(p['version'].rsplit('v', 1)[0] in ids for p in pdfs)
    assert all(re.fullmatch('[0-9a-f]{64}', p['sha256']) and p['bytes'] > 0 for p in pdfs)
    port = data['portfolio']
    zen = port['zenodo']
    entries = zen['concept_inventory']
    all_ids = [i for e in entries for i in e['versions']]
    assert len(entries) == zen['concepts'] == len({e['concept'] for e in entries}) == 9
    assert len(all_ids) == len(set(all_ids)) == 264
    assert {e['latest_version'] for e in entries} == set(zen['latest_search']['versions'])
    for entry in entries:
        assert entry['latest_version'] in entry['versions']
    for row, count in [(zen, 264), (zen['cross_check'], 264), (zen['orcid_search'], 254)]:
        assert sum(row['page_lengths']) == row['versions'] == count
    assert zen['orcid_match_count'] == 254
    assert not zen['orcid_search']['extra'] and not zen['orcid_search']['missing']
    names = set(zen['name_only_matches'])
    assert len(names) == 10 and names.issubset(all_ids)
    new = {r['version'] for r in zen['added']}
    assert new == {25862805, 25860776, 25858975, 25857764, 25856282, 25856215}
    assert not zen['removed'] and new.issubset(all_ids) and new.isdisjoint(names)
    assert sum(len(new.intersection(e['versions'])) for e in entries
               if e['latest_version'] == 25862805) == 5
    prev = json.loads((front/'CONTEXT.json').read_text(encoding='utf-8'))['portfolio']
    before = {i for row in prev['zenodo']['concept_inventory'] for i in row['versions']}
    assert before == set(all_ids) - new
    assert names == set(prev['zenodo']['name_only_matches'])
    cited = Path(__file__).with_name('CONTEXT.md').read_text(encoding='utf-8')
    assert all('/pdf/'+p['version']+')' in cited for p in pdfs if p['cited_sections'])
    branches = port['github']
    assert len(branches) == 7 and branches['HDblast']['new_commits'] == 14
    assert len(branches['HDblast']['selected_files']) == 16
    assert branches['Unified-Theory-of-Everything']['new_commits'] == 2
    assert {r for r, v in branches.items() if v['base'] != v['head']} == {
        'HDblast', 'Unified-Theory-of-Everything'}
    assert sum(len(v.get('selected_files', [])) for v in branches.values()) == 21
    assert len(port['websites']) == 4
    for name, repo in branches.items():
        assert repo['base'] == prev['github'][name]['head']
        assert (repo['base'] == repo['head']) == (repo['new_commits'] == 0)
        assert all(re.fullmatch('[0-9a-f]{40}', r['sha']) for r in repo.get('selected_files', []))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    sampling()
    inventory()
    print('Three local sampling variances and offline inventory passed.')
