"""Reproduce the angular pressure comparison and verify the offline inventory."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path


def angular():
    # L = L_* sqrt(1-t^2), with the common L_*^(2j+3) divided out.
    def integral(a, b):
        """Integral of t^a (1-t^2)^b on [0,1]."""
        return sum(Fraction((-1)**k * comb(b, k), a + 2*k + 1) for k in range(b+1))

    radial = [integral(2, j) for j in range(3)]
    tangential = [integral(0, j+1)/2 for j in range(3)]
    assert radial == [Fraction(1,3), Fraction(2,15), Fraction(8,105)]
    assert tangential == [(j+1)*r for j,r in enumerate(radial)]
    assert 2*radial[2]/radial[1] == Fraction(8,7)
    # The energy-resolved difference is proportional to g1 + (8/7)L_*^2 g2.
    # With two distinct upper limits these two equations are independent.
    assert radial[1] * 2*radial[2] != 0


def inventory():
    data = json.loads(Path(__file__).with_name('CONTEXT.json').read_text(encoding='utf-8'))
    lit = data['literature']
    ids = [i for row in lit['searches'] for i in row['arxiv_hits']]
    assert (len(lit['searches']), len(ids), len(set(ids))) == (20, 200, 113)
    assert len(lit['pdfs']) == 22 and sum(bool(p['cited_sections']) for p in lit['pdfs']) == 13
    assert all(p['version'].rsplit('v', 1)[0] in ids for p in lit['pdfs'])
    assert len({p['sha256'] for p in lit['pdfs']}) == 22
    assert {p['doi'] for p in lit['publisher_checks']} == {
        '10.1093/mnras/224.1.13', '10.1103/PhysRevD.97.064012'}
    assert len(lit['inspire']['records']) == lit['inspire']['total'] == 2
    port = data['portfolio']
    zen = port['zenodo']
    entries = zen['concept_inventory']
    all_ids = [i for e in entries for i in e['versions']]
    assert len(entries) == 9 and len(all_ids) == len(set(all_ids)) == 251
    assert {e['latest_version'] for e in entries} == set(zen['latest_search']['versions'])
    for entry in entries:
        assert entry['latest_version'] in entry['versions']
    for row, count in [(zen, 251), (zen['cross_check'], 251), (zen['orcid_search'], 241)]:
        assert sum(row['page_lengths']) == row['versions'] == count
    assert zen['orcid_match_count'] == 241
    assert not zen['orcid_search']['extra'] and not zen['orcid_search']['missing']
    assert len(zen['name_only_matches']) == 10 and set(all_ids).issuperset(zen['name_only_matches'])
    new = {r['version'] for r in zen['added']}
    assert new == {25775931, 25775545} and not zen['removed'] and new.issubset(all_ids)
    branches = port['github']
    assert len(branches) == 7 and branches['HDblast']['new_commits'] == 3
    assert len(branches['HDblast']['selected_files']) == 4
    assert branches['Unified-Theory-of-Everything']['new_commits'] == 2
    assert {r for r, v in branches.items() if v['base'] != v['head']} == {
        'HDblast', 'Unified-Theory-of-Everything'}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    angular()
    inventory()
    print('Angular pressure comparison and offline inventory passed.')
