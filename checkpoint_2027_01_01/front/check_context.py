"""Check transverse projection conventions and the saved public-source inventory."""
import json
import re
from fractions import Fraction as F
from pathlib import Path


def projection():
    # Project Eq. (72) of arXiv:2204.09095v1 on the transverse block.
    # Normalize frequency to one and suppress the common measure f d^3p/W.
    # Four lines modulo pi integrate all degree-four angular terms exactly.
    for p, w, W in [(F(1, 2), 1, F(3, 2)), (F(-2), 4, F(3))]:
        assert 1 + p*p + w == W*W
        for lam in [F(-1), F(-3, 4), F(0), F(1, 2), F(1)]:
            omega = lam*p-W
            for a, b in [(1, 0), (0, 1), (2, -3)]:
                h = ((a, b), (b, -a))
                inputs = range(2)
                result = [[F(0), F(0)], [F(0), F(0)]]
                for c, s in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
                    # c,s are cos(2 phi), sin(2 phi). T is p_i p_j on the screen.
                    T = [[F(w*x, 2) for x in row] for row in ((1+c, s), (s, 1-c))]
                    Th = sum(T[i][j]*h[i][j] for i in inputs for j in inputs)
                    for i in inputs:
                        for j in inputs:
                            low = sum(T[i][k]*h[k][j]+T[j][k]*h[k][i] for k in inputs)
                            fourth = (lam*lam-1)*T[i][j]*Th/(2*omega*omega)
                            result[i][j] -= (low+fourth)/4  # angular average of 2D^m h
                # Convert two raised indices to two lowered ones by adding 2P_t h.
                for i in inputs:
                    for j in inputs:
                        lowered = result[i][j]+w*h[i][j]
                        assert lowered == (1-lam**2)*w*w*h[i][j]/(8*omega**2)
                        if abs(lam) == 1:
                            assert lowered == 0


def inventory():
    data = json.loads(Path(__file__).with_name('CONTEXT.json').read_text(encoding='utf-8'))
    lit = data['literature']
    ids = [i for row in lit['searches'] for i in row['arxiv_hits']]
    assert (len(lit['searches']), len(ids), len(set(ids))) == (31, 310, 153)
    assert all(len(row['arxiv_hits']) == row['limit'] == 10 for row in lit['searches'])
    pdfs = lit['pdfs']
    assert len(pdfs) == len({p['sha256'] for p in pdfs}) == 33
    assert len({p['version'] for p in pdfs}) == 33
    assert sum(bool(p['cited_sections']) for p in pdfs) == 16
    assert all(p['version'].rsplit('v', 1)[0] in ids for p in pdfs)
    assert all(re.fullmatch('[0-9a-f]{64}', p['sha256']) and p['bytes'] > 0 for p in pdfs)
    assert len(lit['web_checks']) == 4
    citations = lit['inspire']
    assert len(citations) == 4
    for row in citations.values():
        assert len(row['records']) == len({r['id'] for r in row['records']}) == row['total']
    cited_ids = [r['id'] for row in citations.values() for r in row['records']]
    assert len(cited_ids) == 123 and len(set(cited_ids)) == 115
    port = data['portfolio']
    zen = port['zenodo']
    entries = zen['concept_inventory']
    all_ids = [i for e in entries for i in e['versions']]
    assert len(entries) == zen['concepts'] == len({e['concept'] for e in entries}) == 9
    assert len(all_ids) == len(set(all_ids)) == 258
    assert {e['latest_version'] for e in entries} == set(zen['latest_search']['versions'])
    for entry in entries:
        assert entry['latest_version'] in entry['versions']
    for row, count in [(zen, 258), (zen['cross_check'], 258), (zen['orcid_search'], 248)]:
        assert sum(row['page_lengths']) == row['versions'] == count
    assert zen['orcid_match_count'] == 248
    assert not zen['orcid_search']['extra'] and not zen['orcid_search']['missing']
    names = set(zen['name_only_matches'])
    assert len(names) == 10 and names.issubset(all_ids)
    new = {r['version'] for r in zen['added']}
    assert new == {25785318, 25783906, 25780700, 25778796, 25777858, 25776799, 25776343}
    assert not zen['removed'] and new.issubset(all_ids) and new.isdisjoint(names)
    assert sum(len(new.intersection(e['versions'])) for e in entries
               if e['latest_version'] == 25785318) == 6
    branches = port['github']
    assert len(branches) == 7 and branches['HDblast']['new_commits'] == 14
    assert len(branches['HDblast']['selected_files']) == 11
    assert branches['Unified-Theory-of-Everything']['new_commits'] == 2
    assert {r for r, v in branches.items() if v['base'] != v['head']} == {
        'HDblast', 'Unified-Theory-of-Everything'}
    assert sum(len(v.get('selected_files', [])) for v in branches.values()) == 16
    assert len(port['websites']) == 4
    for repo in branches.values():
        assert (repo['base'] == repo['head']) == (repo['new_commits'] == 0)
        assert all(re.fullmatch('[0-9a-f]{40}', r['sha']) for r in repo.get('selected_files', []))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for this check')
    projection()
    inventory()
    print('Transverse stress projection and offline inventory passed.')
