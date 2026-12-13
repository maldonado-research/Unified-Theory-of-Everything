"""Check the fixed-history bounds against the HDblast extract in RELATED.json."""
import json
from fractions import Fraction as Q
from pathlib import Path


def main():
    data = json.loads(Path(__file__).with_name('RELATED.json').read_text())
    assert data['site']['sha256'] == data['repositories']['HDblast']['files']['site/index.html']['sha256']
    table = data['table']
    rows = table['turning_rows']
    assert table['row_count'] == 60 and len(rows) == 26
    assert len({(r['test'], r['case']) for r in rows}) == 26
    for row in rows:
        rate, a, rho, duration = [Q(row[s]) for s in ('gamma_min', 'alpha_min', 'rho_min', 't_max')]
        heat = a**4*rho
        assert 0 < a <= 1 and 0 < duration < Q('5.54')
        assert heat > Q('.000322')
        assert rate*heat > Q('.0002899')
        assert rate*heat > duration*Q('.00822')**2
    assert Q('7e-10')/Q('.00822') < Q('8.52e-8')
    print('HDblast work bounds passed for all 26 turning rows.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    main()
