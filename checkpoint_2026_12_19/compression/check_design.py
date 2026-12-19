"""Rational certificate for the saved 321 by 3 response matrix."""
from pathlib import Path
import csv
from fractions import Fraction as Q
from sympy import Matrix, eye, ones, Rational

NODES = {'fixed':[229,297,320], 'prepared':[253,304,320]}
SHAPES = ['outer','middle','inner']
FILE = Path(__file__).with_name('response.csv')


def exact(tag):
    with FILE.open() as stream:
        raw = list(csv.DictReader(stream))
    assert len(raw)==321 and all(abs(float(row['proper_time'])-i*2.5e-6)<1e-17
                                 for i,row in enumerate(raw))
    rows = [[Rational(Q(row[tag+'_'+p+'_expansion'])) for p in SHAPES] for row in raw]
    peak = max(abs(x) for row in rows for x in row)
    M = Matrix(rows)/(3*peak)
    ids = NODES[tag]
    sub = M[ids,:]
    W = sub.inv()
    assert W*sub == eye(3)
    v = W*Matrix([1,-1,1])
    y = M*v
    assert max(map(abs,y))==1
    assert [i for i,val in enumerate(y) if abs(val)==1]==ids
    gain = abs(W)*ones(3,1)
    assert all(abs(v[i])==gain[i] for i in range(3))
    print(tag,'column peak',float(peak),'indices',ids)
    print('absolute gains',list(map(float,gain)),'saturation noise',float(1/(2*max(gain))))
    early = max(abs(M[[160,240,320],:].inv())*ones(3,1))
    print('earlier times max gain',float(early))
    # Two opposite feasible mixtures with one common measured signal.
    for eps in [Q(1,100000),Q(1,1000)]:
        z = min(Rational(eps),1/(2*max(gain)))*v
        assert max(abs(z))<=Q(1,2)
        assert max(abs(M*z))<=eps
        assert max(abs(z))==min(gain[2]*eps,Q(1,2))
    return float(max(gain)),float(early)


if __name__=='__main__':
    a,b = exact('fixed')
    c,d = exact('prepared')
    assert 558<a<559 and 2447<c<2448
    assert 8<b/a<10 and 75<d/c<77
