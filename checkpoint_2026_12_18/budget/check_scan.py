"""Replay the archived tail sweep. Pass --csv to emit a fresh CSV on stdout."""
from budget import B0, costs, np
import csv
from pathlib import Path
import sys


def sweep():
    for t in [.02,.04,.06,.08,.1,.12,.14,.16,.18,.2,.24,.3,.4,.5,.75,1,1.5]:
        yield costs(t,n=200)[0]


if __name__=='__main__':
    rows = list(sweep())
    if sys.argv[1:]==['--csv']:
        w = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    else:
        assert len(sys.argv)==1
        with Path(__file__).with_name('tails.csv').open() as f:
            saved = list(csv.DictReader(f))
        assert len(saved)==len(rows)
        for a,b in zip(rows,saved):
            assert a.keys()==b.keys()
            for k,v in a.items():
                assert abs(v/float(b[k])-1)<2.e-7,(k,v,b[k])
            print(a['tail'],a['support_lo'],a['clock_lo'],a['clock_hi'])
            assert a['b']==B0 and 1<=a['support_hi']/a['support_lo']<1.00001
            assert 1<a['clock_hi']/a['clock_lo']<1.02
        for key,t in [('support_lo',.10),('support_hi',.10),('clock_lo',.16),('clock_hi',.16)]:
            assert min(rows,key=lambda r:r[key])['tail']==t
