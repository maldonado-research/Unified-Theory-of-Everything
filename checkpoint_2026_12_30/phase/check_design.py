"""Sharp discrimination threshold with a fitted affine calibration drift."""
import csv
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path


def best_three(stations):
    # inf over lines of max error. Obtain the lower bound from a triple
    # and certify it on the entire table with an attaining affine witness.
    def contrast(i,j,k):
        (_,a,A),(_,b,B),(_,c,C)=stations[i],stations[j],stations[k]
        return (B-((c-b)*A+(b-a)*C)/(c-a))/2

    radius,idx=max((abs(contrast(*t)),t)
                   for t in combinations(range(len(stations)),3))
    i,j,k=idx
    (_,a,A),(_,c,C)=stations[i],stations[k]
    slope=(C-A)/(c-a)
    offset=A-a*slope+contrast(*idx)
    residual=[v-offset-y*slope for x,y,v in stations]
    assert max(map(abs,residual))==radius>0
    assert residual[i]==-residual[j]==residual[k]
    assert all(abs(e/2)<=radius/2 for e in residual)
    return radius/2,[stations[t][0] for t in idx],slope,offset


if __name__=='__main__':
    with Path(__file__).with_name('velocities.csv').open() as f:
        rows=list(csv.DictReader(f))[1:-1]
    stations=[(Q(d['x']),Q(d['y']),Q(d['C'])/8) for d in rows]
    assert len(stations)==39 and all(a[1]<b[1] for a,b in zip(stations,stations[1:]))
    values=[c for _,_,c in stations]
    known=max(map(abs,values))/2
    fixed=(max(values)-min(values))/4
    eta,x,slope,offset=best_three(stations)
    assert 0<eta<fixed<known
    print('Selected x',list(map(float,x)))
    print('Thresholds, known / constant / affine',float(known),float(fixed),float(eta))
    print('Affine witness slope, intercept',float(slope),float(offset))
