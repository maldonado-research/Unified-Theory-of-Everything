"""Refine gravitational characteristics, sheet motion and wall solve together."""
from measure import calculate, np, norm
from pathlib import Path

if __name__=='__main__':
    saved = np.genfromtxt(Path(__file__).with_name('response.csv'),names=True,delimiter=',')
    grids = [calculate(n,nt,profiles=('middle',))[0] if n!=800 else saved
             for n,nt in [(200,80),(400,160),(800,320),(1600,640)]]
    for key in grids[0]:
        if key=='proper_time':
            continue
        y = [g[key] for g in grids]
        changes = np.array([norm(b[::2]-a) for a,b in zip(y,y[1:])])/norm(y[-1])
        print(key,'relative sup changes',changes,'final',y[-1][-1])
        ratio = changes[:-1]/changes[1:]
        assert min(ratio)>3.8 and max(ratio)<4.2
        assert max(changes[-1:])<1.e-4
