"""Recompute every exported trace and expansion, preserving signed values."""
from measure import calculate, np, norm
from pathlib import Path

if __name__=='__main__':
    stored = np.genfromtxt(Path(__file__).with_name('response.csv'),names=True,delimiter=',')
    rows,ref = calculate()
    assert abs(ref/3.6104628921e-5-1)<1e-9
    assert tuple(rows)==stored.dtype.names and len(rows)==13
    for key,y in rows.items():
        assert len(y)==321 and np.isfinite(y).all()
        err = norm(stored[key]-y)/norm(y)
        assert err<1.e-6,(key,err)
        print(key,'final',y[-1],'relative sup error',err)
        if key.endswith('expansion'):
            assert y[0]==0 and norm(y)==y[-1]
    ratio = rows['fixed_middle_expansion'][-1]/rows['prepared_middle_expansion'][-1]
    print('middle ratio, fixed over prepared',ratio)
    assert 1.618e10<ratio<1.621e10
