"""Replay the 321-sample wall traces, including the small differential signal."""
from pathlib import Path
import numpy as np
from experiment import run, SHAPES
from waves import norm

columns,values = run()
raw = np.genfromtxt(Path(__file__).with_name('waves.csv'),delimiter=',',names=True)
assert tuple(columns)==raw.dtype.names and len(columns)==26
assert np.max(abs(columns['wall_time']-raw['wall_time']))<1.e-18
for key,y in columns.items():
    assert y.shape==(321,) and np.isfinite(y).all()
    assert norm(y-raw[key])<1.e-11
for name,row in zip(SHAPES,values):
    print(name,'ppm fixed, front, scale, rays, shear ppb, linearization and midpoint checks',row)
    assert 885<row[0]<891 and 245<row[1]<250
    assert 1.7<row[2]<21 and .01770<row[3]<.01775
    assert .017<row[4]<.97 and row[5]<.0006 and row[6]<.0001
    for key in ['rays','soft','stiff']:
        delta = columns[name+'_'+key]-columns['empty']
        assert delta[-1]<0 and -delta[-1]>=.99*norm(delta)
    s,f = name+'_soft',name+'_stiff'
    change = columns[f]-columns[s]
    assert change[-1]<0 and norm(change-(raw[f]-raw[s]))<1.e-4*norm(change)
print('rescaled empty peak',norm(columns['empty']))
