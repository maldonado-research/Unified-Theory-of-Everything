"""Compare paired differences, and check for the effect of grid refinement."""
from memory import HERE, json, np

data = json.loads((HERE/'REFERENCE.json').read_text())
prior = json.loads((HERE.parent/'return_wave/RETURN.json').read_text())
assert len(data)==6
for ell in (2,12,20,48):
    echo,exit_ratio,absolute = [],[],[]
    for row in data:
        v,d = [x for x in row['waves'] if x['ell']==ell]
        assert v['control'] and not d['control']
        assert v['release']==d['release']
        echo.append(1.e6*(d['acceleration']/v['acceleration']-1))
        absolute.append(d['acceleration'])
        if row['n']==16384:
            finite = np.array(d['release'])
        else:
            exit_ratio.append(100*(finite/d['release']-1))
    echo = np.reshape(echo,(3,2))
    step = abs(np.diff(echo,axis=0))
    delta = np.array(exit_ratio)
    assert np.all((-9<echo)&(echo<-2)) and np.all(step[1]<step[0])
    assert np.max(step[1])<0.0004 and np.max(abs(echo[:,0]-echo[:,1]))<0.00001
    assert np.max(abs(np.diff(delta,axis=0)))<0.00001
    assert np.all((-3<delta[:,0])&(delta[:,0]<-2.5))
    assert np.all((-4.3<delta[:,1])&(delta[:,1]<-4.2))
    a,b = [x['acceleration'] for x in prior[-8:] if x['ell']==ell]
    assert abs(1.e6*(b/a-1)-echo[-1,1])<0.001
    print('degree',ell,'echo ppm, columns finite and exponential',echo.tolist(),
          'absolute dust accelerations',absolute,'exit %',delta.tolist())
