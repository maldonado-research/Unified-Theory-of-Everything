"""Inverse, two initial states, and forward convergence for a rounded gate."""
import numpy as np
from transport import Receiver, Transfer, reference

if not __debug__:
    raise RuntimeError('Enable checks')


def check():
    residual = []
    for n in [100,200,400,800]:
        r = Receiver(20,.025,n)
        tr = Transfer(r)
        data, info = tr.inverse()
        assert 4.684 < np.min(np.tan(-r.Ui)) < np.max(np.tan(-r.Ui)) < 4.689
        assert min(r.R)>4.6941 and min(r.V)-max(r.cut)>0
        assert info['grad_error']<5.e-9 and info['trace_error']<4.e-6
        assert info['conservation']<1.e-10
        assert 1.62e-8 < info['excess'] < 1.63e-8
        assert 0.008718 < info['minimum'] < 0.008721
        free = tr.forward(data)
        assert 3.6104e-5 < free['quiet_peak'] < 3.6106e-5
        assert free['cauchy_error']<.24/n**2 and free['arrival_error']<.71/n**2
        residual.append(free['rate_error'])
        print(n, 'fixed extension',info['minimum'],free['rate_error'])
        if n==200:
            wrong = tr.forward((data[0],-data[1]))
            assert .9999 < wrong['rate_error'] < 1.0001
            print(n, 'reversed velocity',wrong['rate_error'])
            info['reversed_velocity'] = wrong['rate_error']
        reference(20,n,dict(info,**free))
        if n>=200:
            opt, cost = tr.optimum()
            assert .00981 < opt[1][0] < .00982 and abs(data[1][0]) < .0001
            gap = abs(cost/info['minimum']-1)
            assert gap < 1.e-9
            weak = tr.forward(opt)
            assert abs(weak['rate_error']/free['rate_error']-1)<.0001
            print(n, 'weak optimizer',gap,weak['rate_error'])
    assert all(3.98<a/b<4.02 for a,b in zip(residual,residual[1:]))
    assert 1.68e-6<residual[-1]<1.69e-6


if __name__=='__main__':
    check()
