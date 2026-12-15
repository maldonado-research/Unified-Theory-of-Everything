"""Repeat the core-to-receiver calculation at two other angular degrees."""
from transport import Receiver, Transfer, reference

if not __debug__:
    raise RuntimeError('Enable checks')

for ell, expected, peak in [(2,97.2749,7.9552e-7),(48,.000288407,.000196303)]:
    previous = None
    for n in (200,400,800):
        transfer = Transfer(Receiver(ell,.025,n))
        data, info = transfer.inverse()
        assert abs(info['minimum']/expected-1)<.00003
        assert info['conservation']<1.e-10 and info['excess']>0
        print(ell,n,'minimum',info['minimum'])
        if n<=400:
            result = transfer.forward(data)
            assert abs(result['quiet_peak']/peak-1)<.00001
            assert result['arrival_error'] < .72/n**2
            err = result['rate_error']
            print(ell,n,'residual',err)
            if previous is not None:
                assert 3.98<previous/err<4.02 and 6.7e-6<err<6.8e-6
            else:
                reversed_rate = transfer.forward((data[0],-data[1]))['rate_error']
                assert .9999<reversed_rate<1.0001
                print(ell,n,'reversed velocity',reversed_rate)
                info['reversed_velocity'] = reversed_rate
            info.update(result)
            previous = err
        reference(ell,n,info)
