"""Six terms of the coupled calculation versus the static generator."""
from math import factorial
import numpy as np
from limits import star
from summary import rows, centers, zeros, normalized, values, predict, intercept, delays
import orders


def check():
    data=rows('orders.csv')
    assert len(data)==2*len(list(orders.grid()))
    for x in (centers[1],*zeros):
        a,J,H,_=predict(x)
        alpha=-1.5*np.sqrt(star()(x)[0])
        expected=x*a+2*np.arange(6)*H/J
        scale=max(abs(expected))
        for res in (12,20):
            seq=intercept(normalized(data,x,res,J))
            error=np.max(abs(seq-expected))/scale
            second=np.max(abs(np.diff(seq,n=2,axis=1)))/scale
            ref=[]
            for k in range(1,7):
                target=alpha*2*(-J)**k/(factorial(k+2)*factorial(k))
                ref.extend(abs(intercept(values(data,x,res,'R'+str(k)))/target-1))
            print('Location, grid, line error, second difference, reference error',
                  f'{x:.9f}',res,*[format(v,'.4g') for v in (error,second,max(ref))])
            if res==20:
                assert error<7.e-5 and second<1.e-4 and max(ref)<1.e-4
            else:
                assert error<.002 and max(ref)<.002
        for r in data:
            if r['x']==x:
                assert np.isclose(r['first'],r['F1'],rtol=2e-11,atol=1e-25)
                total=sum(r['F'+str(k)]*r['D']**(k-1) for k in range(1,7))
                assert abs(total-r['full'])<1.e-20


if __name__=='__main__':
    check()
