"""Reduce the two data sets. The predictive formulas do not enter the evolution."""
import csv
from math import factorial
from pathlib import Path
import numpy as np

from campaign import centers, zeros, delays
from limits import predict

here=Path(__file__).resolve().parent


def rows(name):
    with (here/name).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def values(data,x,r,key):
    samples=[v[key] for v in data if v['x']==x and v['res']==r and v['ne']==12 and
             v['nm']==12 and v['nl']==6 and v['order']==6 and v['steps']==4 and v['dz']==1/4096]
    return np.array(samples).reshape(len(delays),2)


def intercept(series):
    # Zero-delay value of the quadratic through the shortest three delays.
    return (series[-3]-6*series[-2]+8*series[-1])/3


def normalized(data,x,res,J):
    return np.stack([values(data,x,res,'F'+str(i))*x*factorial(i+3)*factorial(i-1)/
                     (24*(-J)**(i-1)) for i in range(1,7)],axis=-1)


def analyze():
    data=rows('results.csv')
    orders=rows('orders.csv')
    for x in centers+zeros:
        lead,J,H,slope=predict(x)
        fine=values(data,x,24,'full')
        fb=values(data,x,24,'feedback')/np.array(delays)[:,None]
        print('x',x,'target, extrapolated at two stations',lead,*intercept(fine))
        print('feedback slope',slope,*intercept(fb))
        if x in (centers[1],*zeros):
            mid=normalized(orders,x,20,J)
            line=x*lead+2*np.arange(6)*H/J
            print('order 1 to 6 predictions',line)
            print('extrapolated',intercept(mid)[0])
            print('peak normalized error',np.max(abs(intercept(mid)-line))/max(abs(line)))
    print('max constraint residuals per grid, all five locations')
    for r in (8,16,24):
        print(r,*[max(abs(v[k]) for v in data if v['res']==r and v['order']==6)
                  for k in ('constraint','common_constraint')])


if __name__=='__main__':
    analyze()
