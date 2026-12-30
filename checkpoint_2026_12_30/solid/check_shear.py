"""Reproduce the numerical table and test the scalar limits independently of series."""
from pathlib import Path
import numpy as np
from shear import table,fields
from kinetic import shell
from sympy import Rational as R


def run():
    source=Path(__file__).with_name("shear.csv")
    assert source.read_text().splitlines()[0]==','.join(fields)
    baseline=np.loadtxt(source,delimiter=',',skiprows=1)
    x=table()
    assert baseline.shape==x.shape==(33,15)
    np.testing.assert_allclose(x[:,:11],baseline[:,:11],atol=1.e-12,rtol=2.e-11)
    np.testing.assert_allclose(x[:,11:],baseline[:,11:],atol=1.e-20,rtol=1.e-7)
    assert np.max(abs(x[:,13]-(x[:,3]-x[:,4]))) < 2.e-13
    assert np.max(abs(x[:,14]-(x[:,7]-x[:,8]))) < 2.e-13
    assert np.all(abs(x[10::11,13]/x[10::11,11]-1)<.001)
    assert abs(x[-1,14]/x[-1,12]-1)<.002
    assert .67<x[10,14]/x[10,12]<.7
    for ell,r in [(2,R(1)),(5,R(2,3)),(20,R(117,25)),(48,R(1))]:
        f=1+r**2
        s=10**6
        ref=shell(ell,r,s,1,-s,1,-s)
        trans=shell(ell,r,s,1,-s,1,s)
        assert abs(ref*5*r*f**2/(3*r**2+5)+1)<R(1,10000)
        assert abs(trans*r*f+1)<R(1,10**7)
    print('Transfer table, tiny differences and exact scalar jet limits checked.')


if __name__=='__main__':
    run()
