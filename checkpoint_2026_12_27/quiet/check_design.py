"""Exact rational witnesses for the archived decimal tables."""
import csv
from pathlib import Path
from sympy import Matrix, Rational, ones

HERE = Path(__file__).parent


def rows(file):
    with (HERE/file).open() as stream:
        reader = csv.reader(stream)
        next(reader)
        return Matrix([[Rational(s) for s in row] for row in reader])


def twins():
    y = rows('signals.csv')
    assert y.shape == (161,19)
    blocks = [y[:,i:i+3] for i in (4,10,16)]
    for block in blocks:
        assert max(abs(block)) == block[-1,0]
    M = Matrix.vstack(*(block/(3*max(abs(block))) for block in blocks))
    ends = M[[160,482],:]
    v = (-ends[:,:2].inv()*ends[:,2]).col_join(Matrix([1]))
    x = v.applyfunc(lambda a: max(a,0))
    b = x-v
    assert max(x)==1 and max(b)<1 and min(b)==0
    assert ends*x==ends*b and abs((x-b)[2])==1
    diff = abs(M*v)
    assert Rational('1.5e-12') < max(diff) < Rational('1.6e-12')
    assert diff[465]==max(diff)
    print('Outer difference one, other differences',list(map(float,v[:2])))
    print('Maximum normalized difference',float(max(diff)),'at row 465')


def inverse():
    table = rows('echo.csv')
    assert table.shape == (81,4)
    raw = table[:,1:]
    M = raw/(3*max(abs(raw)))
    W = M[[64,76,80],:].inv()
    g = abs(W)*ones(3,1)
    v = W*Matrix([-1,1,-1])
    assert abs(v)==g and max(abs(M*v))==1
    assert [i for i,x in enumerate(M*v) if abs(x)==1]==[64,76,80]
    assert 68553 < max(g) < 68554
    print('Return gains',list(map(float,g)))


if __name__=='__main__':
    twins()
    inverse()
