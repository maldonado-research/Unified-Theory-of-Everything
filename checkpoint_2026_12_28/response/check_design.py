"""Exact minimax discrimination on the saved decimal traces, including nuisance drift."""
import csv
from pathlib import Path
from sympy import Matrix, Rational as Q, ones, zeros

HERE = Path(__file__).resolve().parent
# Rows, active signed columns, optimal margin in ppm (within 1e-6 ppm).
THREE = [0,1,2,3,4,5]
EXTRA = [0,2,6,4,5,7]
DESIGNS = [
    (3,0,[46,59,68,75,79,80],THREE,'0.964002'),
    (3,1,[0,48,60,69,75,79,80],THREE,'0.780456'),
    (3,2,[0,32,49,60,69,75,79,80],THREE,'0.672463'),
    (4,0,[53,63,70,76,79,80],EXTRA,'0.044335'),
    (4,2,[0,41,54,63,70,76,79,80],EXTRA,'0.042139'),
]


def table():
    with (HERE/'tide.csv').open() as f:
        rows = list(csv.reader(f))
    data = Matrix([[Q(x) for x in row] for row in rows[1:]])
    assert data.shape == (81,9)
    assert max(abs(data[:,0]-Matrix([Q(i,80) for i in range(81)]))) < Q('1e-15')
    M = data[:,1:]
    assert min(M[1:,:]-M[:-1,:]) > 0 and max(abs(M[0,:]))==0
    return M


def normalized(M):
    return Matrix.hstack(*[
        (1 if j in (0,1,2,6) else -1)*M[:,j]/M[-1,j] for j in range(M.cols)])


def certify(A,n,d,idx,cols,target):
    # Baseline offset and slope use programmed dimensionless times i/80.
    B = Matrix(81,d,lambda i,j: Q(int(i),80)**int(j))
    H = A[:,cols].row_join(B)
    inv = H[idx,:].inv()
    goal = ones(6,1).col_join(zeros(d,1))
    weights = inv.T*goal
    assert all(weights)
    g = 1/sum(abs(weights))
    weights *= g
    full = zeros(81,1)
    for i,w in zip(idx,weights,strict=True):
        full[i]=w
    assert sum(abs(full))==1 and B.T*full==zeros(d,1)
    dots = A.T*full
    assert min(dots[:2*n])==g
    assert {i for i in range(2*n) if dots[i]==g}==set(cols)
    if n==3:
        assert dots[6]<0  # omitted instantaneous profile has the wrong sign
    # Construct the pair with the smallest possible distance in peak units.
    p = g*inv*weights.applyfunc(lambda w: 1 if w>0 else -1)
    assert min(p[:6])>0 and sum(p[:6])==1
    distance = abs(H*p)
    assert max(distance)==g
    assert [i for i,v in enumerate(distance) if v==g]==idx
    assert abs(10**6*g-Q(target))<Q('0.000001')
    return full,g,p


def collapse(M):
    # Previous three times. Use physical mass coefficients, without column rescaling.
    I = [64,76,80]
    b = Matrix([Q(1,50),Q(1,4),Q(1,2)])
    a = M[I,:3].inv()*M[I,3:6]*b
    assert 0<min(a) and max(a)<1 and a!=b
    diff = M[:,:3]*a-M[:,3:6]*b
    assert all(diff[i]==0 for i in I)
    assert max(abs(diff))>0
    print('Same three readings. Instantaneous fractions',list(map(float,a)))


if __name__=='__main__':
    M=table()
    collapse(M)
    A=normalized(M)
    for design in DESIGNS:
        w,g,p=certify(A,*design)
        print(design[:3],float(g)*1e6,'ppm',list(map(float,w[design[2],:])))
