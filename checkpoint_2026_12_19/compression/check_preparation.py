"""Exact tests of mixed preparations on two sampled tables and a grid mismatch test."""
import csv
from io import StringIO
from math import gcd, lcm
from pathlib import Path

from sympy import Matrix, Rational, eye, ones
from measure import calculate, export

TIMES = [174, 228, 267, 296, 314, 320]
PROFILES = ('outer', 'middle', 'inner')
T = eye(3).row_join(eye(3))


def table(stream):
    data = list(csv.DictReader(stream))
    assert len(data) == 321
    assert all(abs(float(row['proper_time']) - j * 2.5e-6) < 1e-17 for j, row in enumerate(data))
    return Matrix([[Rational(row[mode + '_' + p + '_expansion'])
                    for mode in ('prepared', 'fixed') for p in PROFILES] for row in data])


def check_triples(A):
    """No three nonzero rows of F-P are dependent. Use exact integer directions."""
    assert A[0, :] == Matrix.zeros(1, 6)
    points = []
    for row in (A[1:, 3:] - A[1:, :3]).tolist():
        scale = lcm(*(int(r.q) for r in row))
        a, b, c = (int(r * scale) for r in row)
        assert a
        points.append((a, b, c))
    # At each point (b/a, c/a), reduce directions to all later points up to sign.
    # A repeated direction would give a collinear triple.
    for i, (a, b, c) in enumerate(points):
        seen = set()
        for d, e, f in points[i + 1:]:
            u, v = a*e - b*d, a*f - c*d
            h = gcd(u, v)
            assert h
            if u < 0 or (u == 0 and v < 0):
                h = -h
            direction = (u // h, v // h)
            assert direction not in seen
            seen.add(direction)


def twins(d):
    x = d.applyfunc(lambda z: max(z, 0))
    y = x - d
    assert min(x) >= 0 and min(y) >= 0
    assert max(T * (x + y)) <= 1
    return x, y


def certificate(A):
    check_triples(A)
    I = [253, 304, 320]
    u = Matrix([Rational(2, 5), -1, Rational(2, 5)])
    b = -A[I, 3:].inv() * A[I, :3] * u
    assert b[1] < 0
    x, y = twins(u.col_join(b) / (1-b[1]))
    assert (T*x)[1] == 0 and (T*y)[1] == 1
    assert A[I, :]*x == A[I, :]*y and A*x != A*y
    print('Three-row cancellation', list(map(float, b)))

    peak = max(abs(A[:, :3]))
    M = A / (3*peak)
    W = M[TIMES, :].inv()
    V = T*W
    gain = abs(V)*ones(6, 1)
    g = max(gain)
    v = W*Matrix([-1, 1, -1, 1, -1, 1])
    residual = M*v
    assert max(abs(residual)) == 1
    assert [i for i, z in enumerate(residual) if abs(z) == 1] == TIMES
    assert max(T*abs(v)) == (T*v)[2] == g
    x, y = twins(v/g)
    assert max(abs(T*(x-y))) == 1 and max(abs(M*(x-y))) == 1/g
    print('Gains', list(map(float, gain)), 'absolute error per percentage point', float(peak/(100*g)))
    return V/(3*peak), g


def main():
    with Path(__file__).with_name('response.csv').open() as stream:
        A = table(stream)
    U, g = certificate(A)
    assert 746270 < g < 746271 and U*A[TIMES, :] == T

    rows, _ = calculate(1600, 640)
    stream = StringIO()
    export({k: col[::2] for k, col in rows.items()}, stream)
    stream.seek(0)
    fine = table(stream)
    _, h = certificate(fine)
    assert 746230 < h < 746250
    # Fixed-label matter in the outer population, all other matter soft.
    estimate = U*fine[TIMES, 3]
    print('Unclipped totals, refined data with archived inverse', list(map(float, estimate)))
    assert estimate[0] < -4*10**7 and estimate[2] > 4*10**7


if __name__ == '__main__':
    main()
