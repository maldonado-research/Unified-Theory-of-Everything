"""Exact rational inequalities for the launch in GEOMETRY.md.

Decimal inputs below define the ideal donor in wave_capture/NUMERICS.md.
No trajectory samples or floating-point eigensolvers enter the checks.
"""
from sympy import Matrix, Rational as Q, eye, linear_eq_to_matrix, symbols, zeros


def positive_definite(matrix):
    assert matrix == matrix.T
    assert all(matrix[:k, :k].det() > 0 for k in range(1, matrix.rows + 1))


def energy_integral():
    omega = Q('1511.7043847258083')
    g = Matrix([Q('66.53692346204019'), Q('116.64192840712242')])
    w = omega * Matrix.diag(1, 4)
    A = zeros(4)
    A[:2, 2:] = w
    A[2:, :2] = -w
    A[2:, 2:] = -g*g.T/2
    # A symmetric Lyapunov matrix with ten independent coefficients.
    ij = [(i, j) for i in range(4) for j in range(i, 4)]
    entries = symbols('p0:10')
    matrix = zeros(4)
    for (i, j), value in zip(ij, entries):
        matrix[i, j] = matrix[j, i] = value
    residual = A.T*matrix + matrix*A + eye(4)
    lhs, rhs = linear_eq_to_matrix([residual[i, j] for i, j in ij], entries)
    P = matrix.subs(dict(zip(entries, lhs.inv()*rhs)))
    assert A.T*P + P*A == -eye(4)
    positive_definite(P)
    positive_definite(Q('.00102')*eye(2) - P[:2, :2])
    # pi < 22/7.
    assert 4*Q(22, 7)/omega < Q('.00832')


def donor():
    e0, a0 = Q('.9781151496823585'), Q('4.7')
    r0 = Q('.999')*a0
    assert Q('.978') < e0 < Q('.98')
    beta0 = a0**2/(4*e0) + e0/r0**2
    # 2 beta_0 / sqrt(1+R_0^2) = L_0 + 1/L_0 on L_0 > 1.
    assert (Q('1.82') + 1/Q('1.82'))**2 < 4*beta0**2/(1+r0**2)
    assert 4*beta0**2/(1+r0**2) < (Q('1.824') + 1/Q('1.824'))**2
    lo, hi = Q('4.68'), Q('4.71')
    dlo, dhi = Q('4.78'), Q('4.82')
    assert dlo**2 < 1+lo**2 and dhi**2 > 1+hi**2
    bottom, top, duration = Q('.895'), Q('1.824'), Q('.00832')
    assert bottom == Q('1.79')/2
    for t in (bottom, top):
        assert dhi*(t+1/t)/2 < Q('5.8')
    assert Q('5.8')/lo + 2*e0/lo**3 < Q('1.3')
    assert Q('1.82')*(1-Q('1.3')*duration) > Q('1.79')
    assert dhi*(bottom-1/bottom)/2 > -Q('.54')
    assert r0-Q('.54')*duration > lo
    # Velocity upper bound with t <= k(1+z).
    k = top/2
    aa = dhi*k*k - 2*Q('3.2')*k
    bb = 2*dhi*k*k - 2*Q('3.2')*k
    cc = dhi*(k*k-1)
    assert aa < 0 and bb**2 < 4*aa*cc
    assert r0 + Q('3.2')*Q('.00102') == Q('4.698564') < hi
    assert dlo*bottom-2*e0/lo**2 > Q('4.18')
    assert 2*e0*(dlo-e0/lo**2) > Q('9.2')
    assert 1 + lo**2 - a0**2/lo**2 > 0


def receiver():
    a0 = Q('4.7')
    r0 = Q('.999')*a0
    tau = Q('.0011')
    assert 0 < a0**2 - tau*tau - tau
    assert 0 < (a0-r0)/(1+r0*r0-a0*a0/r0**2) < tau/a0
    assert a0*a0-tau*tau > Q('4.699999')**2
    assert tau/(a0*a0-tau*tau) < Q('.00005')
    lo, hi = Q('4.699'), Q('4.701')
    h, energy = Q('.017'), Q('.016')
    duration, dose = Q('.01'), Q('.0135')
    assert Q('.00832')*hi*(1+h+energy)/Q('4.18') < duration
    assert (a0**2-Q('9.2'))/(2*lo**4*(1-h)) < dose
    assert dose+6*h*energy*duration < energy
    assert Q('.00005')+dose+duration*(2*a0**2/lo**4+6*(1+energy)*energy) < h
    assert duration/lo**2 < Q('.00046') < h
    assert Q('4.699999')-duration*h*hi > lo > Q('4.698564')
    assert a0+duration*h*hi < hi
    assert 2*Q('11.1') > hi**2
    assert (a0**2-Q('11.1'))/(2*hi**4*(1+h+energy)) > Q('.010')
    assert duration**2*2*energy < Q('.00179')**2
    assert duration/lo < 5


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    energy_integral()
    donor()
    receiver()
    print('All-angle donor and receiver enclosure passed')
