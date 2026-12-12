"""Symbolic and rational comparisons for the return under staged damping."""
from fractions import Fraction as Q
from sympy import diff, expand, symbols


def check():
    z, H, mu, D, u, R, m2, r = symbols('z H mu D u R m2 r')
    V = m2*D**2/2
    e = V + u**2/2 + R
    W = 3*u**2 + 4*R
    H2 = e*(2+e) + mu*z**2 - z
    dH = z - 2*mu*z**2 - (1+e)*W
    flow = {z: -2*H*z, D: -u, u: m2*D-(8+3*H)*u, R: 8*u**2-4*H*R}

    def dt(f):
        return expand(sum(diff(f, q)*v for q, v in flow.items()))

    assert expand(dt(e)+H*W) == 0
    assert expand(dt(u/D).subs(u, r*D)-m2+(8+3*H)*r-r**2) == 0
    assert expand(2*H2+dH+z-(1+e)*(4*V-u**2)+2*e**2) == 0
    assert expand(dt(W)-2*u*(3*m2*D-8*u)+H*(18*u**2+16*R)) == 0
    assert expand(dt(dH).subs(H, 0)+(1+e)*2*u*(3*m2*D-8*u)) == 0

    m, peak, ceiling = Q('.0025'), Q('.01272'), Q('.016')
    v, speed = Q('.01'), Q('.18')
    assert Q('4.56')**2 > 2*Q('9.402')
    assert Q('3.18')**2 < 2*peak/m < Q('3.19')**2
    assert Q('3.19')+Q('.001215') < Q('3.2')
    assert Q('3.18')-Q('.162')*Q('.029')-5*Q('.028') > 3
    assert Q('.028')/3 < v and m-8*v+v*v < 0
    assert ceiling*(2+ceiling) < speed**2

    # Exponential comparisons at s=1, using exp(1)>5/2.
    lam, k = Q('.00029'), Q('.322')
    assert m/(8+3*speed)*(1-Q(2, 5)**8) > lam
    assert m/(8-v)+v*Q(2, 5)**7 < Q('.0004')
    assert 8*(1+ceiling)*peak < k*k
    assert Q('4.7')**2/(1-2*speed) < 35
    assert 35*(2*speed+k) < 24
    B = k/lam
    # 1+12 exp(B) < 13 exp(B) < exp(1113).
    assert 1113-B > Q('2.65')
    assert Q('2.7')**2*(1+Q('.65')+Q('.65')**2/2) > 13
    # y_max / a_b² < 9 exp(2B), log(3) < 1.5.
    assert 35+144 < 9*Q('4.56')**2
    assert B+Q('1.5') < 1112 and 1+Q('1.5')+Q('1.5')**2/2 > 3

    cap = Q('.0005')
    assert m-(8-3*Q('.5'))*cap+cap**2 < 0
    assert 8*cap < 3*m
    assert Q('.11')*(2+Q('.11')) < Q('.25')
    assert Q('.11')-peak-(cap*Q('3.2'))**2/2 > Q('.09') > 1/(2*Q('9.391'))
    print('Staged return, expansion e-fold upper 1112, downward crossing and contraction bounds verified')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    check()
