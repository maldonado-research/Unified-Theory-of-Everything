"""Clock tangent, Stieltjes cancellations and pre-turn kernel estimates."""
from fractions import Fraction as F

import numpy as np
from scipy.integrate import solve_ivp
from sympy import Matrix, cancel, cos, diff, expand, sin, symbols

if not __debug__:
    raise RuntimeError("Enable scientific assertions")


def check_tangent():
    c, A, N, g, gp, u, chi, s, H, ud = symbols("c A N g gp u chi s H ud")
    z, w, l, Y, pi, y, p = symbols("zeta omega lambda Y pi y p")
    b = A+N/3
    f = c*g*u
    df = c*(g*s+gp*chi*u)-f*N/3
    fp = c*c*(H*g*u+gp*u*u+g*ud)
    assert expand(df+b*f-c*(g*(s+A*u)+gp*u*chi)) == 0

    # Time shift by T, starting at zero.
    T, Td = symbols("T Td")
    gauge = {A:A-Td, N:N+3*H*T, s:s-ud*T, chi:chi-u*T, z:z-T/c}
    assert expand(b.xreplace(gauge)-b+Td-H*T) == 0
    assert expand((df-z*fp).xreplace(gauge)-(df-z*fp)) == 0
    assert expand((df-z*fp).xreplace({s:s-ud*T, chi:chi-u*T, z:z-T/c})-(df-z*fp)) != 0
    I = Matrix([[0,-1],[1,0]])
    W, dW = Matrix([Y,pi]), Matrix([y,p])
    e = Matrix([1,0])
    Wp = w*I*W+l*f*e
    Wpp = w*I*Wp+l*fp*e
    dWp = w*I*(dW+b*W)+l*(df+b*f)*e
    test = dWp-b*Wp-z*Wpp-w*I*(dW-z*Wp)-l*(df-z*fp)*e
    assert all(expand(v)==0 for v in test)
    assert expand(W.dot(dWp)+Wp.dot(dW)-l*((df+b*f)*Y+f*y)) == 0
    Z, Zp, R, rate = symbols("Z Zp R Lambda")
    # Exponential tangent with R=K*(df-z fp), Zp=K*f'.
    direct = rate*(df+b*f-R-z*Zp-b*Z)
    via_clock = rate*(df-z*fp-R)+b*Zp+z*rate*(fp-Zp)
    assert expand((via_clock-direct).subs(Zp,rate*(f-Z))) == 0


def forced_modes():
    # Independent finite-mode integration with a continuous drive and
    # piecewise slope, a discontinuous variation, and a varying clock.
    freq = np.array([.48,3.,12.,51.])
    weight = np.array([.15,.75,.30,.10])
    root = np.sqrt(weight)
    samples = [0.,.23,.6,.87]
    join = .6
    def simulate(eps, tangent):
        def rhs(t,y):
            W = y.reshape(-1,len(freq))
            Y,P = W[:2]
            f = t*(1-t)+.35*max(0.,t-join)
            fp = 1-2*t+.35*branch
            v = t*t+.2*branch
            z = .3*t+.2*t*t
            b = .3+.4*t
            beta = 1+eps*b
            rows = [beta*(-freq*P+root*(f+eps*v)), beta*freq*Y]
            if tangent:
                # The next two pairs are driven at the unvaried clock.
                E,G,D,F0 = W[2:]
                rows.extend([-freq*G+root*(v-z*fp),freq*E,
                             -freq*F0+root*fp,freq*D])
            return np.stack(rows).ravel()
        y = np.zeros((6 if tangent else 2)*len(freq))
        out = []
        for a,end in zip(samples,samples[1:]):
            branch = int(a >= join)
            sol = solve_ivp(rhs,(a,end),y,method="DOP853",rtol=5.e-13,atol=1.e-15)
            assert sol.success
            y = sol.y[:,-1]
            W = y.reshape(-1,len(freq))
            if tangent:
                z = .3*end+.2*end*end
                dW = W[2:4]+z*W[4:]
                out.append([root@dW[0],(W[:2]*dW).sum()])
            else:
                out.append([root@W[0],(W*W).sum()/2])
        return np.array(out)
    result = simulate(0.,True)
    eps = .00002
    difference = (simulate(eps,False)-simulate(-eps,False))/(2*eps)
    np.testing.assert_allclose(result,difference,atol=3.e-10,rtol=2.e-8)
    print("Clock and energy centered difference, largest absolute error",
          np.max(np.abs(result-difference)))


def check_primitives():
    w, t, z = symbols("omega t z",positive=True)
    P = (1-cos(w*z))/w**2
    assert diff(P,z,2)==cos(w*z)
    assert expand(diff(P,w)-z*sin(w*z)/w**2+2*(1-cos(w*z))/w**3)==0
    # Piecewise affine h = a+b*x + jump*1_{x>=s}. Integrate twice
    # against cos by testing each of the three basis elements.
    a,b,j,s = symbols("a b j s")
    prim = lambda q: (1-cos(w*q))/w**2
    twice = a*prim(t)+b*(t/w**2-sin(w*t)/w**3)+j*prim(t-s)
    convolution = a*sin(w*t)/w+b*prim(t)+j*sin(w*(t-s))/w
    assert expand(diff(twice,t)-convolution)==0
    assert expand(diff(twice,t,2)+w*w*twice-a-b*t-j)==0
    assert cancel((twice.subs(t,s)-twice.subs({t:s,j:0})))==0
    # Double primitive of D under normalization z=eta/B.
    B = symbols("B", positive=True)
    assert expand(diff(prim(B*z)/B,z,2)-B*cos(w*B*z))==0


def check_bounds():
    T,L,n,pi = F("6.006"),F("4.2"),16384,F("3.14")
    assert F("4.05")*F("4.7")/F("4.542") < L
    # e > 2.7 by the positive series, geometric ratio < 1/2.
    assert sum(F(1,i) for i in (1,1,2,6,24)) > F("2.7")
    assert (F("5.994")-L)*100 > 179
    alias = 2*L**2*100/F("2.7")**179
    tail = 100**2*T**3/(6*pi**4*n**3)
    assert alias < F("1e-72") and alias+tail < F("8.45e-10")
    shift = F("1e-8")
    assert pi/T-shift > F(".5")
    assert T/2 == F("3.003")
    cost = shift*(10+L)*(T/2)/(1-2*shift)**2
    assert cost+tail+alias < F("4.3e-7")
    print("Kernel primitive bounds",float(tail),float(alias),float(cost))


if __name__=="__main__":
    check_tangent()
    check_primitives()
    check_bounds()
    forced_modes()
    print("Clock, work, modal and integrated defect checks passed")
