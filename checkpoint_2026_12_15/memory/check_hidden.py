"""Two opposite preparations of the finite reservoir. See HIDDEN.md."""
from fractions import Fraction as Q

import numpy as np
import sympy as s

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


# On [0,3], with theta=pi*y/6, the pulse template is a cosine polynomial.
c = [Q(a,1024) for a in (35,105,-105,-147,63,77,-13,-15)]
k = list(range(1,16,2))
x = s.symbols("x")
h = 16*x**7*(1-x*x)**3*(15*x*x-8)
assert s.expand(h - sum(a*s.chebyshevt(j,x) for j,a in zip(k,c))) == 0
assert sum((-1)**i*a/j for i,(j,a) in enumerate(zip(k,c))) == 0
assert sum(c) == 0
assert h.subs(x,1)==0 and h.subs(x,0)==0
theta = s.symbols('theta')
wave = h.subs(x,s.cos(s.pi*theta/6))
assert s.simplify(wave.subs(theta,1)) == 351*s.sqrt(3)/2048
assert s.simplify(wave.diff(theta).subs(theta,1)) == 477*s.pi/4096
# Integrating h'' against cos(omega*(tau+y)) twice multiplies the
# pulse coefficient by 1+omega^2/100^2. This cancels the denominator.
omega,T = s.symbols('omega T',positive=True)
assert s.cancel(4*100**2/(T*(omega**2+100**2))*(1+omega**2/100**2)-4/T)==0

N = 16384
pi_hi = Q(22,7)
def moment(power):
    return sum(abs(a)*j**power for a,j in zip(c,k))


# Bound the unperturbed force and its first clock derivative by integrating
# the compact pulse six times by parts before summing the omitted terms.
Tlo,Thi = Q('5.994'),Q('6.006')
B = moment(6)
error = 12/Tlo*(Thi/6)**6*B/(320*N**5)
slope_error = 12/Tlo*(Thi/6)**6*B*pi_hi/Tlo/(128*N**4)
assert error < Q('2.3e-18') and slope_error < Q('4.8e-14')
lip = pi_hi/6*moment(1)
area = 3*(moment(0)+(pi_hi/600)**2*moment(2))
assert lip < Q('1.9') and area < Q('1.65')
assert Q('1.732')**2 < 3
peak = 2*351*Q('1.732')/2048
# The sum of the original weights is <=100, use a relaxed 101 here.
def shift(tau):
    return Q('1e-8')*101*area*(1+3+tau)
assert error+shift(3) < Q('0.000012')
assert peak-2*lip*Q('.006')-error-shift(5) > Q('0.57')
assert peak-error > Q('.593')

# Move the derivative onto the drive before perturbing the frequencies.
deriv_area = 3*(lip + (pi_hi/6)**3*moment(3)/100**2)
curvature = (pi_hi/6)**2*moment(2)
assert deriv_area < Q('5.71') and curvature < Q('8.26')
cost = 101*Q('5.71')*Q('1e-8')*9 + 2*Q('8.26')*Q('.006')
assert 477*Q('3.1415')/2048 - cost - slope_error > Q('.63')

# Parseval with the full half-integer Fourier basis on [0,T].
e0 = Q(3,2)*sum(a*a for a in c)
e2 = Q(3,2)*sum((a*j)**2 for a,j in zip(c,k))/600**2
assert e0 == Q(20691,262144) and e2 == Q(851,83886080)
def tail(p):
    return Q(1,2**p*(p-1)*N**(p-1))
energy_tail = 18*B**2/Tlo*(Thi/6)**12*(tail(12)+(pi_hi/(100*Tlo))**2*tail(10))
assert energy_tail < Q('1.9e-35')
energy_exact = float(e0)+float(e2)*np.pi**2

# Direct independent finite-mode check. Integrate cos(j*pi*y/6) times
# exp(i*k*pi*y/6) analytically, including the resonant half-interval.
def demo(n):
    a = np.array(c,dtype=float)
    p = np.pi/6
    j = np.array(k)
    b = np.arange(1,2*n,2)
    def integral(m):
        value = np.zeros(m.shape,dtype=complex)
        value[m==0] = 3.
        active = m%4==2
        value[active] = 2j/(m[active]*p)
        return value
    transformed = (integral(b[:,None]+j)+integral(b[:,None]-j)) @ (a*(1+(j*p/100)**2))/2
    weight = (4/6)/(1+(b*p/100)**2)
    energy = .5*np.dot(weight,abs(transformed)**2)
    assert energy>0
    assert abs(np.dot(weight,transformed.real))<1e-14
    def force(t):
        spectral = weight*transformed*np.exp(1j*b*p*t)
        return np.array([sum(spectral.real), -np.dot(b*p,spectral.imag)])
    print(n,'energy, Z(0), Z(5), Z-prime(5)',energy,force(0)[0],*force(5))
    if n==N:
        assert abs(energy - energy_exact) < 1.e-14
        assert max(abs(force(2)))<1e-11
        np.testing.assert_allclose(force(5),[-351*np.sqrt(3)/1024,477*np.pi/2048],
                                   atol=1e-11,rtol=0)


demo(8)
demo(N)
print('PASS pulse cancellation, finite return, clock response and detuning bounds')


def rotations(M):
    # Collapse M repeated Simpson panels analytically, separately for
    # each exponential in the prescribed trigonometric polynomial.
    from memory import panel,spectrum
    z,w = spectrum(N)
    h = 3/M
    p = panel(h,z,w)
    bins = np.arange(1,2*N,2)
    signal = np.zeros(N,complex)
    for b,j in zip(c,k):
        for sign in (-1,1):
            y = sign*j*np.pi/6
            f = float(b)/2*(1+(y/100)**2)
            cycles = (bins+sign*j)//2
            geometric = np.zeros(N,complex)
            odd = cycles%2==1
            geometric[odd] = -2/np.expm1(1j*np.pi*cycles[odd]/M)
            geometric[cycles%(2*M)==0] = M
            phase = np.exp(1j*y*h/2)
            signal += f*h/6*(1+4*p.half*phase+p.full*phase**2)*geometric
    # Rotation through exactly five more units without a drive.
    value = w*signal*np.exp(z*5)
    errors = np.abs([np.real(w@signal),value.sum().real+351*np.sqrt(3)/1024,
                     (z@value).real-477*np.pi/2048,
                     .5*np.dot(w,abs(signal)**2)-energy_exact])
    print('panels, abs errors in Z(0), Z(5), slope(5), energy',M,errors)
    return errors


bad = rotations(8000)
assert bad[0]<1.e-12 and .20<bad[2]<.21 and bad[3]<7.e-7
for panels in (18750,37500):
    assert max(rotations(panels))<1.e-11
print('PASS harmonic panels and aliasing control')
