"""Arithmetic for TAIL.md and a numerical front test with the finite oscillator sum."""
from fractions import Fraction as Q
from math import factorial
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_lower(x):
    return sum(x**i/factorial(i) for i in range(41))


n = 16384
lo, hi, pi = map(Q, ('5.994','6.006','3.14'))
length, cut = Q('4.2'), Q('1e-4')
c, cs, h, f, u, g = map(Q, ('.966','4.69','.017','.162','.035','2.83'))
cs /= Q('4.7')
assert Q('4.542')/Q('4.7') > c and c**-2 < Q('1.072')
assert g*g > 8 and cs**-2 < Q('1.0043')
assert 1-cs**2 < Q('.005')
assert Q('4.05')/c < length and Q('2.85')-Q('.044')/c > Q('2.8')
assert Q('2.85')-Q('1.8') == Q('1.05')
assert 100*(lo-length)>179
assert Q(200,2**179) * 30 < Q('1e-45')

# Sine lower bounds. On [0,pi/2] use monotonicity and the alternating series.
for z0,lower in [('.3','.15'),('1.05','.5'),('2.8','.8')]:
    r = min(Q(z0)/hi,1-length/lo)*pi
    assert 0 < r <= pi/2
    assert r-r**3/6+r**5/120-r**7/5040 > Q(lower)
assert exp_lower(Q('11.5')) > (hi/2)**2/(cut*(lo-length))
moments = [Q('.373'),Q('1.086e-5'),Q('4.23e-10')]
absc = [Q('2.28e-5'),Q('1.326e-9'),Q('7.74e-14')]
for p in (0,1,2):
    a = 10000*hi/pi**2 * (hi/(2*pi))**p
    assert a/n**(p+2) < absc[p]
    assert a/((p+1)*n**(p+1)) < moments[p]
    if p == 0:
        continue
    for lower,limits in [(Q('.8'),('8.3e-10','4.85e-14')),
                         (Q('.5'),('1.4e-9','8e-14'))]:
        assert absc[p]/(2*lower)*(1+(p+2)/(n*2*lower)) < Q(limits[p-1])
    assert cut*moments[p]+hi/2*absc[p]*Q('11.5') < Q(('4.8e-8','2.8e-12')[p-1])

# Homogeneous launch variations. V' and V'' here denote field derivatives.
k = Q('1.001')
assert k*f < Q('.163')
assert 1/Q('4.542')**2+2*Q('9.402')/Q('4.542')**4+6*Q('1.016')*Q('.016') < Q('.2')
assert 6*Q('.01272')*Q('.00004')/Q('.0012')**2 == Q('2.12')
assert Q('1.5')*Q('.01272')/Q('.0012') == Q('15.9')
assert k*f/cs**4+3*h*f < Q('.175')
assert 2*f+2*((Q('2.12')+Q('.175'))*Q('.0165')+Q('.175')*Q('.044')) < Q('.416')
us, width = Q('.028'), Q('.00003')
assert Q('.0025')*2*Q('.01272') < Q('.008')**2
assert Q('.008')+3*h*us+g*k*f/cs**4 < Q('.5')
assert Q('.416')+f*(1-cs)+g*Q('.002')+us*(g-1+g*(1-cs)) < Q('.5')
assert us+2*Q('4.05')*(Q('.008')+3*h*u+g*Q('.000162')/c**4) < Q('.112')
assert Q('.5')+g*(Q('.112')+u*(1-c)) < Q('.85')
assert k*Q('.85') < Q('.851')

# Total variation of f' through shoulder exit and on the quadratic branch.
peak = Q('.161')/Q('.0000384')*Q(30,16)
assert Q('.004')/(1-Q('.01')*Q('.0165')) < Q('.00401')
assert 2*(f+Q('.00401'))*cs**-2*(peak+50) < 2640
gp = Q(7,2)/width
assert gp*(2*us**2+2*us*Q('.002')+us**2*Q('.005')) < 198
assert Q('31.8')+Q('.005')*Q('15.9')+g*Q('.016')+Q('.008')*(g-1+Q('.005')*g) < 32
assert 2*(h*Q('.5')+f*(Q('.2')*Q('.044')+h*(1-cs))) < Q('.1')
assert 8*cs**-2*(k*Q('.5')+Q('.163')) < 6
assert 2640+198+32+Q('.1')+6 < 2900
assert g*Q('.008')+2*h*(Q('.85')+2*f)+8*c**-2*(Q('.851')+Q('.163')) < 10

# Uniform late bounds. z=Z/P <=4 by conformal time .41.
assert exp_lower(8*(Q('1.5')*c-Q('.044'))) > 2**15
assert Q('.028')/2**15+Q('.0086')/8 < Q('.001076')
assert Q('.001076')/Q('.8868') < Q('.001214')
assert g*Q('.001214')/c**2 < Q('.0038')
assert 4*Q('.001214')+Q('.000162') < Q('.00502')
assert max(g*Q('.008')+2*h*f+8*Q('.000162')/c**2,8*Q('.00502')/c**2) < Q('.044')
assert absc[0]/Q('.15') + Q(300,2**30) < Q('.00024')
assert Q('.00024')*Q('.85')+k*Q('.044') < Q('.045')
assert (g*(2*h*Q('.008')+Q('.0025')*u)
        +2*((Q('.2')+h*h)*f+h*Q('.044'))
        +8*c**-2*(Q('.045')+2*h*Q('.00502'))) < Q('.5')

# Signed primitive estimates. The derivative tail has no local M_2 term.
d0 = (moments[2]*Q('.044')+2900*Q('4.85e-14')+10*Q('8e-14')+Q('.5')*Q('2.8e-12'))
d1 = 2900*Q('8.3e-10')+10*Q('1.4e-9')+Q('.5')*Q('4.8e-8')
clock = length*d1+2*(Q('1.4e-9')*Q('.85')+Q('4.8e-8')*Q('.044'))
assert d0+Q('1e-45') < Q('1.7e-10')
assert d1+Q('1e-45') < Q('2.5e-6')
assert clock+Q('1e-45') < Q('1.1e-5')
assert Q('1.7e-10')*g/c**4 < Q('5.6e-10')
omega = 2*pi*n/hi
assert Q('.0038') + (2910+Q('.044'))/omega < Q('.174')
assert Q('.174')**2*moments[2]/2+Q('1e-45') < Q('6.5e-12')
print("Pre-return tail bounds before images", *map(float,(d0,d1,clock)))

# Synthetic affine-front test against the full numerical cosine sum.
# A unit ramp has the exact transfer z-(1-exp(-100*z))/100.
for T in (5.994,6.,6.006):
    freqs = (2*np.arange(n)+1)*np.pi/T
    weights = (40000/T)/(freqs**2+10000)
    coeff = 10000*T**3/(4*np.pi**4)
    upper = coeff/(3*n**3)
    lower = coeff/(3*(n+.5)**3)/(1+(100*T/(2*np.pi*(n+.5)))**2)
    for z in (2.8,3.242273,4.2):
        y = np.dot(weights/freqs**2,1-np.cos(freqs*z))
        dy = np.dot(weights/freqs,np.sin(freqs*z))
        discrepancy = z+np.expm1(-100*z)/100-y
        assert lower-5.5e-14 < discrepancy < upper+5.5e-14
        assert abs(dy+np.expm1(-100*z)) < 8.5e-10
print("Ramp and front on three unshifted spectra passed")


# A jump at lag T/5 gives an alternating leading term for N=2^k.
T = 6.
for j in (12,13,14,15):
    count = 2**j
    freqs = (2*np.arange(count)+1)*np.pi/T
    weights = (40000/T)/(freqs**2+10000)
    z = T/5
    # Integral of the infinite train from 0 to z rounds to 1 here.
    asym = 10000*T**3/(12*np.pi**4*count**3)
    actual = (1-np.dot(weights/freqs,np.sin(freqs*z)))/asym
    expected = (3*np.pi/T)*np.cos(2*np.pi*(count%5)/5)/np.sin(np.pi/5)
    assert abs(actual-expected) < .003
    assert actual*(-1)**j > .8
print("Alternating leading response to a fixed synthetic step passed")
