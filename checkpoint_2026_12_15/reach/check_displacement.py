"""Norm and leakage constants in DISPLACEMENT.md, plus finite examples."""
from fractions import Fraction as Q
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

N = 16384
spacing_min = 2*Q('3.14')/Q('6.006')
assert spacing_min > Q('1.04')
h = Q(1,600)
assert Q('2.87')-72*h == Q('5.5')/2
assert Q('2.87')+72*h == Q('2.99') < Q('5.994')/2
assert 1/(2*h)==300
assert Q(2,72)*Q(600,2047)**72 < Q('1e-39')
step = Q('3.003e-8')
q = Q('.0000055')
assert 2*N*step**2 < q**2
assert 2048*8 == N and 2*2048 == 64**2
assert Q('1e-39')*(1 + 2*64/(1-q)) + step*64*q**7 < Q('1e-36')

# The weighted coefficient norm.
assert Q('6.006')/(4*(1-Q('1e-8'))) < Q('1.502')
omega_max = (2*N-1)*Q('3.142')/Q('5.994')
assert (1-Q('1e-8'))*40000/(Q('6.006')*(omega_max**2+10000)) > Q('.0047')**2
assert Q('1.502')*(2+1200/(Q('5.994')*10000)) < Q('1.743')**2
assert 2*(step*64/(Q('.0047')*(1-q)))**2 < Q('.0006')**2
assert Q('1.743')+Q('.0006') < Q('1.75')

# Consequences at the target.
assert Q('2.82')**2 < 8
assert Q('.0012')+Q('2.82')*Q('.00065')*Q('.88') > Q('.00281')
assert (Q('.00281')-Q('1e-36')*10**31)**2/(2*Q('1.75')**2) > Q('1.27e-6')
assert Q('2.82')**2 < Q('2.828')**2 < 8
assert Q('.0012')+Q('2.828')*(Q('.006')-Q('.00123')) > Q('.01465')
assert (Q('.01465')-Q('1e-36')*10**31)**2/(2*Q('1.75')**2) > Q('3.49e-5')
assert Q('.00562') > 2*Q('1e-36')*10**31
assert 2*Q('2.82')*Q('.024')-2*Q('1e-36')*10**32 > Q('1.75')*Q('.077')

# Illustrative detuning, first polynomial only and a discontinuous input.
# No numerical claim about the much smaller analytically estimated remainder.
for T in (5.994, 6., 6.006):
    nu = (np.arange(N)*2+1)*np.pi/T
    signs = 1-2*(np.arange(N)%2)
    freq = nu+1.e-8*signs
    w = 40000*(1-1.e-8*signs)/(T*(nu**2+10000))
    k = nu[:2048]
    b = 4*np.sin(2.87*k)/(T*k)*np.sinc(k/(600*np.pi))**72
    norm = np.sqrt(np.sum(b*b/w[:len(b)]))
    assert np.sum(abs(b)) < 64 and norm < 1.743
    # h=+1 on [0,4] and -1 on [4,5.5], in the backward lag convention.
    moments = (2*np.expm1(4j*freq)-np.expm1(5.5j*freq))/(1j*freq)
    energy = np.sum(w*abs(moments)**2)/2
    value = b@(moments*np.exp(-2.75j*freq)).real[:len(b)]
    assert abs(value-2.5) < 5.5*3.003e-8*64
    assert 2.5 < 1.75*np.sqrt(2*energy)
    print("T, first norm, first displacement estimate, energy", T, norm, value, energy)
print("Window, tails, weighted norm and target bounds passed")
