"""Bounds for FILL.md and a check in the actual truncated frequency basis."""
from fractions import Fraction as F

import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

N = 16384
# Elementary bounds on pi suffice here.
p0,p1 = F('3.14'),F('3.142')
# c=(a/4.7) * <shape^(3/4)>^(1/3) / shape^(1/4)
assert (F('4.4259')/F('4.7'))**4*F('.99')/F('1.01')>F('.93')**4
assert (F('4.4261')/F('4.7'))**4*F('1.01')/F('.99')<F('.95')**4
assert F('.93')**4*F('.000504')-F('.00005')>F('.00032')
assert F('.95')**4*F('.000519')-F('.00005')<F('.00038')
assert F('.00005')-F('.000032')>0
# Jensen over signed frequencies and the discarded tail.
d2 = (20*p1)**2
floor = 1/(1+d2/10000)-d2/(((2*N+1)*p0/6)**2)
assert floor>F('.71')
assert F('.00038')<F('.0195')**2
assert F('.00015')<F('.01225')**2
assert (F('.0195')+F('.01225'))**2<F('.038')**2*floor
assert 10/(6*p0)**2<F('.168')**2
assert F('.038')*F('.168')<F('.0064')
s=5*p1/24
assert 16*F('.0023')/(5*p1/6)*(1-s**5)-F('.000016')>F('.012')
assert F('.012')-F('.0064')>F('.0012')+3*F('.00003')
assert 1/(F('.95')**4)>1
print("Lower unit direction energy",float(floor))

# A numerical example of the homogeneous direction only. Orthogonality
# of the five sines converts the vector norm into the time-domain norm.
idx=np.arange(N)
w=(2*idx+1)*np.pi/6
weights=2/(3*(1+w*w/10000))
freq=2*np.pi*np.arange(6,11)
waves=np.sqrt(2)*freq[:,None]*np.exp(.25j*w)*(1-np.exp(1j*w))/(freq[:,None]**2-w*w)
mat=np.vstack([freq, waves.real@weights, waves.imag@(w*weights), waves.real@(w*w*weights)])
mat=mat/np.linalg.norm(mat,axis=1,keepdims=True)
vec=np.linalg.svd(mat,full_matrices=True)[2][-1]
proj=vec@waves
assert np.linalg.norm(mat@vec)<1.e-12
assert abs(freq@vec)<1.e-11
assert max(abs(proj.real@weights),abs(proj.imag@(w*weights)),
           abs(proj.real@(w*w*weights)))<1.e-9
energy=.5*(weights@abs(proj)**2)
assert float(floor)<energy<1
print("Sample unit direction energy",energy)
