"""Verify the pressure-compatible impulse test and published interval margins."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import cancel, exp, integrate, symbols

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

# Response, work and the per-filter deficit.
v, z, k, P, p, lam, t, T = symbols("v z k P p lam t T", positive=True)
dP = k*(v-P/z)
assert cancel(P*dP/k + P**2/z - P*v) == 0
dp = lam*(v-p)
assert cancel(v**2-v*p - ((v-p)**2+p*dp/lam)) == 0
assert cancel(v**2 - ((v-p)**2+2*p*dp/lam+p**2)) == 0
assert integrate(lam**2*t,(t,0,T)) == lam**2*T**2/2

# Verify the uniform early and late inequalities without floating point.
here = Path(__file__).resolve().parent
data = json.loads((here/'RELATED.json').read_text())
assert sha256((here.parent/'response'/'RELATED.json').read_bytes()).hexdigest()==data['baseline_sha256']
assert data['site']['sha256']==data['hdblast']['site/index.html']['sha256']
rows = data['short_channel_rows']
assert len(rows)==len({(r['test'], r['case'], r['channel']) for r in rows})==32
assert data['events']==48 and data['samples']==240
for r in rows:
    assert Q(r['D'])==2 and Q(r['s_min'])>Q('2.25')
    assert Q('.99')<=Q(r['z_min'])<=Q(r['z_max'])<=Q('1.01')
    assert Q('.000166')<=Q(r['E_min'])<=Q(r['E_max'])<=Q('.000187')
    assert Q(r['phi_min'])>=Q('.004463')
    assert (r['channel'],r['outcome']) in {('fixed','turn'),('free','blocked')}
assert sum(r['channel']=='fixed' for r in rows)==16
T0 = B = Q(1,4)
V, delta, eps, zmax = Q('.2'), Q('1e-6'), Q('.0002'), Q('1.01')
upper = Q('.000187')+delta*V*T0
lower = Q('.000166')-delta*V*T0
deficit = eps*upper+delta*V*T0+Q('2e-7')
bound_sq = (2*V*zmax*(1+eps))**2 * (2*B*B+T0*T0/2) * deficit/((1-eps)*lower)
margin = Q('.00666')-eps*zmax*V*B
assert margin>0 and bound_sq<margin**2
assert 2*Q('.99')*Q('.004463')-B*delta>Q('.008836')
assert Q('.008836')-Q('.00666')>Q('.00217')

# An explicit constant velocity pulse checks normalization and both bounds.
# z=1, lambda=log 2, d=1, D=2. Let r=exp(-lambda*d).
s = symbols("s", positive=True)
first = integrate(1-exp(-lam*s),(s,0,1))
cross = integrate((1-exp(-lam))*exp(-lam)*exp(-lam*s),(s,0,1))
assert cancel(first - (1-(1-exp(-lam))/lam))==0
assert cancel(cross - (1-exp(-lam))**2*exp(-lam)/lam)==0
# ln(2)=2 sum_{i>=0} 3^(-2i-1)/(2i+1), tail after the first term below 1/36.
lo, hi = Q(2,3), Q(2,3)+Q(1,36)
assert 2*Q(1,3)**3/(3*(1-Q(1,9)))==Q(1,36)
assert Q(1,2)<Q(1,8)/(hi-Q(1,2))<Q(1,8)/(lo-Q(1,2))==Q(3,4)
print("32 HDblast short channels, relaxation mixture separation and pulse check passed")
