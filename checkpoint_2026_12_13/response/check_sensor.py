"""Exact bounds in SENSOR.md. PRESSURE.md has its own proof and checker."""
from fractions import Fraction as Q
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def r(x):
    return Q(str(x))


def up(x):
    return Q(-((-x*10**12)//1), 10**12)


def root(x):
    return Q(isqrt(int(x*10**24))+1, 10**12)


def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(9))


L, U, k = r(.013), r(.01303), r(.01)
z0, ell, T = r(2.4e-6), r(2e-7), r(.00882)
A, a0 = r(4.7), r(4.699)
c, v = 2*k*U, r(.000256)
e0 = Q('.9781151496823585')
assert e0*r(4.82)*r(.912)<r(4.3) and e0*r(4.82)/r(.895)<r(5.3)
assert A/r(4.18)<r(1.125)
assert r(4.78)*r(.895)-e0/r(4.68)**2>r(4.18)
base = (r(22.09)-r(4.3)-r(5.3))/2
integ = base*r(.0079)-r(4.3)*r(1.125)*r(.00102)
zmin = r(1.65e-6)
assert 2*k*(integ-r(.0045)*r(6.3524)*T)/A**4>zmin
assert c*T<z0
X = r(.16088)*(a0/A)**2
assert k*(X*(1-k*r(.25)))**2>v
for t, tau in [(r(.051),r(.15)), (r(.25),r(3.2))]:
    # y for z=zmin+v*t with initially zero sensor.
    assert zmin<v*tau
    w=t/tau
    # e^-w >= 1 - w + ... - w^7/7!
    assert 0<w<1
    assert v*t+(zmin-v*tau)*(1-sum((-w)**i/factorial(i) for i in range(8)))>z0
lag=r(.072)
assert r(.79)/(1+r(.79))>lag
for tau in [r(.01), r(3.2)]:
    assert c*(T+lag*tau)**2<2*z0*tau

# Common box through the shoulder.
h,E,a = r(.032),r(.0136),r(4.64)
tmax=r(.285)
assert a0*(1-h*tmax)>a and a*a>2*r(9.402)
assert U/(1-h*(4*r(.25)+6*r(.035)))<E
assert r(.01348)+(1+E)*E*(4*r(.25)+6*r(.035))<h
assert r(.0134)-r(.035)/a**2>k/2
cap=r(.166)
assert 2*E<cap**2
W, area, loss = r(.00004),r(.161),r(.00127)
q1=r(.136)
d=r(.0055)
xmin=r(.1585)
assert X*(1-k*r(.258))-area*r(.00856)-50*W*q1>xmin
assert k*xmin**2*(1-1/exp_lower(lag))>ell/r(.012)
assert 50*xmin*r(.949)>7
assert d/r(.012)<Q(1,2)
assert d+53000*d**2/2<1 and cap*d<r(.0012)
assert 14*d**4/(r(.012)**2*(12+4*d+53000*d*d))>q1*W
span=r(.008)
assert area*r(.00856)-cap*(1/(1-2*h*span)-1)>loss
assert X*(1-k*r(.258))-area-50*W/2>-r(.003)
assert r(.16144)-area*(1-k*span)<r(.003)
assert (A/a)**2*r(.003)<r(.004)
peak,width=r(.01272),r(.0012)
assert r(.16088)*loss-loss**2/2-cap*W-3*peak*(W/width)**2>r(.016)**2/2
assert d+r(.9)*W/r(.016)<span
V=lambda x: peak*x*x*(3-2*x)
heat=r(.00014)
assert width/32*sum(root(2*(E-V(Q(i,32)))) for i in range(32))<heat
floor=r(.01277)
assert r(.9955)*L-heat-r(.004)**2/2>floor
assert width/16*sum(root(1/(2*(floor-V(Q(i,16))))) for i in range(1,17))<r(.0231)
assert d+r(.9)*W/r(.016)+r(.0231)+r(.004)<r(.035)

# Sharpen for early starts.
t=r(.059)
hs, es, b=r(.017),r(.01310),r(4.69)
assert a0*(1-hs*r(.087))>b
assert 4*(1+es)*es-b**-2+2*r(9.402)*b**-4<r(.0466)
I=heat+8*r(.028)*r(.00003)
assert I<r(.000147)
assert (1+es)*cap*W<r(.000007)
assert (r(.0045)*U+I+k*(cap**2*t+r(.004)**2*r(.028)))/(1-4*hs*r(.087))+r(.004)**2/2<r(.00024)
later=3*I+4*r(.00024)*r(.028)
assert r(.01348)+r(.0466)*t+r(.000007)+(1+es)*later<r(.0168)
J=(r(.01348)+r(.0466)*t/2+r(.000007))*t
assert (U+hs*cap*W)/(1-4*J)+hs*later<r(.01309)<es
assert (U+hs*cap*W)/(1-4*J)+hs*later-peak+r(.008)*r(.00003)<r(.00037)
assert 2*r(.00037)<r(.028)**2

# Updated turn cells.
l,P,w=r(.0168),r(.00037),r(.028)
step=r(.01)
assert 8-3*l>r(7.94)
assert (r(3.17)+r(.000015)+(w+r(.008)*10)/r(7.94))**2<2*peak/r(.0025)
for i in range(1000):
    assert l>0 and w>=r(.008)/r(7.94)
    b=-up(-b+step*A*l)
    P=up((P+step*(l*w*w+r(.008)*w))/(1-4*l*step))
    m=b**-2-2*r(9.402)*b**-4-r(1.016)*(4*P+w*w)
    assert m>r(.00049) and b>r(4.462) and P<r(.000565)
    l=up(l-step*m)
    w=up((w+step*r(.008))/(1+step*r(7.94)))
    if l<0:
        break
assert l<0 and (i+1)*step+r(.087)<r(9.42)

# Necessary waiting times and positive branch after the shoulder.
for tau,t in [(r(.014),r(.01030)),(r(.220),r(.058)),(r(.551),r(.095)),(r(3.2),r(.23))]:
    x=(T+t)/tau
    assert c*tau*(x**2/2-x**3/6+x**4/24)<z0
assert c*(T+r(.23))**2<2*r(3.2)*z0
t=r(.23)
e=L*exp_lower(4*r(.0134)*t+2*t*t/A**2)
assert 4*r(9.391)*e*(2+e)>1
bound=U*(A**2/(2*r(9.391)))**3
assert bound<r(.022)
assert bound*(2+bound)<r(.25)**2
assert 2*bound<(r(.1)*r(3.17))**2
assert r(.0025)-(8-3*r(.25))*r(.1)+r(.1)**2<0
print('Sensor bounds passed. Turn cells:', i+1)
