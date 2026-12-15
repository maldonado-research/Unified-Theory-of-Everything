"""Arithmetic bounds and a finite example for MOMENTS.md."""
from fractions import Fraction as F
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

N = 16384
# pi bracket from the alternating series in Machin's formula.
def atan_pair(x):
    a = sum((-1)**j*F(1, (2*j+1)*x**(2*j+1)) for j in range(16))
    return a,a+F(1,33*x**33)

l,h = atan_pair(5)
L,H = atan_pair(239)
digits = 10**14
lo,hi = 314159265358979,314159265358980
assert F(lo,digits) < 16*l-4*H < 16*h-4*L < F(hi,digits)
p,P = F(lo,6*digits),F(hi,6*digits)
K = lambda j,step: 1+((2*j+1)*step/100)**2
assert 2-3+1==0 and 2-3*9+25==0
assert 1/K(0,P)-1/K(100,p)>F('.52')
nu = 8*N*p
assert nu>68000
assert N*F(16,15)/nu < F('.26')
assert F('2.828')**2 < 8 < F('2.829')**2
assert F('2.829')*F('1.01')**2*(F('.008')+F('.00002'))/nu < F('4e-7')
assert F(2,3)*F('4e-7')*F('.26')*2/F('.52')<F('3e-7')

# Bound M(C_j) and M(sine) by integer arithmetic with outward rounding.
# Each term is w_n times a rational ratio independent of pi.
scale = 10**18
R = (600*digits)**2
js = [0,1,2,100,N,2*N,'sine']
acc = {j:[0,0] for j in js}
for n in range(N):
    a = 2*n+1
    bottom = 3*(R+(a*hi)**2)
    top = 3*(R+(a*lo)**2)
    for j in js:
        if j=='sine':
            k,d = (-1)**(n+1)*a*8*N,(8*N)**2-a*a
        else:
            k,d = a,a+(-1)**(n+j)*(2*j+1)
        if d<0:
            k,d = -k,-d
        b,t = (bottom,top) if k>0 else (top,bottom)
        num = scale*2*R*k
        acc[j][0] += num//(b*d)
        acc[j][1] -= (-num)//(t*d)

m = {j:(F(l,scale),F(h,scale)) for j,(l,h) in acc.items()}
for j in [0,1,2,100]:
    assert 0<m[j][0]<=m[j][1]<101
assert -F('2.17')<m[N][0]<=m[N][1]<-F('2.16')
assert -F('.102')<m[2*N][0]<=m[2*N][1]<-F('.1')
assert -1<m['sine'][0]<=m['sine'][1]<1
def ml(i):
    r,s = [(p,P),(P,p)][i]
    return 2*K(0,r)*m[0][i]-3*K(1,s)*m[1][1-i]+K(2,r)*m[2][i]
assert -F('.001')<ml(0)<=ml(1)<F('.001')
assert F('.001')/(F('2.16')-F('.102'))<F('.0005')
amax,bd,xmax,ymax,zmax = map(F,['.0025','3e-7','.0002','.0031','4e-7'])
S = F('2.829')*F('1.01')*F('.001')+2*bd
assert (S*F('.102')+F('.001')*amax+2*101*bd+zmax)/(F('2.16')-F('.102'))<xmax
assert S+xmax<ymax
DL = lambda r,t: (2*K(0,r)+K(1,r)+K(2,r)/5)/t
assert F('6.10')<DL(p,P)<DL(P,p)<F('6.12')
assert F('6.1')-F('.0005')*2/(2*N*p)>0
target = lambda r: F('.0012')+F('.00003')*F(2,21)*(8*r-1)+r*F('.00477')
rest = bd*(1+F(1,201))/p+xmax/(2*N*p)+ymax/(4*N*p)
assert F('.0023')*DL(P,p)+rest<target(F('2.828'))
assert amax*DL(p,P)-rest>target(F('2.829'))

main = F(3,2)*((2*K(0,P)*amax+bd)**2+(3*K(1,P)*amax)**2+(K(2,P)*amax)**2+bd**2+xmax**2+ymax**2)
assert main<F('.01223')**2
assert (F('.01223')+2*zmax)**2<F('.00015')
assert 3*F('.00015')<F('.022')**2
assert F('.99')**4*F('.00037')-F('.00015')>F('.00020')
corr = sum(2*amax*c*(K(j,P)-1)/((2*j+1)*p) for j,c in enumerate([2,3,1]))
assert corr+2*rest+2*zmax/nu<F('.000016')
cosmax = 1-(p/10)**2/2+(P/10)**4/24
assert 16*F('.0023')/(5*P)*(1-cosmax**5)-F('.000016')>F('.00004')
assert F('.1')*F('1.01')/(1-F('1.01')*F('.01')*3)<F('.105')
assert F('.000003')+F('.01')*F('.105')*F('.1628')**2+(F('.01')*F('.105')*F('.1628'))**2/2<F('.000032')
print('Uniform slope, energy, area and initial store bounds passed')

# Solve the full linear equations numerically, using analytic trigonometric integrals.
def example(c,H,verbose=False):
    step = np.pi/6
    idx = np.arange(N)
    nu = 8*N*step
    om = (2*idx+1)*step
    w = 2/(3*(1+om**2/10000))
    v = .0025*(np.sqrt(2*.01272/.0025)+.001215-.006)
    g = np.sqrt(8.)
    z = -g*c*c*(v-2*H*.001)/nu
    G = .0012+.00003*(2/21)*(8*g-1)+g*.00477
    co = nu/(nu**2-om**2)
    moment = co*(1+1j*(-1.)**(idx+1))
    cols = []
    for j in js[:-1]:
        cols.append(1.5*(idx==j)+1j/(om+(-1.)**(idx+j)*(2*j+1)*step))
    cols = np.array(cols)
    cols[2] = np.array([2,-3,1])*(1+om[:3]**2/10000) @ cols[:3]
    sel = [2,0,100,N,2*N]
    A = cols[[2,0,3,4,5]]
    I = np.array([(-1)**j/((2*j+1)*step) for j in sel])
    I[0] = (2*(1+om[0]**2/10000)+(1+om[1]**2/10000)+.2*(1+om[2]**2/10000))/step
    P = lambda X: np.array([X.real@w,X.imag@(om*w),X.real@(om**2*w)])
    lhs = np.vstack(([0,1,1,1,1],I,P(A)))
    sol = np.linalg.solve(lhs,np.r_[g*c*.001,G,-z*P(moment)])
    vec = sol@A+z*moment
    energy = .5*w@abs(vec)**2
    assert max(abs(P(vec)))<1.e-9 and .0000349<energy<.00015
    assert .0023<sol[0]<.0025 and max(abs(sol[1:3]))<3.e-7
    if verbose:
        print("c,H",c,H,"energy",energy,"Q",c**4*.00037-energy,"moment residuals",P(vec))
    return vec

if __name__=="__main__":
    for c,H in [(1.,0.),(.99,-.01),(1.01,.01)]:
        example(c,H,verbose=True)
