"""Rational majorants for the inverse lapse curve and the phase-space perturbation."""
from fractions import Fraction as Q
from math import factorial, comb, prod


a=Q(6,5)
p=(2-a)**4/(11*a*a)
rho=3*p+8*(2-a)**3/(11*a)
ymax=6*(a-1)/rho
dmin=rho/6+p/2


def mul(*polys):
    # Formal Taylor jets. Each entry bounds |derivative|/j!.
    out=[Q(1),0,0,0,0]
    for v in polys:
        out=[sum(out[i-j]*v[j] for j in range(min(i+1,len(v)))) for i in range(5)]
    return out


def compose(t,u):
    return [sum(t[i]*mul(*([u]*i))[j] for i in range(len(t))) for j in range(5)]


def majorants():
    # Absolute Taylor coefficients about any x in [1,a], bounded at x=1.
    b=[1,1]
    inv=[1]*5
    P=[v/11 for v in mul(b,b,b,b,inv,inv)]
    R=[3*v+8*w/11 for v,w in zip(P,mul(b,b,b,inv))]
    assert R[0]==1
    # X'(y)=X(d+P/2)/F. d(y) averages R(X(yt²)).
    dx=[Q(0)]*5
    d=[Q(0)]*5
    Finv=[a*a]+[Q(0)]*4
    F=[Q(1)]+[Q(0)]*4
    for j in range(4):
        d[j]=compose(R,dx)[j]/(2*(3+2*j))
        if j:
            F[j]=2*(ymax*d[j]+d[j-1])
            Finv[j]=a*a*sum(F[i]*Finv[j-i] for i in range(1,j+1))
        g=[v+w/2 for v,w in zip(d,compose(P,dx))]
        dx[j+1]=mul([a]+dx[1:],g,Finv)[j]/(j+1)
    # Invert the scalar Taylor series with X' >= dmin.
    dy=[0,1/dmin,0,0,0]
    for j in range(2,5):
        dy[j]=compose([0,0]+dx[2:],dy)[j]/dmin
    Z=mul([ymax]+dy[1:],inv)
    return Z


def normalized_bound():
    Z=majorants()
    # Coefficients for x^(l+2) δP_l divided by (a-x)^8/11.
    terms=[mul(Z,Z),[2*v for v in Z],[1,0,0,0,0]]
    bounds=[]
    for l,T in enumerate(terms):
        d=l+3
        bound=0
        for i in range(d+1):
            if l==2 and i==5:
                continue  # fifth derivative of 1 vanishes
            j=8-d+i
            # Γ(5/2)/Γ(j+3/2), j >= 3.
            ratio=1/prod(Q(5,2)+t for t in range(j-1))
            power=j-1+2*l
            shape=Q((j-1)**(j-1)*(2*l)**(2*l),power**power)
            bound+=comb(d,i)*factorial(i)*T[i]*factorial(8)*ratio*(a-1)**power*shape/(factorial(4)*factorial(l))
        # L² <= (6/rho)(x−1)(q−x) <= 3(q−1)²/(2rho).
        bounds.append(bound*(3/(2*rho))**l)
    return bounds


if __name__=="__main__":
    limits=normalized_bound()
    assert all(isinstance(v,Q) for v in limits)
    assert all(0 < v < b for v,b in zip(limits,[Q(3914,1000),Q(1956,1000),Q(21,10000)]))
    assert sum(limits) < 6
    print('y upper',float(ymax),'Z coefficients',list(map(float,majorants())))
    print('term bounds',list(map(float,limits)),float(sum(limits)))
