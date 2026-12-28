"""Volterra quotient of the two local return laws. Right-normal ordering."""
from math import comb
from sympy import S, expand, diff, symbols, factor, Poly

r,k,b,l,h = symbols('r k b lambda mu')
f=1+r**2
m=k-3
A=(k-6)/3
V=(k+S(3)/4)*f/r**2-f/4
H=(k+9+12*r**2)*f/r**2
W=A+3*f-2*r**2


def dy(e):
    return expand(f*diff(e,r)/2)


def mul(u,v,n):
    return [expand(sum(u[i]*v[j-i] for i in range(j+1)
                       if i<len(u) and j-i<len(v))) for j in range(n+1)]


def div(u,v,n):
    assert v[0]==1
    w=[]
    for j in range(n+1):
        w.append(expand((u[j] if j<len(u) else S.Zero)
                        -sum(w[j-i]*v[i] for i in range(1,min(j+1,len(v))))))
    return w


def det(sigma):
    B=(1+S(4)*r**2/3)*(r-3*f*sigma/r)
    c=3*B/r-k*f*sigma/r**2
    return [1,0,expand(-A-c),0,expand(A*c-2*m*B/r)]


def slopes():
    # p+s from the right-decaying Riccati solution, x derivative = 2 dy.
    p=[S.Zero,expand(-V/2)]
    for i in range(2,6):
        p.append(expand(dy(p[i-1])+mul(p,p,i-1)[i-1]/2))
    N=[1,2*r,-W,-2*r*p[1],-2*r*p[2],-2*r*p[3]]
    D0,D1=det(0),det(1)
    # Denominator of the reference law with rate mu and product b.
    Dref=mul([1,h-b],D1,6)
    for i in range(1,6):
        Dref[i]+=b*D0[i-1]
    B=p.copy()
    for exponent,terms in [(2,N),(-1,D0),(-1,Dref)]:
        logder=div([dy(e) for e in terms],terms,5)
        B=[expand(x+exponent*y) for x,y in zip(B,logder)]
    assert B[0]==0
    # (K_lambda/K_mu-1)/(b*(lambda-mu)*t^2) as ordinary symbols.
    Dtest=[x.subs(h,l) if hasattr(x,'subs') else x for x in Dref]
    ratio=div(D0,mul([1,h-b],Dtest,6),6)
    # B_i is the ith spatial derivative of K_mu divided by K_mu.
    derivatives=[None,B]
    for i in range(2,6):
        prev=derivatives[-1]
        derivatives.append([expand(dy(x)+y) for x,y in zip(prev,mul(B,prev,5))])
    # K_lambda = K_mu composed with the right quotient. Remove common leading 1.
    q={}
    for n in range(2,9):
        value=ratio[n-2]
        for j in range(2,n):
            for i in range(1,n-j):
                value-=comb(j+i-1,i)*q[j]*derivatives[i][n-i-j]
        q[n]=expand(value)
    return q


if __name__=='__main__':
    q=slopes()
    assert all(Poly(q[n],k).degree()<=maximum
               for n,maximum in zip(range(2,9),(0,0,0,1,1,2,2),strict=True))
    assert expand(q[5].coeff(k)-f*(3*b-l-h-9/r)/(2*r**2))==0
    assert expand(q[7].coeff(k,2)-f**2*(7*b-3*l-3*h)/(8*r**4))==0
    z=symbols('z')
    v=q[8].coeff(k,2).subs(h,7*b/3-l).subs(b,27/(2*r)).subs(l,z/r)
    P=-18*z**2+567*z
    bracket=P*f+440*r**6+546*r**4-3861*r**2-4023
    assert expand(v+f*bracket/(18*r**6))==0
    assert expand(P-4374-18*(z-S(27)/2)*(18-z))==0
    assert all(x>0 for x in Poly(expand(bracket-P*f+4374*f),r).coeffs())
    print('Linear, quadratic and exceptional coefficients verified')
    print(factor(v))
