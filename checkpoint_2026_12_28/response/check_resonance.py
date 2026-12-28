"""Verify selected echo coefficients by action on monomials at a resonance.

Use a Taylor expansion in physical depth centred at a layer with r=3/2.
No right-ordered product rule is used in this numerical instance. Coefficients
are rational. This supplements the general symbolic check.
"""
from math import factorial
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

N = 8
r = s.Rational(3,2)
b = 9
lam, mu = 10,11
assert 3*b-lam-mu==9/r and 7*b==3*(lam+mu)
one = s.eye(N+1)
zero = s.zeros(N+1)
# Truncated Taylor coefficients. I integrates from the expansion point.
I = s.Matrix(N+1,N+1,lambda i,j: s.S.One/i if i==j+1 else 0)


def shift(matrix):
    return [zero]+matrix[:-1]


def times(a,g):
    return [sum((a[i]*g[n-i] for i in range(n+1)),zero) for n in range(N+1)]


def inverse(a):
    assert a[0]==one
    g = [one]
    for j in range(1,N+1):
        g.append(-sum((a[i]*g[j-i] for i in range(1,j+1)),zero))
    return g


def jets(k):
    # Coefficients of r(y)=tan(x_0+y/2), from dr/dy=(1+r²)/2.
    u = [r]
    for i in range(2*N+2):
        u.append(((1 if i==0 else 0)+sum(u[h]*u[i-h] for h in range(i+1)))/(2*i+2))
    x = s.Matrix(len(u),len(u),lambda i,j: u[i-j] if i>=j else 0)
    f = s.eye(len(u))+x**2
    v = ((k+s.Rational(3,4))*f*x.inv()**2-f/4)[:,0]
    # The regular part of the logarithmic derivative p+s solves
    # 2 D_y p + p² = s² + V. Keep surplus jets until after differentiation.
    D = s.Matrix(len(u),len(u),lambda i,j: j if j==i+1 else 0)
    p = [s.zeros(len(u),1), -v/2]
    for n in range(2,N+1):
        h = D*p[-1]
        for i in range(1,n-1):
            a,g = p[i],p[n-1-i]
            h += s.Matrix(len(u),1,lambda j,_: sum(a[m]*g[j-m] for m in range(j+1)))/2
        p.append(h)
    p = [s.Matrix(N+1,N+1,lambda i,j: a[i-j] if i>=j else 0) for a in p]
    x,f = x[:N+1,:N+1],f[:N+1,:N+1]
    # Propagate from the reference layer. F'= (p+s) F in physical depth.
    F = [one]
    for j in range(1,N+1):
        row = I*sum((p[i]*F[j-i] for i in range(1,j+1)),zero)[:,0]
        F.append(s.Matrix(N+1,N+1,lambda i,h: row[i-h] if i>=h else 0))
    A = s.Rational(k-6,3)*one
    S = A+3*f-2*x**2
    vertex = [one,2*x,-S]+[-2*x*a for a in p[1:N-1]]
    numerator = times(F,times(vertex,vertex))

    def det(sigma):
        B = (f+x**2/3)*(one-3*sigma*f*x.inv()**2)
        c = 3*B-k*sigma*f*x.inv()**2
        return [one,zero,-A-c,zero,A*c-2*(k-3)*B]+[zero]*(N-4)

    d0,d1 = det(0),det(1)

    def response(rate):
        scaled = [v+(rate-b)*w for v,w in zip(numerator,shift(numerator))]
        den = [v+(rate-b)*w+b*z for v,w,z in zip(d1,shift(d1),shift(d0))]
        return times(scaled,inverse(times(d0,den)))

    return response(lam),response(mu)


def quotient(k):
    test,ref = jets(k)
    columns = []
    # Use 1,y,...,y^8 and keep output through eight extra powers.
    for j in range(N+1):
        def action(data):
            def element(row,col):
                if row<col:
                    return 0
                return sum(data[i][row-col-i,0]*s.Rational(factorial(j+row-i),factorial(j+row))
                           for i in range(row-col+1))
            return s.Matrix(N+1,N+1,element)
        columns.append((action(ref).inv()*action(test)-one)[:,0]/(b*(lam-mu)))
    # Extract the coefficient multiplying the j-fold integral alone.
    values = []
    for j in range(N+1):
        V = s.Matrix(j+1,j+1,lambda i,h:s.Rational(factorial(i+h),factorial(i+j)))
        d = s.Matrix([columns[m][j] for m in range(j+1)])
        values.append((V.inv()*d)[0])
    return s.Matrix(values)


if __name__=="__main__":
    k = [440,2400,9408]
    a,c,e = [quotient(i) for i in k]
    slope = (c-a)/(k[1]-k[0])
    quadratic = ((e-c)/(k[2]-k[1])-slope)/(k[2]-k[0])
    assert slope[:6]==[0]*6 and quadratic[:8]==[0]*8
    expected = -(1+r*r)/(18*r**6)*(18*lam*mu*r**2*(1+r**2)
                                   +440*r**6+546*r**4-3861*r**2-4023)
    print("Quadratic at order eight",quadratic[8],"expected",expected)
    assert quadratic[8]==expected<0
