"""Local differential elimination, including one mixed geometric scan at degree three."""
import sympy as s

v,y,t=s.symbols('v y t',positive=True)
D=lambda expr:s.diff(expr,v)
curve=1-v
# Z=1-v here, on 1/2<v<1. After common scaling the rows have polynomial coefficients.
def rows(G):
    # Ptilde = (v^(5/2) G')'.  Last row measures integral with weight
    # 1 + u^(3/2) v^(-3/2). Its two terms reduce to local jets.
    pressure=(2*v*D(D(G))+5*D(G))
    signal=4*v*D(G)+3*G
    return s.Matrix([pressure,s.diff(pressure,y),s.diff(y**2*signal,y,2)]).subs(y,curve).expand()


def jet(expr,func,j):
    return expr.expand().coeff(func.diff(v,j))


def apply_adjoint(row,func,test,order):
    return sum((-1)**j*s.diff(jet(row,func,j)*test,v,j) for j in range(order+1))


def eliminate():
    g=[s.Function('g'+str(i))(v) for i in range(4)]
    q=[s.Function('q'+str(i))(v) for i in range(3)]
    L=rows(sum(a*y**i for i,a in enumerate(g)))
    adj=[sum(apply_adjoint(l,a,b,2) for l,b in zip(L,q)) for a in g]
    # Search for B L* = 0. 4(6+1) > 3(6+2+1).
    cols=[a.diff(v,i).expand() for a in adj for i in range(7)]
    system=s.Matrix([[expr.coeff(a.diff(v,i)) for expr in cols] for a in q for i in range(9)])
    raw=system.to_DM().nullspace().to_Matrix()[0,:].T
    common=s.gcd_list(list(raw))
    vec=raw.applyfunc(lambda a:s.cancel(a/common))
    assert (system*vec).applyfunc(s.expand)==s.zeros(27,1)
    # On any subinterval avoiding poles use an arbitrary test bump eta.
    eta=s.Function('eta')(v)
    out=[sum((-1)**i*Dterm.diff(v,i) for i,Dterm in
             enumerate(eta*vec[7*j+k] for k in range(7))).expand() for j in range(4)]
    assert any(a!=0 for a in out)
    G=sum(a*y**i for i,a in enumerate(out))
    assert rows(G).applyfunc(s.simplify)==s.zeros(3,1)
    assert s.expand(2*v*D(D(G))+5*D(G))!=0
    # Differentiate the unreduced upper endpoint primitive at fixed scan u.
    u=s.Symbol('u',positive=True)
    a=s.Function('a')(v)
    primitive=(1+(u/v)**s.Rational(3,2))*v**s.Rational(5,2)*D(a)+s.Rational(3,2)*u**s.Rational(3,2)*a
    assert s.simplify(D(primitive)-(1+(u/v)**s.Rational(3,2))*D(v**s.Rational(5,2)*D(a)))==0
    assert s.simplify(2*primitive.subs(u,v)/v**s.Rational(3,2)-4*v*D(a)-3*a)==0
    print('A compact kernel at degree three for a mixed geometric and fourth-moment scan passed.')


if __name__=='__main__':
    eliminate()
