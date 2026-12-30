"""Check moment formulas symbolically and exercise the first seven thresholds."""
import sympy as s
x,y,j,l,q,u,v,t=s.symbols("x y j l q u v t",positive=True)


def relations():
    # The ratio of consecutive radial beta factors follows from Γ(z+1)=zΓ(z).
    term=x**(-l-2)*(q-x)**(l+j+s.Rational(1,2))*q**(1-j)
    lower_ratio=q/(q-x)*(j+l+s.Rational(1,2))/(j-s.Rational(1,2))
    assert s.simplify(2*j-3-2*x*s.diff(term,x)/term-(2*j-1)*lower_ratio)==0
    # Above order two there is no moving-limit term. Check the integrated kernel.
    k=s.sqrt(x)*(1-x/t)**(j-2)
    expected=(1-x/t)**-1*2*(j-2)
    assert s.simplify(2*j-3-2*x*s.diff(k,x)/k-expected)==0
    P=s.Function("P")
    A=3*s.sqrt(x)/2*s.Integral(P(t)*t**(-s.Rational(3,2)),(t,x,2))
    assert s.simplify(A-2*x*s.diff(A,x)-3*P(x))==0
    for n in range(1,8):
        # Moment ratios by independent direct angular integration.
        rows=[]
        for b in range(n+1):
            row=[]
            for m in range(n+2):
                ang=lambda h:s.integrate(u**(2*(n-h))*(1-u**2)**(m+h),(u,0,1))
                entry=ang(b)/ang(0)
                assert entry==s.prod((m+i)/(n+s.Rational(1,2)-i) for i in range(1,b+1))
                row.append(entry)
            rows.append(row)
        matrix=s.Matrix(rows)
        assert matrix[:,0:n+1].det()!=0 and len(matrix.nullspace())==1


def hidden():
    # A polynomial test with Z=2-u. G and its needed derivatives vanish at 1.
    # Direct integration, independent of repeated integration by parts.
    for n in range(1,8):
        G=(v-1)**n*(y-2+v)**(n+1)
        source=s.diff(G,v,n-1)
        assert s.Poly(source,y).degree()==n+1
        assert all(s.expand(w.subs(y,2-v))==0 for w in [source,s.diff(source,y),s.diff(source,v)])
        # At u=3/2 use Taylor jets in the distance from the physical curve.
        U=s.Rational(3,2)
        for order in range(2,n+2):
            z=s.Poly(source.subs(y,y+2-U)*(1-v/U)**(order-2),v,y)
            vals=[0]*(n+2)
            for (a,b),c in z.terms():
                vals[b]+=c*(U**(a+1)-1)/(a+1)
            if order<=n:
                assert all(t==0 for t in vals[:order+1])
                target=s.factorial(order-2)/U**(order-2)*s.diff(G,v,n-order).subs({v:U,y:y+2-U})
                assert s.Poly(target-sum(c*y**i for i,c in enumerate(vals)),y).is_zero
            else:
                assert (-1)**(n+1)*vals[0]>0


if __name__=='__main__':
    relations()
    hidden()
    print('Radial hierarchy, angular rank and first seven sharpness examples passed.')
