"""Independent finite-order test for the unknown common relaxation law.

Use two logarithmic derivatives separately at the two actual angular degrees.
Solve for the inverse sixth moment difference before testing the final slope.
All arithmetic is exact. This checks identification through order seven only.
"""
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

b, rate, d, r = s.symbols("b lambda d r")
M, E, U, D, F, G = s.symbols("M E U D F G")
moments = {-3:F, -2:E, -1:M, 0:1, 1:U, 2:D, 3:G}
zero, one = s.S.Zero, s.S.One


def product(a, v):
    return [s.expand(sum(a[j]*v[i-j] for j in range(i+1))) for i in range(8)]


def inverse(a):
    p = [1/a[0]]
    for i in range(1,8):
        p.append(s.expand(-p[0]*sum(p[j]*a[i-j] for j in range(i))))
    return p


def front(k):
    f = 1+r**2
    m = k-3
    A = (k-6)/3
    B = f+r**2/3
    S = A+3*f-2*r**2
    V = (k+s.Rational(3,4))*f/r**2-f/4

    def ray(sign):
        # t=1/s. Expand a=t*Y'/Y from t*D_x a + a^2 = 1 + V*t^2.
        a = [sign,zero]
        for i in range(2,8):
            rhs = V if i==2 else 0
            terms = f*s.diff(a[i-1],r)+sum(a[j]*a[i-j] for j in range(1,i))
            a.append(s.expand((rhs-terms)/(2*sign)))
        return a

    def numerator(a):
        return [one]+[-2*r*a[j]-(S if j==1 else 0) for j in range(7)]

    def determinant(sigma):
        c = 3*B-sigma*f*(9*B+k)/r**2
        return [one,zero,-A-c,zero,A*c-2*m*B*(1-3*f*sigma/r**2),zero,zero,zero]

    p, n = ray(-one), ray(one)
    g = inverse([(j-i)/2 for i,j in zip(p,n)])
    num = product(product(numerator(p),numerator(n)),g)
    d0, d1 = determinant(0), determinant(1)
    base = product(num,inverse(product(d0,d1)))
    assert base[1::2] == [0]*4
    # Divide the dynamic transfer by the instantaneous one. With R=d0/d1,
    # this ratio is 1 - b*t*R/[1+(lambda-b+b*R)*t].
    R = product(d0,inverse(d1))
    pole = inverse([one,rate]+[b*i for i in R[1:7]])
    total = product(base,[one]+[-b*i for i in product(R,pole)[:7]])
    assert total[:2]==[1,-b]
    for i in range(1,8,2):
        total[i] = s.expand(-total[i]/b)

    avg = []
    for i,val in enumerate(total):
        powers = range(-(i//2),i//2+1)
        assert s.expand(val-sum(val.coeff(r,2*j)*r**(2*j) for j in powers))==0
        avg.append(sum(val.coeff(r,2*j)*moments[j] for j in powers))
    return avg


def eliminate():
    p, q = front(s.Integer(440)), front(s.Integer(2400))
    slope = [s.expand((y-x)/1960) for x,y in zip(p,q)]
    # Equal records force the same total and b, then the same M.
    assert s.expand(slope[2]+3*(1+M)/2)==0
    du, de, dd, df, L = s.symbols("du de dd df L")

    def difference(value):
        assert not value.has(G)

        def candidate(sign):
            shift = sign*b*d/2
            return value.subs({rate:L+sign*d/2, U:U+shift*du, E:E+shift*de,
                               D:D+shift*dd, F:F+shift*df})

        return s.cancel((candidate(1)-candidate(-1))/(b*d))

    # Assume d=lambda_1-lambda_2 is nonzero. Each pair is an equation
    # for one new unknown. Use the two degree slopes separately at 6 and 7.
    known = {}
    for row, target in [(p[2],du), (p[3],L), (slope[4],de), (slope[5],M),
                        (p[4],dd), (p[5],b**2), (slope[6],df), (slope[7],None)]:
        expression = s.expand(difference(row))
        for variable,value in known.items():
            expression = s.expand(expression.subs(variable,value))
        if target is None:
            break
        if target == L:
            expression = s.expand(b*expression)
        c = expression.coeff(target)
        assert c.is_Rational and c != 0
        root = s.factor(-expression.subs(target,0)/c)
        assert s.expand(expression.subs(target,root))==0
        known[target] = root

    assert known[du]==s.Rational(8,79)
    assert known[L]==175*b/158
    assert known[M]==s.Rational(4208907,11488909)
    forced = s.expand(known[b**2])
    assert set(s.Poly(forced,U,d).monoms())=={(1,0),(0,2),(0,0)}
    assert forced.coeff(U)<702 and forced.coeff(d,2)<-21
    assert forced.subs({U:0,d:0})<64365
    assert set(s.Poly(expression,E,U,d).monoms())=={(1,0,0),(0,1,0),(0,0,2),(0,0,0)}
    assert expression.coeff(E)>10133 and expression.coeff(U)>59
    assert expression.coeff(d,2)>-s.Rational(113,100)
    assert expression.subs({E:0,U:0,d:0})>10739
    # lambda_i >= b and L=175*b/158 imply d^2 < b^2/21.
    # The forced value then gives 42*d^2 < 702*U + 64365.
    assert s.Rational(17,79)**2 < s.Rational(1,21)
    assert 113*702 < 59*4200 and 113*64365 < 10739*4200
    print("Two Riccati series and sequential elimination exclude unequal rates.")


if __name__=="__main__":
    eliminate()
