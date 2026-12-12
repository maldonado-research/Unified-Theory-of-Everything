"""Symbolic checks for both streams, the scaled response and the volume perturbation."""
from fractions import Fraction
from sympy import diff, simplify, symbols, sqrt, asinh, Rational as Q


def zero(x):
    if simplify(x) != 0:
        raise ArithmeticError(x)


def balance():
    a,H,e,V,mu,r,u,b,d,B,j,h,m,x = symbols("a H e V mu r u b d B j h m x", real=True)
    y = a**-2
    C = (B+d)/2
    Z = b*u+3*H*C
    P = -B*b*u-3*H*C*C+2*C*j
    force = b*(2*j-b*u-3*H*d)
    zero(j*j-(j-Z)**2-u*force-3*H*P)
    du = force-(1+3*H)*u-m*m*x
    dr = -4*H*r+u*u+(j-Z)**2-h*h
    de = -H*(3*u*u+4*r+3*P)+j*j-h*h
    zero(u*du+m*m*x*u+dr-de)
    # Solve the two projections with the orbit-space Hessian.
    p = u*u/2-V+r/3+P
    kappa = 1+e-3*(e+p)
    mass = 2*a**4*((1+e-H)*h*h-(1+e+H)*j*j)
    Hdot = y-2*mu*y*y-3*(1+e)*(e+p)-h*h-j*j
    zero((H*(1+e)+de-kappa*H+h*h-j*j).subs(V,e-r-u*u/2))
    constraint = H**2+y-e*(2+e)-mu*y*y
    zero((Hdot+H*H+1+mu*y*y+h*h+j*j-kappa*(1+e)-constraint))
    zero((2*H*Hdot-2*H*y-2*(1+e)*de-(mass-4*H*mu)*y*y).subs(V,e-r-u*u/2))
    J = 4*V-u*u-3*P
    Delta = a**4*((1+e)*J-2*e**2-h*h-j*j)
    G = a**4*(H**2+y)
    zero((a**4*(Hdot+2*H**2+y)-Delta-2*a**4*constraint).subs(V,e-r-u*u/2))
    zero((a*(diff(G,a)*a*H+diff(G,H)*Hdot)-2*a*H*(Delta+2*a**4*constraint)).subs(V,e-r-u*u/2))
    # Scaled variables, with a positive and w = sqrt(a).
    w = symbols("w",positive=True)
    v,p0,q,X,Y = symbols("v p0 q X Y", real=True)
    changes = {a:w**2,H:v/w**2,d:p0/w**3,B:q/w**3,j:X/w**5,h:Y/w**5}
    zero((a**4*(J-(4*V-u**2+3*B*b*u))).subs(changes)
         -Q(9,4)*v*(p0+q)**2+3*(p0+q)*X)
    zero(w**5*(j+h-3*H*d/2).subs(changes)-X-Y+Q(3,2)*v*p0)
    lam = symbols('lambda',real=True)
    rhs = Q(9,4)*v*(1+lam)**2*p0**2-3*(1+lam)*p0*lam*Y
    zero(rhs-Q(9,4)*(1-lam**2)*v*p0**2+3*lam*(1+lam)*p0*(Y-Q(3,2)*v*p0))
    # Compare Kdot using the positive Friedmann branch.
    F = 1+y-mu*y*y
    K = asinh(H/sqrt(F))-Q(3,2)*B**2
    # Insert the constraint using an intermediate positive F to avoid abs signs.
    f = symbols('f',positive=True)
    lhs = diff(asinh(H/sqrt(f)),H)*Hdot.subs({j:0,h:0})-2*H*(y-2*mu*y*y)*diff(asinh(H/sqrt(f)),f)
    lhs = simplify(lhs*sqrt(f+H**2))
    target = (y-2*mu*y*y)*(1+e)**2/f-(1+e)*(3*u*u+4*r-9*H*C*C-3*B*b*u)
    zero((lhs-target).subs(V,e-r-u*u/2).subs(H**2,(1+e)**2-f))
    zero(diff(K,B)*b*u+3*B*b*u)
    # g as a function of the proper volume qvol. In delta S/delta qvol the
    # two g' terms from qdot*g and its derivative must cancel exactly.
    qvol,rate,g,gp,A,Avel,ww,wvel = symbols("qvol rate g gp A Avel ww wvel",positive=True)
    Y0 = ww/sqrt(qvol)
    added = rate*g*(A+Y0)
    pressure = (diff(added,qvol)+gp*diff(added,g)
                -gp*rate*(A+Y0)-g*(Avel+wvel/sqrt(qvol)+diff(Y0,qvol)*rate))
    zero(pressure+g*(Avel+wvel/sqrt(qvol)))


def inequalities():
    A = 5*10**63
    sm = Fraction(1,10**8)
    # Integral estimates for the energy inequalities, including the linear drive.
    assert 1000*(Fraction(1,10**106)+(711*72+35*8)*sm**2/A)<Fraction(1,10**70)
    assert Fraction(1,10**13)*Fraction(1,10**70)/A <= Fraction(2,10**147)
    assert 100+486+72+1 < 800
    assert 1/Fraction(1,10)+Fraction(1,20)**2/Fraction(1,10000)==35
    assert 8*Fraction(1,A)<Fraction(2,10**63)
    # Conservative lower sum for the radial travel interval.
    b = Fraction(4,7*1024)
    total = sum(2*b/(1+((i+1)*b)**2-9*(i*b)**4) for i in range(1024))
    assert total>Fraction(131039,100000) and total-Fraction(2,A)>Fraction(131,100)
    # Volume counterexample, checked without subtracting epsilon from B_star.
    eps, S = Fraction(1,10**27),10**58
    k=9*eps**2/16
    assert 2*10**128-(2*S)**2 > (2*S)**4*(2*k)**2
    assert 4*Fraction(1,10**2) > Fraction(2*S,10**64)+3/(2*S*k)
    assert Fraction(1,4*S**2) < k*k/100
    assert 9*Fraction(49,100)*k*(3*eps/8)**2 > 3*((Fraction(51,100)*k)**2+k*k/100)
    assert sm**2*(2*eps)**2*3/4 < Fraction(4,10**70)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    balance()
    inequalities()
    print('PASS  Flux signs, pressure, scaled identities, phase and conditional margins')
