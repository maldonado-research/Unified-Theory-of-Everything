"""Vary the moving-volume action and check the estimates for the two futures."""
from sympy import Rational as R, diff, simplify, sqrt, symbols, solve, Matrix

def zero(expr):
    result = simplify(expr)
    if result != 0:
        raise ArithmeticError(result)


def boundary():
    # B and g depend on phi. Vary the independent bath coordinate w at fixed q.
    q, A, w, B, g, b, gp = symbols("q A w B g b gp", positive=True)
    qdot, U, W, u = symbols("qdot U W u")
    theta, Q, Y = qdot/q, sqrt(q), w/sqrt(q)
    def dt(expr):
        return sum(diff(expr, x)*dx for x, dx in
                   [(q, qdot), (A, U), (w, W), (B, b*u), (g, gp*u)])
    L = q*((B+Y)*U+(B+Y/2)*dt(Y))+qdot*g*(A+Y)
    zero(U*diff(L,U)+W*diff(L,W)+qdot*diff(L,qdot)-L)
    P = diff(L,q)-dt(diff(L,qdot))
    F = (b*diff(L,B)+gp*diff(L,g))/q
    Ax = (dt(diff(L,U))-diff(L,A))/q
    wx_scaled = (dt(diff(L,W))-diff(L,w))/Q
    j,h,ra,ry = symbols("j h r_A r_Y")
    values = {U:j+ra, W:Q*(h+ry)}
    sol = solve([Ax.subs(values)-j+ra, wx_scaled.subs(values)-h+ry], [ra,ry],dict=True)[0]
    def load(expr):
        return simplify(expr.subs(values).subs(sol))
    d, C = B+Y-g, B+Y/2-g
    Z = b*u+theta*C
    zero(sol[ra]+h)
    zero(sol[ry]-j+Z)
    zero(load(dt(B+Y))-(j+h-theta*d))
    zero(load(F)-b*(2*j-b*u-theta*d)-theta*gp*(A+Y))
    zero(load(P)-C*(2*j-Z)-Y*b*u/2+gp*u*(A+Y))
    zero(j*j+h*h-sol[ra]**2-sol[ry]**2-u*load(F)-theta*load(P))
    zero(load(P).subs({j:0,gp:0})+(B-g)*b*u+theta*C**2)
    # Removing the pressure term fails a nonstatic power test.
    if simplify(theta*load(P)).subs({q:1,qdot:3,j:0,B:1,g:0,w:0,u:0}) != -9:
        raise ArithmeticError("Missing work control")
    lapse, wx = symbols("lapse wx", positive=True)
    a = q**R(1,3)
    Lbath = (a*W**2/lapse-lapse*wx**2/a)/2
    zero((diff(Lbath,q)+diff(Lbath,lapse)/(3*q)).subs(lapse,1))


def limits():
    H,y,mu,e,r,D,u,B,b,V,Vp,bmax,k = symbols('H y mu e r D u B b V Vp bmax k')
    C = (B+D)/2
    P = -B*b*u-3*H*C*C
    du = -(1+3*H+b*b)*u-Vp-3*H*b*D
    dr = -4*H*r+u*u+(b*u+3*H*C)**2
    dE = u*du+Vp*u
    de = -H*(3*u*u+4*r+3*P)
    dH = y-2*mu*y*y-(1+e)*(3*u*u+4*r+3*P)
    zero(dE+dr-de)
    zero(dE-3*H*bmax**2*D**2/4+3*H*(u+b*D/2)**2+(1+b*b)*u*u
         +3*H*(bmax**2-b*b)*D**2/4)
    zero(2*H*dH-2*(1+e)*de+2*H*y*(2*mu*y-1))
    J = 4*V-u*u-3*P
    zero((dH+2*(e*(2+e)+mu*y*y-y)+y+2*e*e-(1+e)*J).subs(V,e-r-u*u/2))
    # Differentiate alpha=atan(aH) in conformal time, with a^2=1/y.
    H2 = e*(2+e)+mu*y*y-y
    angle_rate = (dH+H2)/(y+H2)
    zero((angle_rate+1-((1+e)*J-2*e**2)/(e*(2+e)+mu*y*y)).subs(V,e-r-u*u/2))
    hs,rs = 2*k/(1-k*k), 2*k*k/(1-k*k)
    zero(hs**2-rs*(2+rs))
    zero(rs-k*hs)
    zero(-4*hs*(1-k*(1+rs)/hs)+4*k)
    m, z = R(1,20), symbols("z")
    L = u*u/2+z*z+m*z*u
    delta = 3*H+b*b
    Ldot = diff(L,u)*du.subs(Vp,m*z)+diff(L,z)*m*u
    zero(Ldot+(1+delta-m*m)*u*u+m*m*z*z+m*delta*z*u+3*H*b*D*(u+m*z))
    # Exact rational slack, including both mixed quadratic forms.
    top, small, cap = R('0.0002'), R('1e-8'), R('1.9e-8')
    mix = R('.000016')
    tests = [cap*(2+cap)<top**2, m*(3*top+small**2)/2<mix,
             1-m*m-mix-R('.1')>R('.897'), m*m-mix-R('.0001')>R('.00238'),
             R(9,4)*(10+m*m*10000)<79, R('4.01')<R('4.3')*R('.95'),
             4+(60+R('.72'))*small**2 < R('4.01'),
             R('8.3')*top<R('.002'), (R('4.5')+79*small**2)*top<2,
             R('4.3')*(1+cap)<3000*(R('.002')-2*top),
             (R('4.5')*(1+cap)+237000*small**2)*top<4]
    tests.extend([cap+R('4.3')*(1+cap)*R('1e-10')/2<R('3e-8'),
                  4*top<R('.002'), 79*top*small**2<2])
    for form in (L-R('.95')*(u*u+z*z)/2, R('2.05')*(u*u+z*z)/2-L,
                 R('.897')*u*u+R('.00238')*z*z-R('.002')*L):
        M = Matrix([[diff(form,i,j) for i in (u,z)] for j in (u,z)])
        tests.extend([M[0,0]>0,M.det()>0])
    if not all(tests):
        raise ArithmeticError("Estimate failed")


if __name__ == "__main__":
    boundary()
    limits()
    print("PASS  Bath variation, pressure, power, constraint, limiting identities and rational margins")
