"""Identities and interval checks in QUANTUM.md. The field is prescribed."""
import sympy as sp
from mpmath import iv


def zero(expression):
    assert sp.simplify(expression) == 0, expression


def oscillator():
    h, w, lam, b = sp.symbols('h w lam b', positive=True)
    q, p, G, f, phi = sp.symbols('q p G f phi', real=True)
    X = w*q - lam*G
    H = (X*X+p*p)/2
    A = (X+sp.I*p)/sp.sqrt(2*h*w)

    def driven(z):
        return sp.diff(z,q)*p-sp.diff(z,p)*w*X+sp.diff(z,G)*f

    zero(driven(A)+sp.I*w*A+lam*f/sp.sqrt(2*h*w))
    zero(driven(H)+lam*f*X)
    # Number-state expectation and variance, including the adjacent
    # matrix elements. Here the real displacement b is obtained by a phase.
    a = sp.zeros(7)
    for n in range(1,7):
        a[n-1,n] = sp.sqrt(n)
    new = sp.exp(-sp.I*phi)*a + b*sp.eye(7)
    number = (sp.exp(sp.I*phi)*a.T + b*sp.eye(7))*new
    for n in range(6):  # leave a spare level above every test state
        zero(number[n,n]-n-b*b)
        zero((number*number)[n,n]-number[n,n]**2-b*b*(2*n+1))
    z=sp.Symbol('z', positive=True)
    zero(2/(sp.exp(2*z)-1)+1-sp.coth(z).rewrite(sp.exp))
    # Complete the square, using I = integral Z and K = integral Z².
    Z, Zp, L, t, I, K = sp.symbols('Z Zp Lambda t I K', real=True)
    zero(Z*(Z+Zp/L) - Z**2 - sp.diff(Z**2/(2*L),Z)*Zp)
    diff=I+Z/L
    optimum=diff/(t+2/L)
    squares=K-2*optimum*I+t*optimum**2+(Z-2*optimum)**2/(2*L)
    zero(squares-(K+Z**2/(2*L)-diff**2/(t+2/L)))


def spectral():
    L, w, D, h = sp.symbols('Lambda omega D h', positive=True)
    density = 2*L**2/(sp.pi*(w*w+L**2))
    cap = D**2*density/2
    low0 = L*D**2*sp.atan(w/L)/sp.pi
    low1 = L**2*D**2*sp.log(1+(w/L)**2)/(2*sp.pi)
    zero(sp.diff(low0,w)-cap)
    zero(sp.diff(low1,w)-w*cap)
    zero(low0.subs(w,0)+low1.subs(w,0))
    zero(sp.limit(low0,w,sp.oo)-L*D**2/2)
    x=sp.Symbol('x',positive=True)
    # At w=Lambda*tan(x), 0<x<pi/2.
    E=L*D**2*x/sp.pi
    zero(1+sp.tan(x)**2-1/sp.cos(x)**2)
    zero(h*(-L**2*D**2*sp.log(sp.cos(x))/sp.pi)/E**2
         +sp.pi*h/D**2*sp.log(sp.cos(x))/x**2)
    zero(sp.diff(-sp.log(sp.cos(x))-x*x/2,x,2)-sp.tan(x)**2)
    # Derivative test for the monotone duration factor.
    num=x*sp.tan(x)+2*sp.log(sp.cos(x))
    zero(sp.diff(-sp.log(sp.cos(x))/x**2,x)*x**3-num)
    zero(sp.diff(num,x)*sp.cos(x)**2-(x-sp.sin(2*x)/2))
    # Vacuum force primitive and particle number near zero.
    zero(sp.diff(h*low1/D**2,w)-h*w*density/2)
    zero(sp.limit(density/(2*h),w,0)-1/(sp.pi*h))
    # The logarithmic term for readout at nonzero velocity.
    t, left, right = sp.symbols('t left right', positive=True)
    amp = right*sp.exp(sp.I*w*t)-left
    zero(sp.expand_complex(amp*sp.conjugate(amp))
         -(left**2+right**2-2*left*right*sp.cos(w*t)))
    mass_above = sp.log(1+L**2/w**2)/2
    zero(sp.diff(mass_above,w)+L**2/(w*(w**2+L**2)))
    zero(sp.limit(mass_above,w,sp.oo))
    zero(sp.limit(mass_above.subs(w,1/t)-sp.log(L*t),L,sp.oo))
    # Independent exponential drive at the bath relaxation rate.
    grid=sp.Symbol('r',positive=True)
    power = (density*D**2*L**2/(2*(L**2+w**2))).subs(w,L*grid)*L
    # Verify elementary primitives and endpoints independently.
    m0=L*D**2/(2*sp.pi)*(sp.atan(grid)+grid/(1+grid**2))
    m1=h*L**2*D**2/(2*sp.pi)*grid**2/(1+grid**2)
    zero(sp.diff(m0,grid)-power)
    zero(sp.diff(m1,grid)-h*L*grid*power)
    zero(sp.limit(m0,grid,sp.oo)-m0.subs(grid,0)-L*D**2/4)
    zero(sp.limit(m1,grid,sp.oo)-m1.subs(grid,0)-h*L**2*D**2/(2*sp.pi))
    # Bounds on removed high frequencies after integration by parts.
    B, theta = sp.symbols('B theta',positive=True)
    tail_E = L**2*B**2/(3*sp.pi*w**3)
    tail_V = L**2*B**2/sp.pi*(h/(2*w**2)+2*theta/(3*w**3))
    zero(-sp.diff(tail_E,w)-L**2*B**2/(sp.pi*w**4))
    zero(sp.diff(tail_V,w)-(h*w+2*theta)*sp.diff(tail_E,w))


def thresholds():
    iv.dps=40
    D=iv.mpf('0.0012')
    eps=iv.mpf('0.01')
    for duration,lo,hi in [('0.1','3.9548','3.9549'),
                           ('1','7.2517','7.2518'),
                           ('10','9.0618','9.0619'),
                           (None,'9.1673','9.1674')]:
        if duration:
            x=iv.pi/(iv.mpf(duration)+2)
            coeff=-iv.log(iv.cos(x))/x**2
        else:
            coeff=iv.mpf('0.5')
        critical=eps**2*D**2/(iv.pi*coeff)
        assert iv.mpf(lo)*iv.mpf('1e-11') < critical < iv.mpf(hi)*iv.mpf('1e-11')
        print('Lambda L',duration or 'unrestricted','necessary h ceiling',critical)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    oscillator()
    spectral()
    thresholds()
    print('Driven oscillator, energy moments, continuum bounds and thresholds passed')
