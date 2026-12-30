"""Mixed scalar transfer from circular streams relative to the soft fluid control."""
from functools import cache
from sympy import I, Matrix, S, symbols, diff, cancel

k,s,n = symbols('k s n')
r = symbols("r",positive=True)
f = 1+r**2
c = 1+r**2/(3*f)
m = k-3
V = f/r**2*(k+S(3)/4-r**2/4)
X,P,Y,Q = symbols('X P Y Q')


def metric(x,p,sign):
    """Scalar vacuum data (master field, x derivative), frequency +s or -s."""
    def radial(z):
        return diff(z,r)+(p*diff(z,x)+(s**2+V)*x*diff(z,p))/f
    # Return amplitudes multiplied by r^(3/2).
    h = p+(r/2+3/(2*r))*x
    H = cancel(m*x/6 + r*h/2)
    A = cancel(H-3*r*h/4-r*r*radial(h)/2)
    B = sign*s*r*r*h/f
    return A,B,H,cancel(radial(A)-3*A/(2*r)),cancel(radial(H)-3*H/(2*r))


def orbit_amplitudes(g):
    a,B,h,da,dh = g
    return tuple(map(cancel,(f*a-r**2*h, -f*B, f*da-r**2*dh+2*r*h/f,
                            a-(2-r**2/f)*h)))


def soft(g):
    a,B,h,da,dh = g
    force = -s*B/f-da+r**2/f*dh+3*c*r/f*h
    M = Matrix([[(s**2-1-4*r**2-k/3)/f**2, k*c*r/f],
                [1/r,s**2]])
    return tuple(M.inv()*Matrix([force,-f*a/r**2]))


def streams(g):
    h,hp,hr,hj = orbit_amplitudes(g)
    z=s+I*n
    force=hp+I*n*h/(2*r)
    J=-I*n*h/z
    P=(-4*force/f-z*hr)/(z**2+4)
    R=(z*force-f*hr)/(z**2+4)+J/(2*r)
    T=(hj+hr/(2*r))/z+P/(2*r)
    W=-2*h*I*n/(r**2*z)
    return R,P,J,-I*n*T+W


@cache
def responses():
    g=metric(X,P,1)
    test=metric(Y,Q,-1)
    a,B,h,da,dh=test
    vh,vp,vr,vj=orbit_amplitudes(test)
    R,L,J,W=streams(g)
    kinetic=-(vr*R+vp*L+vj*J+vh*W)/f
    xi,eta=soft(g)
    fluid=(-da+r**2/f*dh+3*c*r/f*h+s*B/f)*xi-k*c*a*eta
    contact=-(5-r**2/f)*r**2/f*g[2]*h-g[1]*B
    return kinetic,fluid,contact


def shell(ell,r0,s0,x,p,y,q):
    a,b,d=responses()
    sub={r:r0,k:ell*(ell+2),s:s0,X:x,P:p,Y:y,Q:q}
    a,b,d=[v.xreplace({i:S(j) for i,j in sub.items()}) for v in (a,b,d)]
    return cancel(9/(k*m*r**3).subs(sub)*(sum(a.subs(n,j) for j in range(-ell,ell+1,2))/(ell+1)-b+d))
