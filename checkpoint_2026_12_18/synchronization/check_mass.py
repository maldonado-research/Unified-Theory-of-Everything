"""A finite-window necessary mass estimate from only the central radial interval."""
from check_stress import data, stresses
from predict import np, rr
from scipy.integrate import simpson


def estimate(n):
    _,field,m = data(25*n)
    k,b = m+3,2.4e-5
    # Each full backward cone lies inside the tested Cauchy band.
    x = np.linspace(field.t[0]+1.05*b,field.t[-1]-1.05*b,n+1)
    f = 1/np.cos(x)**2
    values = []
    packets = []
    span = 1+1/(21*np.sin(np.pi/14))
    for xi in x:
        out,s,_ = stresses((xi,field,m),6*n,1)
        R,B,T,M,nr,na = out.transpose(1,0,2)
        # The two polar angles have Y values 1 and 1-span. Tangential mean
        # pressure is (B-kT/3)Y, radial pressure RY and radial flux nr*Y.
        packets.append((span/2)*np.maximum.reduce([abs(R),abs(B-k*T/3),abs(nr)]))
        R,B,T,M,nr,na = np.diff(out,axis=2).transpose(1,0,2)/(b*np.diff(s))
        # At the pole Y=1, gradient=0, Hess=-k/3 I. The other two
        # blocks bound every direction by the addition theorem.
        scalar = R**2+3*(B-k*T/3)**2+2*nr**2
        vector = (2*k/3)*(M*M+na*na)
        shear = (2*k*(k-3)/15)*T**2
        bound = np.maximum.reduce([scalar,vector,shear])
        values.append([scalar.max(axis=1),bound.max(axis=1)])
    radial = (np.tan(x)**3*f)[:,None,None]
    result = (16/3)*simpson(radial*np.array(values),x=x,axis=0)
    clocks = result[0]
    changing = ((2/3)*simpson(radial*np.array(packets),x=x,axis=0)).max(axis=1)
    static = (2/3)*simpson(radial[:,:,0]*np.array(packets).max(axis=2),x=x,axis=0)
    assert np.all(static>=changing*(1-1.e-13))
    assert np.allclose(clocks,result[1],rtol=1.e-11)
    print('spherical',*changing,'stationary',*static,'spherical ratios',*(rr.MU/changing),flush=True)
    print(n,'interval',*np.tan(x[[0,-1]]),'pole mass',*result[0],
          'Bessel sample envelope',*result[1],'nominal amplitude ratios',*(rr.MU/result[0]),flush=True)
    return np.array([clocks,changing,static])


if __name__=='__main__':
    rows = np.array([estimate(n) for n in (16,32,64)])
    print('changes',rows[:-1]/rows[-1]-1)
    assert np.max(abs(rows[0]/rows[2]-1))<.04
    assert np.max(abs(rows[1]/rows[2]-1))<.004
    assert np.max(abs(rows[-1,:,2]/[1.46e25,2.689e5,2.699e5]-1))<.001
    assert np.max(abs(rows[-1,1]/[6.9724e11,3.1607e7,2.6891e5]-1))<.0005
