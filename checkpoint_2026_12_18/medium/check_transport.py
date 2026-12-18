"""Compare the integral solver with a direct double-null cell march."""
import numpy as np
from scipy.integrate import solve_ivp
from waves import CAP, MU, RE, rr, source, Window, Transmission


def F(r,m):
    return 1+r*r-m/r**2


class Geometry:
    """Integrate dr/dX and the lapse equation from the vacuum collar."""
    def __init__(self,c,ell):
        self.cloud = c
        def ode(X,y):
            r,N = y
            mass = c.enclosed(r)
            f = F(r,mass)
            return [N*np.sqrt(f),N*N*(r+mass/r**3)/np.sqrt(f)]
        self.x = np.linspace(-.00054,0.,131073)
        sol = solve_ivp(ode,(0.,self.x[0]),[RE,np.sqrt(F(RE,c.total_mass))],
                        method='DOP853',t_eval=self.x[::-1],
                        rtol=3.e-13,atol=1.e-15,max_step=1.e-6)
        assert sol.success
        self.r,N = sol.y[:,::-1]
        r = self.r
        m = c.enclosed(r)
        rho = 1.5*c.mass_gradient(r)/r**3
        self.shear = .5*N**2*rho
        self.geometry = N**2*self.base(r,m,ell)-.25*self.shear
        self.anchor = rr.tortoise(RE,MU)
        self.gap_x = np.linspace(-.00012,.00032,16385)
        # Subtract the exterior tortoise value at the common reference radius.
        def coord(x):
            assert min(x)*max(x)>=0
            ans = solve_ivp(lambda _,y:F(y,MU),(0.,x[-1]),[RE],t_eval=x,
                            method='DOP853',rtol=1.e-13,atol=1.e-15)
            assert ans.success
            return ans.y[0]
        left,right = self.gap_x[self.gap_x<0],self.gap_x[self.gap_x>=0]
        self.gap_r = np.r_[coord(left[::-1])[::-1],coord(right)]
        self.gap_p = F(self.gap_r,MU)*self.base(self.gap_r,MU,ell)

    @staticmethod
    def base(r,m,ell):
        # V/4 before matter terms, written with F and the lapse gradient.
        return .25*(ell*(ell+2)/r**2+3*(1+m/r**4)+.75*F(r,m)/r**2)

    def core(self,x):
        return np.interp(x,self.x,self.geometry,left=np.nan,right=np.nan)

    def shifted(self,x):
        return np.interp(x,self.x,self.shear,left=np.nan,right=np.nan)

    def gap(self,x):
        return np.interp(x-self.anchor,self.gap_x,self.gap_p,left=np.nan,right=np.nan)


def advance(old,first,areas,drive=0.):
    """From one null row to the next using the two transverse corners."""
    # d[j+1]=(1-A[j]/2)d[j] - A[j](old[j]+old[j+1])/2.
    # A[j] is the cell area times V/4 at the center. Evaluate the
    # triangular recurrence by an integrating factor along one row.
    assert len(areas)==len(old)-1
    half = .5*areas
    factor = np.cumprod(1-half)
    d = factor*(first-np.cumsum((half*(old[:-1]+old[1:])+drive)/factor))
    return old+np.r_[first,d]


def march(w,g,p,step=.25):
    """Use the original null traces of the worldlines, nodal launch and mass."""
    # Evolve the field at chi=0 and the two finite differences in shear.
    n = w.n
    # Core grid includes Cauchy segment and dust. Outer grid spans dust to wall.
    v = np.r_[-w.ui[::-1],np.linspace(-w.ui[0],w.vi[0],4*n+1)[1:],w.vi[1:]]
    V = np.r_[w.cut,np.linspace(w.cut[-1],w.V[0],3*n+1)[1:],w.V[1:]]
    z,y = 5*n,4*n
    xmid,dx = (v[:-1]+v[1:])/2,np.diff(v)
    Xmid,dX = (V[:-1]+V[1:])/2,np.diff(V)
    core,gap = np.zeros((len(v),3)),np.zeros((len(V),3))
    D,W,back = np.zeros((3,n+1,3))
    r = np.interp(.5*(w.vi-w.ui),g.x,g.r)
    a = np.interp(.5*(w.V-w.U)-g.anchor,g.gap_x,g.gap_r)
    assert np.max(abs(r-w.dust.R))<1.e-10 and np.max(abs(a-w.a))<1.e-10
    assert np.max(abs(np.interp(-w.ui,g.x,g.r)-w.start))<1.e-10
    for j in range(n):
        i = j+1
        u,U = .5*(w.ui[i]+w.ui[j]),.5*(w.U[i]+w.U[j])
        h,H = w.ui[i]-w.ui[j], w.U[i]-w.U[j]
        # Cauchy edge. Only the upper half of the first cell is evolved.
        first = np.array([p[i]-p[j],0.,0.])
        first[:2] -= .25*h*h*(p[i]+p[j])*np.array([g.core(-u),step*g.shifted(-u)])
        s = slice(n-j,z+j)
        x = (xmid[s]-u)/2
        area = h*dx[s]*g.core(x)
        diff = h*dx[s]*step*g.shifted(x)
        drive = 0.
        for order in range(3):
            old = core[n-j:z+i,order]
            new = advance(old,first[order],area+order*diff,drive)
            drive = .5*(order+1)*diff*(old[1:]+new[:-1])
            old[:] = new
        core[n-i] = [p[i],0.,0.]
        # Time integrals of incoming null derivatives at the dust. Each
        # old face gains the potential term from a half-cell.
        x0,X0 = .5*(xmid[z+j]-u),.5*(Xmid[j]-U)
        assert g.shifted(x0)==0.  # dust stays in the vacuum collar
        A = core[z+j]-D[j]
        B = gap[i]-gap[j]
        rmid = (r[i]+r[j])/2
        tau = np.sqrt(F(rmid,MU)*H*dX[j])
        normal = lambda m: np.sqrt(F(rmid,m)*tau**2+(r[i]-r[j])**2)
        jump = 1.5*(normal(w.mass)-normal(MU))/(2*rmid)
        q = jump-.5*(h*dx[z+j]*g.core(x0)+H*dX[j]*g.gap(X0))
        D[i] = (D[j]*(1+.5*q)+A+B)/(1-.5*q)
        back[i] = back[j]+B-.5*H*dX[j]*g.gap(X0)*.5*(D[j]+D[i])
        core[z+i] = D[i]
        # Advance the exterior and reflect at the outer wall by n(h)=0.
        s = slice(i,y+j)
        area = H*dX[s]*g.gap((Xmid[s]-U)/2)
        for order in range(3):
            old = gap[i:y+i,order]
            old[:] = advance(old,D[i,order]-old[0],area)
        amid = (a[i]+a[j])/2
        wall = 1.5*np.sqrt(F(amid,MU)*(w.t[i]-w.t[j])**2+(a[i]-a[j])**2)/amid
        q = wall-H*dX[y+j]*g.gap(.5*(Xmid[y+j]-U))
        W[i] = (W[j]*(1+.5*q)+2*(gap[y+j]-W[j]))/(1-.5*q)
        gap[y+i] = W[i]
    return np.array([D,W,back])


def compare(name,mass,ell,align,grids):
    c = source(name,mass,steps=240)
    g = Geometry(c,ell)
    print("profile",name,"mass",mass,"ell",ell,"alignment",align,flush=True)
    for n in grids:
        w = Window(c,n)
        p = w.data(align)
        base,one,two = np.moveaxis(march(w,g,p),2,0)
        y = []
        for chi in (0.,.5):
            a = Transmission(w,ell,chi)
            a.solve(p)
            y.append([a.D,a.B,a.reflected])
            del a
        test = np.array([base,base+2*one+two])
        ref = np.asarray(y)
        errs = np.max(abs(test-ref),axis=(0,2))
        delta = np.diff(ref[:,1],axis=0)
        peak = np.max(abs(delta))
        contrast = 2*one[1]+two[1]
        residual = np.max(abs(contrast-delta))
        curvature = np.max(abs(two[1]))/np.max(abs(contrast))
        print(n,"absolute dust, wall and return differences",*errs,
              "wall shear contrast",peak,"fractional discrepancy",residual/peak,
              "direct contrast",np.max(abs(contrast)),"nonlinearity",curvature,flush=True)
        yield np.r_[errs,residual/peak,np.max(abs(contrast)),curvature]


def differences(name):
    g = Geometry(source(name,CAP,steps=240),20)
    for n in (200,400,800):
        w = Window(g.cloud,n)
        p = w.data('rays')
        _,one,two = np.moveaxis(march(w,g,p),2,0)
        s = np.max(abs((2*one[1]+two[1])*w.factor))
        d = np.max(abs(two[1]*w.factor))
        print(name,n,"shear contrast",s,"second difference",d,"ratio",d/s,flush=True)
        assert np.argmax(abs(two[1]*w.factor))==n
        yield np.array([s,d,d/s])
        if n==400 and name=='BC':
            # Enlarge the parameter step to make a direct subtraction
            # numerically resolvable, purely as an algebra and solver control.
            step = 1.e5
            direct = march(w,g,p,step)[1,:,2]
            ref = [Transmission(w,20,q).solve(p) for q in (0.,step,2*step)]
            err = np.max(abs(ref[0]+ref[2]-2*ref[1]-direct*w.factor))
            print("large-step second difference relative error",err/np.max(abs(direct*w.factor)))
            assert err/np.max(abs(direct*w.factor))<.005


if __name__=='__main__':
    for vals in [list(compare("AC",CAP,20,"rays",(50,100,200,400))),
                 list(compare("BS",9.,60,"fixed",(100,200,400)))]:
        a = np.array(vals)
        ratios = a[:-1,:2]/a[1:,:2]
        assert np.all((ratios>3.95)&(ratios<4.05))
        assert a[-1,0]<9.e-11 and a[-1,1]<2.6e-10
        assert max(a[:,2])<2.e-14 and a[-1,3]<2.e-4
    for name,target in [('AS',1.25679e-9),('AC',4.30140e-10),
                        ('BS',4.53788e-10),('BC',7.75584e-11)]:
        a = np.array(list(differences(name)))
        ratios = (a[0]-a[1])/(a[1]-a[2])
        assert np.all((ratios>3.8)&(ratios<4.2))
        assert np.max(abs(a[1]/a[2]-1))<.0003
        assert abs(a[-1,2]/target-1)<1.e-4
