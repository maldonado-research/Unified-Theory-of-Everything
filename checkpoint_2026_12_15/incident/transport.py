"""Characteristic evolution from receiver to initial slice and back.

The moving interface uses the unmodified equations in return_wave/coupled.py.
The grids use receiver time, mapped to the actual null labels on each side.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson, solve_ivp
from scipy.interpolate import CubicSpline
from check_static import enclose
from receiver import Receiver, OFFSET, dust, potential, radial

def primitive(y, x, axis=0):
    return cumulative_trapezoid(y,x,axis=axis,initial=0.)

def norm(x):
    return np.max(np.abs(x))

def iterate(initial, step, tolerance=2.e-13):
    x = initial
    for _ in range(12):
        y = step(x)
        if norm(y-x) <= tolerance*max(norm(y), 1.e-20):
            return y
        x = y
    raise ArithmeticError('Iteration did not converge')


class Triangle:
    """One timelike boundary on increasing U and V, with V >= V(0)."""
    def __init__(self,u,v,kernel):
        self.u, self.v = u,v
        self.p = np.tril(kernel(u[:,None],v[None,:]))

    def solve(self, trace, data, backward):
        # data = integral of arriving derivative (backward) or initial ray (forward).
        base = np.tril(trace[None,:]+data[:,None]-data[None,:])
        def correction(field):
            c = primitive(self.p*field,self.v,1)
            diagonal = c.diagonal()[:,None] if backward else 0.
            raw = primitive(diagonal-c,self.u)
            return base+np.tril(raw-raw.diagonal()[None,:])
        field = iterate(base,correction)
        if backward:
            return field[:,0]
        return data-primitive(primitive(self.p*field,self.v,1).diagonal(),self.u)


class Transfer:
    def __init__(self,r):
        self.r = r
        t, m = r.t, r.m
        radius = radial()
        def outside(u,v):
            return potential(radius(OFFSET+(u-v)/2),m)/4
        def inside(u,v):
            a = np.tan((v-u)/2)
            return (1+a*a)*((m+3.75)/a**2-.25)/4
        self.wall = Triangle(r.U,r.V,outside)
        self.donor = Triangle(r.Ui,r.Vi,inside)
        self.vgap = np.r_[r.cut,np.linspace(r.cut[-1],r.V[0],len(t))[1:]]
        self.vcore = np.r_[-r.Ui[::-1],np.linspace(-r.Ui[0],r.Vi[0],len(t))[1:]]
        self.pg = outside(r.U[:,None],self.vgap[None,:])
        self.pc = inside(r.Ui[:,None],self.vcore[None,:])
        self.factor = r.ds/np.sqrt(r.R)

    def layer(self, Io, other, backward):
        """RK4 of the junction. Invert the exterior output or prescribe both inputs."""
        r = self.r
        vals = np.column_stack([r.R,r.ds,Io,other])
        mid = CubicSpline(r.t,vals)((r.t[:-1]+r.t[1:])/2)
        def rhs(state, values):
            R, ds, inc, drive = values
            if backward:
                drive -= dust(r.m,R,state,inc,0.,False)[1]
            rates, out, _ = dust(r.m,R,state,inc,drive,False)
            return ds*rates, drive if backward else out
        state = np.zeros((len(vals),5))
        output = np.zeros(len(vals))
        for i,h in enumerate(np.diff(r.t)):
            x = state[i]
            k1,output[i] = rhs(x,vals[i])
            k2 = rhs(x+h*k1/2,mid[i])[0]
            k3 = rhs(x+h*k2/2,mid[i])[0]
            k4 = rhs(x+h*k3,vals[i+1])[0]
            state[i+1] = x+h*(k1+2*k2+2*k3+k4)/6
        output[-1] = rhs(state[-1],vals[-1])[1]
        return 2*state[:,:2].T/np.sqrt(r.R), output

    def inverse(self):
        r = self.r
        f = self.wall.solve(r.hidden[1],r.hidden[0],True)

        # V <= V(activation). Integrate backwards in V to the exterior dust face.
        def gap(field):
            a = primitive(self.pg*field,self.vgap,1)
            return f[:,None]+primitive(a[:,[-1]]-a,r.U)
        ann = iterate(f[:,None],gap)
        Io = -r.dcut*primitive(self.pg*ann,r.U).diagonal()/self.factor
        ext = ann.diagonal()
        Oo = CubicSpline(r.t,ext)(r.t,1)/self.factor-Io
        traces, Ii = self.layer(Io,Oo,True)
        total = primitive(Ii*self.factor,r.t)
        fi = self.donor.solve(traces[1],total,True)

        # Continue the interior ray back in V, sampling Ti=0 exactly on grid.
        def core(field):
            b = primitive(self.pc*field,self.vcore,1)
            return fi[:,None]+primitive(b[:,[-1]]-b,r.Ui)
        phi = iterate(fi[:,None],core)
        a = primitive(self.pc*phi,self.vcore,1)
        b = primitive(self.pc*phi,r.Ui)
        edge = np.arange(len(r.t)), np.arange(r.n,-1,-1)
        du = CubicSpline(r.Ui,fi)(r.Ui,1)+a[:,-1]-a[edge]
        dv = -b[edge]
        data = phi[edge],du+dv
        x = -r.Ui
        grad = dv-du
        D = grad+.5/(np.sin(x)*np.cos(x))*data[0]
        W = (r.m+3)/np.sin(x)**2
        density = (data[1]**2+D**2+W*data[0]**2)/2
        band = simpson(density[::-1],x=x[::-1])
        cost = .5*data[0][-1]**2*impedance(r.ell,x[-1])
        # Two null sides of the initial triangle, see MINIMUM.md.
        def flux(u,v,h,prime,sign):
            X = (v-u)/2
            S = .5/(np.sin(X)*np.cos(X))
            W = (r.m+3)/np.sin(X)**2
            return (prime+sign*S*h/2)**2+W*h*h/4

        H = phi[:,r.n]
        self.top_trace = H.copy()
        Vc = self.vcore[r.n]
        hu = CubicSpline(r.Ui,fi)(r.Ui,1)+a[:,-1]-a[:,r.n]
        top = simpson(flux(r.Ui,Vc,H,hu,-1),x=r.Ui)
        short = slice(0,r.n+1)
        slant = flux(r.Ui[-1],self.vcore[short],phi[-1,short],-b[-1,short],1)
        side = simpson(slant,x=self.vcore[short])
        end = .5*H[-1]**2*impedance(r.ell,(Vc-r.Ui[-1])/2)
        excess = side+cost-end
        info = dict(band=band,tail=cost,minimum=top+end,excess=excess,
                    conservation=abs(top+side-band)/band,peak=norm(data[0]),
                    derivative=norm(data[1]),trace_error=norm(ext-traces[0])/norm(ext),
                    grad_error=norm(grad-CubicSpline(x[::-1],data[0][::-1])(x,1))/norm(grad))
        return data, info

    def optimum(self):
        """Weak optimizer from static data on the far null edge, after inverse()."""
        r = self.r
        top = self.top_trace
        u, v = r.Ui, self.vcore[:r.n+1]
        kernel = self.pc[:,:r.n+1]
        x = (v-u[-1])/2
        slope = impedance(r.ell,x[-1])-1/np.sin(2*x[-1])
        def ode(z,y):
            return [y[1], ((r.m+3.75)/np.sin(z)**2-.25/np.cos(z)**2)*y[0]]
        sol = solve_ivp(ode,(x[-1],x[0]),[top[-1],slope*top[-1]],t_eval=x[::-1],
                        method='DOP853',rtol=1.e-12,atol=1.e-19)
        assert sol.success
        base = top[:,None]+sol.y[0,::-1][None,:]-top[-1]
        def upward(field):
            c = primitive(field,v,1)
            return c[:,[-1]]-c
        def rightward(field):
            c = primitive(field,u)
            return c[[-1],:]-c
        phi = iterate(base,lambda field: base-upward(rightward(kernel*field)))
        edge = np.arange(len(u)), np.arange(r.n,-1,-1)
        du = CubicSpline(u,top)(u,1)+upward(kernel*phi)[edge]
        dv = sol.y[1]/2+rightward(kernel*phi)[edge]
        data = phi[edge], du+dv
        z = -u
        grad = dv-du+data[0]/np.sin(2*z)
        energy = (data[1]**2+grad**2+(r.m+3)*data[0]**2/np.sin(z)**2)/2
        cost = simpson(energy[::-1],x=z[::-1])+.5*data[0][-1]**2*impedance(r.ell,z[-1])
        return data, cost


    def forward(self, data):
        """Only position and time derivative on the Cauchy band are supplied."""
        r = self.r
        x = -r.Ui
        value, velocity = data
        # D'Alembert on Ti=0. Values at V >= -Ui(0) use the quiet front.
        integrated = primitive(velocity,r.Ui)
        front = np.maximum(0,r.n-np.arange(len(self.vcore)))
        free = ((value+integrated)[:,None]+(value-integrated)[front][None,:])/2
        edge = np.arange(len(r.t)), np.arange(r.n,-1,-1)
        def core(field):
            a = primitive(self.pc*field,self.vcore,1)
            raw = primitive(a[edge][:,None]-a,r.Ui)
            return free+raw-raw[front,np.arange(len(front))][None,:]
        phi = iterate(free,core)
        fi = phi[:,-1]
        # Compare with integration of just the outgoing derivative and potential.
        grad = CubicSpline(x[::-1],value[::-1])(x,1)
        a = primitive(self.pc*phi,self.vcore,1)
        alt = primitive((velocity-grad)/2+a[edge]-a[:,-1],r.Ui)

        # Coupled forward iteration. Use dust values at the moving boundaries.
        def propagate(inc):
            Io, Ii = inc
            traces, _ = self.layer(Io,Ii,False)
            def gap(field):
                c = primitive(primitive(self.pg*field,r.U),self.vgap,1)
                return (traces[0]+c.diagonal())[:,None]-c
            ann = iterate(traces[0][:,None],gap)
            arrived = self.donor.solve(traces[1],fi,False)
            inner = CubicSpline(r.t,arrived)(r.t,1)/self.factor
            outer = -r.dcut*primitive(self.pg*ann,r.U).diagonal()/self.factor
            return np.array([outer,inner]), ann[:,-1]
        inputs = iterate(np.zeros((2,len(x))),lambda inc: propagate(inc)[0],1.e-10)
        f = propagate(inputs)[1]

        # Release the zero-rate condition. Iterate scattering at the receiver.
        def arrive(I):
            y = r.solve(I)[0][1]
            return self.wall.solve(y,f,False)
        quiet = r.solve(np.zeros_like(x))[0][2]
        arriving = iterate(f,arrive,2.e-10)
        rate = r.solve(arriving)[0][2]
        return dict(cauchy_error=norm(alt-fi)/norm(value),
                    arrival_error=norm(arriving-r.hidden[0])/norm(r.hidden[0]),
                    quiet_peak=norm(quiet),rate_error=norm(rate)/norm(quiet))


def impedance(ell,x):
    """Log derivative of regular zero-frequency solution plus S on a static slice."""
    radius = float(np.tan(x))
    low, high = enclose(ell,radius,40)
    return float((low+high)/2)+(1+radius**2)/(2*radius)


def run(n,ell=20,eps=.025,replay=True):
    transfer = Transfer(Receiver(ell,eps,n))
    data,info = transfer.inverse()
    if replay:
        info.update(transfer.forward(data))
    return {k:float(v) for k,v in info.items()}


def reference(ell,n,info):
    """Check stored readings, allowing for numerical interpolation error."""
    import json
    from pathlib import Path
    raw = Path(__file__).with_name('REPLAY.json').read_text()
    values = json.loads(raw)[str(ell)][str(n)]
    for key,expected in values.items():
        if key in {'conservation','trace_error','grad_error'}:
            # Roundoff and small consistency errors have separate bounds.
            assert info[key]<dict(conservation=1.e-10,trace_error=4.e-6,grad_error=5.e-9)[key]
        else:
            assert np.isclose(info[key],expected,rtol=5.e-4,atol=1.e-12),(ell,n,key)


if __name__=='__main__':
    for n in [100,200,400,800]:
        print(n,run(n),flush=True)
