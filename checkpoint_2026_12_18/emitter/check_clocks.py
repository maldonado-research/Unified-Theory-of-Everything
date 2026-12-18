"""A local stress and oscillator spectrum from the reconstructed degree-20 wave."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.special import beta

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'checkpoint_2026_12_15'/'incident'))
from transport import Receiver, Transfer

if not __debug__:
    raise RuntimeError("Enable checks")

b0 = 2.4e-5
length = 32*b0


def initial(n):
    rec = Receiver(20, .025, n)
    data, _ = Transfer(rec).inverse()
    x = -rec.Ui[::-1]
    assert (rec.Ui+rec.Vi).max()/2 < length-b0*2
    spline = make_interp_spline(x, np.array(data).T[::-1], k=5)
    spline.extrapolate = False
    return (x[0]+x[-1])/2, spline, rec.m


def pressure(data, steps, shrink=1):
    x, field, m = data
    b = b0/shrink
    h = b/steps
    grid = x+h*np.arange(-steps-3, steps+4)
    pot = (m+3.75)/np.sin(grid)**2-.25/np.cos(grid)**2
    # Evolve phi, phi_x, phi_xx together on shrinking domains.
    # This avoids differencing nearly equal evolved values twice.
    dpot = -2*(m+3.75)*np.cos(grid)/np.sin(grid)**3-.5*np.sin(grid)/np.cos(grid)**3
    ddpot = ((m+3.75)*(6/np.sin(grid)**4-4/np.sin(grid)**2)
             -.25*(6/np.cos(grid)**4-4/np.cos(grid)**2))
    initial_jet = np.array([field(grid,i).T for i in range(3)])
    assert np.isfinite(initial_jet).all()
    y, yt = initial_jet[:,0], initial_jet[:,1]

    def advance(y, j):
        a, c, d = y[:,1:-1]
        sl = slice(j+1, -j-1)
        source = pot[sl]*y[:,1:-1]
        source[1] += dpot[sl]*a
        source[2] += 2*dpot[sl]*c+ddpot[sl]*a
        return y[:,2:]+y[:,:-2]-h*h*source

    old = y
    y = .5*advance(old,0)-h*yt[:,1:-1]
    jets = [old[:,steps+3], y[:,steps+2]]
    for j in range(1,steps+1):
        y,old = advance(y,j)-old[:,2:-2],y
        jets.append(y[:,steps+2-j])
    values = np.array(jets)
    rates = np.vstack([yt[:,steps+3],(values[:-2]-values[2:])/(2*h)])
    phi, px, pxx = values[:-1].T
    vt, vx = rates.T[:2]
    r = np.tan(x)
    f = 1+r*r
    N = np.sqrt(f)
    L = 1/(2*r*m)
    a, ax = 1.5*f/r, 1.5*f*(1-1/r**2)
    W = f*(r*r-m)/(2*r*r)
    g = m*r**1.5
    o, j, k = g*phi, g*(px+a*phi), g*(pxx+2*a*px+(a*a+ax)*phi)
    v, w = g*vt, g*(vx+a*vt)
    F = L*((m/(3*r*r)-1)*o+j/r)
    C = -F/2+L*(k-(a+r)*j+W*o)/f
    A, B = -3*F/f, -(C+2*F)/f
    u, t = -L*(m+3)*(j-r*o)/(f*r*r), N*B/r
    R, H, M = -2*L*m*v/(f*r*r), 2*L*(w/r-v)/f**2, -L*(w-r*v)/(r*N**3)
    # Normalized harmonic. Frobenius norm in static orthonormal frame, integrated over angles.
    weights = np.sqrt([1,3,2*(m+3),2,2*(m+3)])
    s = np.linspace(1.,0.,steps+1)
    d = (s*(1-s))**8/(b*beta(9,9))
    dd = 8*(1-2*s)*(s*(1-s))**7/(b*b*beta(9,9))
    out = np.column_stack((A*dd+R*d, B*dd+H*d, M*d, u*d, t*d))*weights
    return out[::-1], r, A[0]**2+3*B[0]**2


def spectrum(data, steps, shrink=1):
    signal, r, norm2 = pressure(data,steps,shrink)
    size = 32*steps*shrink
    cell = np.zeros((size,5))
    cell[:steps+1] = signal
    odd = np.arange(1,size,2)
    tones = np.fft.rfft(np.vstack([cell,-cell]),axis=0)[odd]/size
    power = np.sum(abs(tones)**2,axis=1)
    assert np.isclose(power.sum(), 2*np.mean(np.sum(cell**2,axis=1)),rtol=2e-14)
    spent = np.pi**2/(2*length**2*(1+r*r))*odd**4*power
    cost = spent.sum()
    b = b0/shrink
    scaled = cost*b**7*np.pi**2*(1+r*r)/(length*norm2)
    return cell, tones, power, cost, scaled, r


def replay(cell, tones, count):
    size = len(cell)
    yf = np.zeros((size+1,5),dtype=complex)
    yf[1:2*count:2] = size*tones[:count]
    return np.fft.irfft(yf,axis=0)[:size]


def metrics(data,steps,shrink=1):
    cell,tones,power,cost,scaled,r = spectrum(data,steps,shrink)
    print("r", r, "time grid", steps, "b", b0/shrink, "energy",cost, "scaled",scaled)
    norm = np.linalg.norm(cell)
    peak = np.linalg.norm(cell,axis=1).max()
    errors = []
    for count in [32,64,128,256,512]:
        y = replay(cell,tones,count)
        error = np.linalg.norm(cell-y)/norm
        tail = np.sqrt(power[count:].sum()/power.sum())
        assert abs(error-tail)<1.e-13
        leak = np.max(np.linalg.norm(y[steps+1:],axis=1))/peak
        errors.append(error)
        print(count,"relative L2 error",error,"outside switch / peak",leak)
    return np.array([cost,scaled,*errors])


def check():
    results = []
    for n in [200,400,800]:
        data = initial(n)
        result = metrics(data,512)
        assert 2.0925e38 < result[0] < 2.093e38
        assert .005080 < result[4] < .005082
        assert 3.85e-5 < result[5] < 3.87e-5
        results.append(result)
    assert np.ptp([row[0] for row in results]) < 5e-5*result[0]
    coarse = metrics(data,256)
    assert abs(coarse[0]/result[0]-1)<2.e-6
    cell,tones,power,cost,scaled,r = spectrum(data,512)
    # Actual proper-time evolution from a quiet point one quarter cell before onset.
    modes = np.arange(1,512,2)
    N = np.hypot(1,r)
    omega = modes*np.pi/(length*N)
    prepared = tones[:256]*modes[:,None]*np.exp(-.25j*np.pi*modes[:,None])
    q, p = prepared.real,-omega[:,None]*prepared.imag
    assert abs(.5*np.sum(p*p+(omega[:,None]*q)**2)/cost-1)<.0001
    samples = np.arange(0,len(cell)*3//4,13)
    angles = np.outer(N*length*(samples/len(cell)+.25),omega)
    evolved = np.cos(angles)@(q/modes[:,None])+np.sin(angles)@(p/(modes*omega)[:,None])
    projected = replay(cell,tones,256)
    peak = np.linalg.norm(cell,axis=1).max()
    assert np.max(abs(evolved-projected[samples]))/peak<2.e-12
    precursor = np.linalg.norm(projected[513:],axis=1).max()/peak
    assert 3.45e-5 < precursor < 3.47e-5
    # Use opposite peculiar velocities on the preparation slice.
    reversed_y = np.cos(angles)@(q/modes[:,None])-np.sin(angles)@(p/(modes*omega)[:,None])
    assert np.linalg.norm(reversed_y-cell[samples])>1.3*np.linalg.norm(cell[samples])
    limit = 588107520/437
    prev = cost
    for shrink in (2,4,8,16,32):
        _,_,_,cost,scaled,r = spectrum(data,256,shrink)
        print('shrink',shrink,'cost ratio',cost/prev,'scaled',scaled,'limit',limit)
        assert 128 < cost/prev < 164
        prev = cost
    assert 128 < cost/(spectrum(data,256,16)[3]) < 130
    assert .989 < scaled/limit < .990


if __name__ == '__main__':
    check()
