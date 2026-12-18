"""Read the diagonal of the causal response from short tensor pulses."""
from waves import Window, Transmission, source, bump, np
from scipy.special import beta

AREA = 4**6*beta(7,7)


def sample(w,ell,chi):
    v = Transmission(w,ell,chi)
    dt = np.ptp(w.t)
    p = bump((w.t-w.t[0])/dt)
    v.solve(p)
    assert p[-1]==0 and max(v.residuals)<2.e-12
    return v.B[-1]/(2*dt*AREA)


def compare():
    c = source('AS')
    time = .00075
    keys = [(2,0.),(20,0.),(2,.25),(20,.25)]
    data = []
    for dt in [8.e-5,2.e-5,5.e-6,1.25e-6,3.125e-7]:
        w = Window(c,times=np.linspace(time-dt,time,101))
        y = np.array([sample(w,j,chi) for j,chi in keys])
        diag = np.array([w.diagonal(j*(j+2),chi)[-1] for j,chi in keys])
        print('duration',dt,'measured',y,'exact limit',diag,'error',y-diag,flush=True)
        data.append(y)
    return np.array(data),diag


if __name__=='__main__':
    rows,d = compare()
    err = np.max(abs(rows-d),axis=1)
    assert 3.9<min(err[:-1]/err[1:])<=max(err[:-1]/err[1:])<4.1
    assert err[-1]<1.4e-6
    ext = (4*rows[-1]-rows[-2])/3
    assert np.max(abs(ext-d))<6.e-9
    assert np.isclose(d[0]-d[1],d[2]-d[3],rtol=1.e-12)
    assert 2.7e-5<d[0]-d[2]<2.8e-5
    print("extrapolation error",ext-d)
