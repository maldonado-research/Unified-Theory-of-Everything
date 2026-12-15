"""Compare the analytical saturation jump in JOINS.md with one-sided samples."""
import numpy as np
from inversion import MU, R0, donor, trajectory, advance, equations, wall_law

if not __debug__:
    raise RuntimeError("Enable assertions")


def jump(grid, ell=20, geometry=None):
    blocks, data, _, report = geometry or trajectory(0, grid, early=True)
    t = np.array([y[-1] for y in data])
    i, j = np.searchsorted(t, report["joins"][:2])
    law = wall_law(ell, True)
    state = equations(ell)[1][9:].copy()
    mem = np.zeros(1, complex)
    state[8:10] = -2*data[i][4]/3, -4*data[i][5]/3
    Y = {}
    for step in range(i+1, j+7):
        state = advance(law,state,mem,blocks[step-1],0.,0.)
        a = data[step][0]
        q = ell*(ell+2)-3+6*MU/a**2
        Y[step] = a**1.5*q*law(np.r_[data[step][:9],state],0,0.,True)[1]
        if step == j:
            at_join = state.copy()
    a, H, phi, u, X, d, Z, E = data[j][:8]
    chi, mom, dd = at_join[[2, 5, 9]]
    c = a/4.7
    R = (.5*X**2+d+R0+E)/c**4
    hm = 4*R/3
    beta = -1-R-donor.potential(phi)[0]-.5*u**2
    k = ell*(ell+2)
    q = k-3+6*MU/a**2
    K = k/a**2
    gain = k*(k-3)/(3*a**3*q*q)
    assert abs(d-2.6e-6)<1.e-18 and 0<phi<8.e-7
    assert chi < -2.e-5 and -3.51e-6 < dd < -2.89e-6
    v = mom/hm
    dprime = .01*X**2
    ratio = phi/.00004
    Fjump = 300/c**4*X*(1-ratio**2*(3-2*ratio))*(dprime/2.e-7)**2
    bracket = u*(-2*beta+K/(9*hm))*dd/dprime + K/(3*hm)*(chi+4*u*v/3)
    predicted = -3*a*a*Fjump*bracket/(q*gain)

    def one_side(sign):
        ids = j + sign*np.arange(7)
        x = t[ids]-t[j]
        delta = [Y[h]-Y[j] for h in ids]
        coef = np.linalg.solve(np.vander(x/x[-1],increasing=True),delta)
        return 2*coef[2]/x[-1]**2

    observed = one_side(1)-one_side(-1)
    return predicted, observed, observed/predicted-1, chi, dd


if __name__ == "__main__":
    coarse, fine = jump(1), jump(2)
    assert 77_978_000 < fine[0] < 77_980_000
    assert abs(coarse[0]/fine[0]-1) < 1.e-7
    assert abs(coarse[2]) < 5.e-5 and abs(fine[2]) < 5.e-6
    assert abs(fine[2]) < abs(coarse[2])/5
    print("Saturation jump, prediction and one-sided samples", float(fine[0]), float(fine[1]))
