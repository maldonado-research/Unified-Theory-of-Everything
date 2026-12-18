"""Exact checks of the emitter action at the static identity."""
from itertools import combinations_with_replacement

import sympy as s


def require(condition, label):
    if not condition:
        raise AssertionError(label)


r, rho = s.symbols("r rho", positive=True)
eta = s.Symbol("eta", real=True)
f = 1+r**2
p = r**2/(3*f)
C = rho/(8*f)
E = eta**2*C
g0 = s.diag(-1, 1, 1, 1, 1)
uu = s.diag(1, 0, 0, 0, 0)
D = rho*s.diag(1, 0, p, p, p)
static = D-E*uu
K = static+C*g0
V = -((g0*static).trace()+3*C)/2


def sigma(B, Z):
    return -((K*B).trace()+(Z*(B-g0)).trace())/2-V


def check_stress():
    # Probe the action with independent inverse-metric perturbations. In these
    # orthonormal components W=I. The label lines stay at fixed spatial position.
    S = s.Matrix(5, 5, lambda i, j: s.Symbol("S%d%d" % tuple(sorted((i, j)))))
    require(s.cancel(sigma(g0, S)+C) == 0, "sigma Lagrangian on target")
    h, kinetic, potential = s.symbols("h kinetic potential")
    probes = list(combinations_with_replacement(range(5), 2))
    for i, j in probes:
        H = s.zeros(5)
        H[i, j] = H[j, i] = 1
        inverse = g0+h*H
        volume = 1/s.sqrt(-inverse.det())
        # ds/dt at fixed spatial label. kinetic = sum (dq/dt)^2/2,
        # potential = sum (omega*q)^2/2, held fixed under this variation.
        lapse = s.sqrt(-inverse.inv()[0, 0])
        b = s.sqrt(inverse[1:, 1:].det())
        require(s.simplify((volume*b/lapse)**2-1) == 0, "measure conversion")
        scalar = volume*sigma(inverse, S)
        bank = lapse*(kinetic/lapse**2-potential)
        stress_sigma = -2*scalar.diff(h).subs(h, 0)
        stress_bank = -2*bank.diff(h).subs(h, 0)
        require(s.cancel(stress_sigma-((static+S)*H).trace()) == 0,
                f"sigma stress {i},{j}")
        require(s.expand(stress_bank-(kinetic+potential)*H[0, 0]) == 0,
                f"line energy sign {i},{j}")
        total = stress_sigma+stress_bank.subs(potential, E-kinetic)
        require(s.cancel(total-((D+S)*H).trace()) == 0, f"total stress {i},{j}")
    return len(probes)


def check_margin():
    # For |eta|<=1 all the excesses below are nonnegative, in units of C.
    excess = [s.cancel(K[i, i]/C-1) for i in range(5)]
    expected = [5+8*r**2+(1-eta**2), 0]+[8*r**2/3]*3
    require(all(s.expand(x-y) == 0 for x, y in zip(excess, expected)), "K >= C I")
    # ||S||_op <= ||S||_F <= C/2 therefore gives M >= C I/2.
    # The worst direction can actually attain equality.
    loss = -C*s.diag(0, 1, 0, 0, 0)/2
    require(s.cancel((loss*loss.T).trace()-C**2/4) == 0, "Frobenius endpoint")
    require(s.cancel((K+loss)[1, 1]-C/2) == 0, "sharp radial margin")
    radial = K[1, 1]
    require(s.cancel(radial/(radial+E)-1/(1+eta**2)) == 0, "quiet radial speed")
    speed_floor = (C/2)/(C/2+E)
    require(s.cancel(speed_floor-s.Rational(1, 3)-2*(1-eta**2)/(3+6*eta**2)) == 0,
            "active speed bound")
    require(s.cancel(V/C-2-(1-eta**2)/2) == 0, "potential margin")
    # The largest interaction loss in V-Z:g0/2 aligns with g0.
    extremal = C*g0/(2*s.sqrt(5))
    require(s.cancel((extremal**2).trace()-C**2/4) == 0, "trace extremizer")
    require(s.cancel((extremal*g0).trace()/2-s.sqrt(5)*C/4) == 0, "trace bound")
    # Mixed stress divergence in the radial direction. Zero radial pressure
    # removes the density derivative even when rho and eta are nonconstant.
    acceleration = f.diff(r)/(2*f)
    require(s.cancel(rho*acceleration-3*rho*p/r) == 0, "stationary balance")
    residual = (rho-E)*acceleration-3*rho*p/r
    require(s.cancel(residual+E*acceleration) == 0, "bank weight in balance")


def check_oscillator():
    q, v, a, b, w, coupling, h = s.symbols("q v a b w coupling h")
    # An off-diagonal interaction probes the factor two in the contraction.
    U = s.zeros(5)
    U[0, 2] = U[2, 0] = 1
    L = sigma(g0+h*U, coupling*q*U)
    force = L.diff(q)
    require(force.subs(h, 0) == 0 and s.expand(force+coupling*h) == 0,
            "interaction vanishes on target, force sign off target")
    # Per label volume, proper time. v=dq/ds, a=dv/ds, Db cancels
    # in the line measure. Vary the bank plus the interaction L/b.
    line = (v*v-w*w*q*q)/2+L/b
    residual = line.diff(q)-a*line.diff(v, 2)
    acc = s.solve(residual, a)[0]
    require(s.cancel(acc+w*w*q-force/b) == 0, "Euler-Lagrange force")
    energy = (v*v+w*w*q*q)/2
    rate = v*energy.diff(q)+acc*energy.diff(v)
    require(s.cancel(b*rate-v*force) == 0, "proper energy rate")
    # A freely evolving tone of odd index has exactly the prescribed redshift.
    T, length, N = s.symbols("T length N", positive=True)
    n = s.Symbol("n", odd=True, positive=True)
    omega = n*s.pi/(length*N)
    tone = s.cos(n*s.pi*T/length)+2*s.sin(n*s.pi*T/length)
    require(s.expand(tone.diff(T, 2)/N**2+omega**2*tone) == 0, "proper frequency")
    require(s.trigsimp(tone.subs(T, T+length)+tone) == 0, "odd continuation")


def check_sign_controls():
    # Independent displacement and proper velocity for an arbitrary active mode.
    omega, omega1, gain, n = s.symbols("omega omega1 gain n", positive=True)
    q, v, phase, amp = s.symbols("q v phase amp", real=True)
    wave = q*s.cos(phase)+v*s.sin(phase)/omega
    velocity = omega*wave.diff(phase)
    active = s.trigsimp((velocity**2+omega**2*wave**2)/2)
    require(active == (omega**2*q*q+v*v)/2, "active energy constancy")
    reverse = {q: -q, v: -v}
    require(active.xreplace(reverse) == active, "sign invariance of energy")
    readout = eta*gain*wave/n
    require(s.expand(readout.xreplace(reverse)+readout) == 0, "readout reversal")
    spare_energy = (omega1*amp)**2/2
    transfer = s.Symbol("transfer")
    difference = -transfer*readout
    for state, multiplier in (({}, 0), (reverse, 2), ({q: 0, v: 0}, 1)):
        used = active.xreplace(state)
        amplitude = s.sqrt(2*(E-used))/omega1
        require(s.cancel(used+spare_energy.subs(amp, amplitude)-E) == 0,
                "constant total with or without readout")
        response = difference+transfer*readout.xreplace(state)
        require(s.expand(response-multiplier*difference) == 0, "expansion controls")


if __name__ == "__main__":
    count = check_stress()
    check_margin()
    check_oscillator()
    check_sign_controls()
    print(f"PASS  {count} metric variations, kinetic and potential margins, line force and sign controls")
