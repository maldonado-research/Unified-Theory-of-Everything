"""Linear expansion change from a scalar master trace at the first interior dust V."""
from copy import copy
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "checkpoint_2026_12_18" / "synchronization"))
from predict import rr, iterate, primitive, norm


def direct(m, R):
    """Coefficient multiplying the integrated interior drive in the five dust states."""
    return np.sqrt(R)*rr.dust(m, R, np.zeros(5), 0., 1., False)[0]


def geometry(r):
    """Geometry matrices on the nodal and midpoint dust trajectory."""
    t = np.linspace(0., r.t[-1], 2*r.n+1)
    R, ds = CubicSpline(r.t, np.array([r.R, r.ds]).T)(t).T
    eye = np.eye(5)
    A = np.array([rr.dust(r.m, R, e, 0., 0., False)[0].T for e in eye])
    A = A.transpose(1, 2, 0)
    O = rr.dust(r.m, R, np.zeros(5), 1., 0., False)[0].T
    b = direct(r.m, R).T
    # R decreases with dust proper time. Differentiate only a smooth geometry factor.
    dR = direct(r.m, R+1.e-20j).T.imag/1.e-20
    B = (A @ b[:, :, None])[:, :, 0]+rr.path(R)[2][:,None]*dR
    return ds[:,None,None]*A, ds[:,None]*O, ds[:,None]*B


def layer(r, matrices, outer, integrated):
    """Dust traces by RK4 on shifted states. No derivative of the wave is taken."""
    A, O, B = matrices
    t = np.linspace(0., r.t[-1], 2*r.n+1)
    drive = CubicSpline(r.t, np.column_stack([outer, integrated]))(t)
    force = O*drive[:, :1] + B*drive[:, 1:]
    state = np.zeros((r.n+1,5))
    for i, h in enumerate(np.diff(r.t)):
        u, j = state[i], 2*i
        k1 = A[j]@u+force[j]
        k2 = A[j+1]@(u+h*k1/2)+force[j+1]
        k3 = A[j+1]@(u+h*k2/2)+force[j+1]
        k4 = A[j+2]@(u+h*k3)+force[j+2]
        state[i+1] = u+h*(k1+2*k2+2*k3+k4)/6
    return 2*state[:, :2].T/np.sqrt(r.R) + integrated


def exterior(tr, trace):
    """Solve the moving interface and gap up to the initial receiver V."""
    r = tr.r
    matrices = geometry(r)
    def advance(drives):
        sides = layer(r, matrices, *drives)
        def gap(field):
            c = primitive(primitive(tr.pg*field, r.U), tr.vgap, 1)
            return (sides[0]+c.diagonal())[:,None]-c
        ann = iterate(sides[0][:,None], gap)
        inner = tr.donor.solve(sides[1], trace, False)
        outer = -r.dcut*primitive(tr.pg*ann, r.U).diagonal()/tr.factor
        return np.array([outer, inner]), ann[:, -1]
    drives = iterate(np.array([np.zeros_like(trace), trace]), lambda x: advance(x)[0])
    return advance(drives)[1]


def transfer(tr, trace):
    """Use inside predict.experiment. The input is Φ_i(U_i(t), V_i(0)), quiet at t=0."""
    value = np.asarray(trace, dtype=float)
    if value.shape != tr.r.t.shape or not np.all(np.isfinite(value)) or value[0] != 0:
        raise ValueError("Supply one finite master value per time with a quiet first point")
    scale = norm(value)
    if scale == 0:
        return np.zeros_like(value)
    # Keep all homogeneous evolution, including the moving dust and memory variable.
    # Only the perturbations start at zero. This leaves the original receiver untouched.
    r = copy(tr.r)
    r.init = r.init.copy()
    r.init[9:-2] = 0.
    f = exterior(tr, value/scale)
    def arrive(I):
        outgoing = r.solve(I)[0][1]
        return tr.wall.solve(outgoing, f, False)
    I = iterate(f, arrive, 1.e-12)
    return scale*r.solve(I)[0][2]
