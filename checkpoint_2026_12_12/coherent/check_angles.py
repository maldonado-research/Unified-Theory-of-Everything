"""Exact estimates at the end of the radiation launch in ANGLES.md."""
from sympy import Matrix, Rational as Q, eye

E0, A0 = Q(".9781151496823585"), Q("4.7")
R0 = Q(".999")*A0
OMEGA = Q("1511.7043847258083")
D_MIN, D_MAX = Q(".00831"), Q(".00832")
K_MIN, K_MAX = Q(".901"), Q(".91091")


def positive(A):
    assert A == A.T
    assert all(A[:i, :i].det() > 0 for i in range(1, A.rows+1))


def integrated_state():
    """A lower Lyapunov certificate, using the cutoff norm in CONTROL.md."""
    omega = OMEGA*Matrix.diag(1, 4)
    G = Matrix([Q("66.53692346204019"), Q("116.64192840712242")])
    L = Matrix.vstack(Matrix.hstack(0*omega, omega),
                      Matrix.hstack(-omega, -G*G.T/2))
    P = Matrix([[1003469, 49090, 329429, -102056],
                [49090, 609435, 408225, 82357],
                [329429, 408225, 783063, -190020],
                [-102056, 82357, -190020, 254808]]) / 10**9
    positive(eye(4) + L.T*P + P*L)
    positive(Q(".002")*eye(4) - P)
    positive(P[:2, :2] - Q(".000603")*eye(2))
    assert Q(".000603")-Q(".002")*Q(".000001") > Q(".0006")


def refined_donor():
    assert D_MIN < 4*Q("3.1415")/OMEGA < 4*Q(22, 7)/OMEGA < D_MAX
    beta0 = A0**2/(4*E0) + E0/R0**2
    def ratio(k):
        return (2*k + 1/(2*k))**2
    assert ratio(Q(".9109")) < 4*beta0**2/(1+R0**2) < ratio(K_MAX)
    # Lower bound on the rapidity decay from the donor radius and mass.
    assert Q("4.68")**2 > Q(".977")**2*(1+Q("4.68")**2)
    assert Q(".977")+E0/Q("4.71")**3 > Q(".98")
    assert Q(".9109")*(1-Q("1.3")*D_MAX) > K_MIN
    assert K_MAX/(1+Q(".98")*D_MIN) < Q(".90356")
    assert R0-Q(".54")*D_MAX > Q("4.69")
    assert Q("4.796")**2 < 1+(R0-Q(".54")*D_MAX)**2
    assert 1+Q("4.698564")**2 < Q("4.804")**2
    # Bounds on R from the constant and z-dependent terms.
    low = R0 + Q("4.82")*(K_MIN-1/K_MIN)*D_MAX/2
    low += Q("4.78")*(K_MIN+1/(2*K_MIN))*Q(".0006")/2
    high = R0 + Q("4.78")*(K_MAX-1/K_MAX)*D_MIN/2
    high += Q("4.82")*(K_MAX+1/K_MAX)*Q(".00102")/2
    rlo, rhi = Q("4.6931"), Q("4.6966")
    assert rlo < low < high < rhi
    assert Q("4.7984")**2 < 1+rlo**2
    assert 1+rhi**2 < Q("4.8019")**2
    y = Q("1.000001")
    b = Q(".90356")*y
    assert b < 1
    assert 2*E0*(Q("4.7984")*(b+1/b)/2-E0*y/(2*rlo**2)) > Q("9.391")
    assert 2*E0*y*(Q("4.8019")*(K_MIN+1/K_MIN)/2-E0/(2*rhi**2)) < Q("9.402")


def radiation_end():
    tau = Q(".0011")
    assert Q(".000995")*A0/(A0**2-tau**2-tau) < (A0-R0)/A0**2
    assert Q(".000995")/A0**2 > Q(".000045")
    amin = Q("4.699")
    assert Q(".00005")+Q(".01")*(amin**-2+2*Q(".017")**2) < Q(".00051")
    tmin = amin*Q(".99949")*(D_MIN-Q(".00102"))/(Q("4.804")*K_MAX-E0/Q("4.699")**2)
    tmax = A0*(D_MAX-Q(".0006")/2)/(Q("4.796")*K_MIN-E0/Q("4.69")**2)
    assert Q(".0079") < tmin < tmax < Q(".00882")
    assert Q(".000045")+Q(".0079")/A0**2 > Q(".00040")
    assert Q(".00005")+Q(".00882")*(amin**-2+2*Q(".00051")**2) < Q(".00045")
    assert (A0**2-Q("9.402"))/2 == Q("6.344")
    assert (A0**2-Q("9.391"))/(2*Q(".99955")) < Q("6.3524")
    assert Q("6.344")/A0**4 > Q(".01300")
    assert Q("6.3524")/amin**4 < Q(".01303")
    assert Q(".01303")+Q(".00045") == Q(".01348")
    assert Q(".01300")+Q(".00040") == Q(".01340")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    integrated_state()
    refined_donor()
    radiation_end()
    print("All-angle radiation endpoints verified")
