"""Check the local source record and the tensor and kinetic identities in SOURCES.md."""
import json
from pathlib import Path
import re

import numpy as np
import sympy as sp

import waves

if not __debug__:
    raise RuntimeError("Enable checks")


def references():
    """Check citations and metadata offline. PDF hashes refer to retrieval time."""
    root = Path(__file__).resolve().parent
    record = json.loads((root / "SOURCES.json").read_text(encoding="utf8"))
    note = (root / "SOURCES.md").read_text(encoding="utf8")
    citations = set(re.findall(r"https://arxiv.org/pdf/[^)]+", note))
    pdfs, queries = record["pdfs"], record["queries"]
    assert citations == {p["url"] for p in pdfs if p["cited_in_comparison"]}
    assert len({p["primary_id"] for p in pdfs}) == len(pdfs)
    for p in pdfs:
        url = "https://arxiv.org/pdf/" + p["primary_id"].removeprefix("arxiv:")
        assert re.fullmatch(re.escape(url) + r"v[1-9]\d*", p["url"])
        assert re.fullmatch("[0-9a-f]{64}", p["sha256"])
        assert p["version_date"] and p["title"]
    ids = [key for q in queries for key in q["ranked_ids"]]
    assert all(0 < len(q["ranked_ids"]) <= q["k"] for q in queries)
    assert all(q["to"] == record["date_utc"] for q in queries)
    counts = record["counts"]
    assert counts["searches"] == len(queries)
    assert counts["date_filtered"] == sum("from" in q for q in queries)
    assert counts["ranked_hits"] == len(ids)
    assert counts["distinct_primary_ids"] == len(set(ids))
    assert counts["versioned_pdfs"] == len(pdfs)
    assert counts["cited_in_comparison"] == len(citations)
    assert "https://arxiv.org/pdf/hep-th/0006146v2" in citations
    print("Source metadata and citations agree", counts)


def potential():
    # Derive the potential by conjugating the full optical derivative.
    r, F, N, k, G, K, m, rho, p = sp.symbols("r F N k G K m rho p",positive=True)
    phi, dphi, ddphi = sp.symbols("phi dphi ddphi")
    dr = N*sp.sqrt(F)
    Fr = 2*r + 2*m/r**3 - 2*K*r*rho/3
    Nr = N*(r+m/r**3+K*r*p/3)/F

    def dx(z):
        return (z.diff(r)+z.diff(F)*Fr+z.diff(N)*Nr)*dr+z.diff(phi)*dphi+z.diff(dphi)*ddphi

    h = phi/r**sp.Rational(3,2)
    wave = -dx(r**3*dx(h))/r**3+N*N*(k/r**2+2*K*G)*h
    f = 1+r**2-m/r**2
    W = sp.Rational(15,4)+(k+sp.Rational(3,4))/r**2+9*m/(4*r**4)
    V = W+K*(2*G-(rho-p)/2)
    assert sp.simplify((wave*r**sp.Rational(3,2)+ddphi-phi*N**2*V).subs(F,f))==0
    # Compare vacuum values against the wave code and its definite integral.
    fn = sp.lambdify((r,m,k),f*W,"numpy")
    primitive = sp.lambdify((r,m,k),sp.integrate(W,r),"numpy")
    radii = np.linspace(4.665,4.7,61)
    for ell in (2,3,20,60):
        L = ell*(ell+2)
        for mass in (0.,waves.CAP,waves.MU):
            np.testing.assert_allclose(fn(radii,mass,L),waves.vacuum(radii,mass,L),rtol=1e-14)
            np.testing.assert_allclose(primitive(radii,mass,L)-primitive(4.665,mass,L),
                waves.exterior_integral(4.665,radii,mass,L),rtol=1e-12,atol=3e-13)
    print("Tensor optical identity and vacuum limits passed")


def moments():
    # Fixed covariant momenta in the three tangential directions.
    z,weights = np.polynomial.legendre.leggauss(8)
    theta = np.arange(16)*np.pi/8
    z,theta = np.broadcast_arrays(z[:,None],theta)
    u = np.sqrt(1-z*z)
    n = np.stack([u*np.cos(theta),u*np.sin(theta),z],axis=-1).reshape(-1,3)
    weights = np.repeat(weights,16)/32
    B = np.array([[1.,-.3,.2],[-.3,-.7,.1],[.2,.1,-.3]])
    qq = np.sum(n*(n@B),axis=1)
    assert np.isclose(weights@(qq**2),2*np.sum(B**2)/15)
    for v2 in (.02,.5,.956,.99,1.):
        # Unit energy in the background. v2=1 tests a massless limit.
        def stress(h):
            g = np.eye(3)+2*h*B
            p = n*np.sqrt(v2)
            up = p @ np.linalg.inv(g)
            E = np.sqrt((1-v2)+np.sum(up*p,axis=1))
            return (up.T*(weights/E))@p/np.sqrt(np.linalg.det(g))
        step = 1.e-5
        derivative = (stress(step)-stress(-step))/(2*step)
        np.testing.assert_allclose(derivative,-2*(v2/3-v2**2/15)*B,atol=6.e-10)
    u0 = 4.67**2/(1+4.67**2)
    assert 8*u0/15-.5>.00995
    assert 2*u0/3-2*u0**2/15-.5>.01554
    print("Direct momentum quadrature passed. Lower reference speed squared",u0)


def memory():
    # Principal symbol of the nested bracket in the radial canonical pair.
    r,w = sp.symbols("r w")
    N,F,A = (sp.Function(j)(r) for j in ("N","F","A"))
    mass,J,B = sp.symbols("mass J B",positive=True)
    energy = sp.sqrt(mass**2+F*w**2+J/r**2)
    H = N*energy
    a = N*A*B/(r**2*energy)

    def bracket(x,y):
        return x.diff(r)*y.diff(w)-x.diff(w)*y.diff(r)

    rr = bracket(a,bracket(a,H)).subs(w,0).expand()
    coeff = rr.coeff(A.diff(r),2)
    assert sp.simplify(coeff-(N**3*F*B**2/(r**4*energy**3)).subs(w,0))==0
    assert not rr.has(A.diff(r,2))
    # Independent local trajectory check. At a circular radius set A=0,
    # let h grow linearly and differentiate Hamilton's equations at rest.
    t,b,s = sp.symbols("t b s",positive=True)
    q = sp.Function("q")(t)
    sol = sp.dsolve(q.diff(t,2)+b*q-s*t,q,ics={q.subs(t,0):0,q.diff(t).subs(t,0):0})
    assert sp.simplify(sol.rhs.diff(t,3).subs(t,0)-s)==0
    print("Radial bracket coefficient and positive forced trajectory sign passed")


if __name__=="__main__":
    references()
    potential()
    moments()
    memory()
