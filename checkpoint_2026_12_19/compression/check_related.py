"""Checks for the shell compression law, high angular degrees and public inventory."""
from math import sqrt, exp, sin, cos, tan, pi
from pathlib import Path
import json
import re

from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as sy


def zero(value):
    value = sy.factor(value)
    assert value == 0, value


def tide():
    # Vacuum scalar reconstruction from the previous edition.
    r, L, sigma = sy.symbols("r L sigma", positive=True)
    O = sy.Function("Omega")(r)
    m = L-3
    f = 1+r*r
    A = sy.sqrt(f)
    J = 1/(2*r*m)
    c, a = A/r, r/A
    lam, D = L/r**2, m/r**2
    h = J*((m/(3*r**2)-1)*O + f*O.diff(r)/r)
    C = J*(f*O.diff(r,2) - (r+2/r)*O.diff(r)+(1-2*m/(3*r**2))*O)
    V = A*h.diff(r)-c*C
    E = 6*c*V-2*D*h
    M = -2*V
    zero(E+L*O/(3*r**5))
    zero(lam*M-A*E.diff(r)-4*c*E)
    zero(3*V/D + A*J*(O/r-O.diff(r)))
    zero(((c-a)*E+lam*M)/D+2*L*f*J*(f*O.diff(r)-r*O)/(3*r**2*A**3))
    # Four restoring coefficients for the dilute limit, after converting clocks.
    w = a/(3*c)
    h1 = (1+w)*(a-3*c*sigma)
    b = f**2*(1+w)*(r/f-3*sigma/r)
    zero(1/f-w*D-(6-L)/(3*f))
    zero(h1-b/(A*f))
    zero((3*c*w+a)*D-2*m*A/(f*r))
    zero(lam*sigma-3*c*h1-(L*f*sigma/r**2-3*b/r)/f)
    print("Vacuum tides and dilute equations agree")


def radial_system():
    L, j, f, R, Z, W = sy.symbols("L j f R Z W")
    g, C = 2*j-1, L+3*(2*j-1)
    H = 1+g/f
    gamma = 4*j/(f*(H+3*R))
    # Logarithmic radial matrix before the change to (Z,W).
    psi = W+3*Z
    X = C*Z-f*gamma*psi
    psi_r = (1+3*R-12*j/C)*psi+(1/f-3*(H+3*R)/C)*X
    X_r = (L*(1+R)-4+(3*R-1)*g)*psi-3*(1+R)*X
    gamma_r = (gamma.diff(j)*(-2*j)+gamma.diff(f)*2*H*f
               +gamma.diff(R)*2*R*(1-H))
    zero(gamma_r-gamma*(gamma-4))
    Z_r = (X_r+f*(2*H*gamma+gamma_r)*psi+f*gamma*psi_r+12*j*Z)/C
    zero(Z_r-gamma*Z-(1+R)*W)
    zero(psi_r-3*Z_r-(L/f-6*gamma)*Z+(2+gamma)*W)
    # Terms of order k in the Riccati equation.
    F = 1+R
    b = sy.symbols("b")
    q0 = (H+R)/(2*F**2)-(1+gamma)/F
    zero(-b*(H+R)/F + (2+2*gamma)*b+2*F*b*q0)
    zero(-F*(3+q0)-gamma+2+3*R+(H+R)/(2*F))
    print("Radial change of variables and the first transport correction agree")


def matching():
    # Mean curvatures, jumps and next term in the growth exponent.
    w, alpha, c, sigma, t = sy.symbols("w alpha c sigma t", positive=True)
    ci, co = c+alpha/2, c-alpha/2
    a = 3*w*c
    ai, ao = a-(2+3*w)*alpha/2, a+(2+3*w)*alpha/2
    zero(ai+alpha-3*w*co)
    G = 2+3*sigma
    nu = ci**2-co**2
    jump_prime = -3*nu-ao**2+ai**2+G*(co*(ao-co)-ci*(ai-ci))
    B = 2*c*(w*(1+3*w)-2*sigma)/(w+sigma)
    zero(jump_prime+2*alpha*(a-c)+3*(w+sigma)*alpha*B)
    zero((B+4*c)/(1+w)-6*w*c/(w+sigma))
    # Constant part of the induced lapse equation at t=w.
    F = 1+w
    A1, A2 = ai+3*w*ci, ao+3*w*co
    v1 = -ci*(2+3*w)-(ai+w*ci)/(2*F)
    v2 = -co*(2+3*w)-(ao+w*co)/(2*F)
    y = alpha*((v1+v2)/2-B)/(2*sy.sqrt(F))
    C = (A2*(alpha*v2/2-y*sy.sqrt(F))
         -A1*(-alpha*v1/2+y*sy.sqrt(F))+2*alpha*nu)/alpha
    slope = sy.diff(-alpha*sy.sqrt(1+t)*(2+3*w-3*t)/2,t).subs(t,w)
    t2 = C-slope*alpha*sy.sqrt(F)
    S = 4*alpha*c-alpha**2*(1+3*w)/(4*w)+6*w*c*B
    zero(t2-alpha**2*F/(4*w)-S)
    zero(sy.diff(S,sigma)+36*w*w*c**2*(1+w)/(w+sigma)**2)
    print("Jump algebra, compression limit and coefficient dependence agree")


def test(ell, sigma, radius=1.8, mu=8.):
    """Numerical check of the exact determinant on two positive radial solutions."""
    L = ell*(ell+2)
    k = sqrt(L)/radius
    ci = sqrt(1+1/radius**2)
    co = sqrt(1+1/radius**2-mu/radius**4)
    c, alpha = (ci+co)/2, ci-co
    ai, ao = 1/ci, (1+mu/radius**4)/co
    w = (ai+alpha)/(3*co)
    G = 2+3*sigma
    Z0 = -6*w*c/(w+sigma)
    shift = -alpha*sqrt((1+w)/w)/2
    S = (4*alpha*c-alpha**2*(1+3*w)/(4*w)
         +12*w*c*c*(w*(1+3*w)-2*sigma)/(w+sigma))/(2*sqrt(w))

    def response(s, details=False):
        # Advance theta = arctan(q/k) from either limiting starting angle.
        t = (s/k)**2
        def rhs(u,angles):
            out = []
            for j,(eps,m,cj) in enumerate(((1,0,ci),(-1,mu,co))):
                r = radius*exp(eps*u/k)
                f = 1+r*r-m/r**2
                P = t*cj*cj
                gamma = 4*m/((1+3*P)*r**4+m)
                A = radius**2/f-6*gamma/k**2
                for theta in angles[2*j:2*j+2]:
                    a, b = sin(theta),cos(theta)
                    out.append(A*b*b-eps*(2+2*gamma)*a*b/k-(1+P*r*r/f)*a*a)
            return out
        ans = solve_ivp(rhs,(-35.,0.),[0.,pi/2,0.,pi/2],method="DOP853",
                        rtol=8.e-13,atol=1.e-14)
        assert ans.success
        def fields(eps,m,cj,aj,pair):
            assert min(pair)>0 and max(pair)<pi/2
            assert abs(pair[0]-pair[1])<1.e-10
            # Normalize to psi=1 on this face.
            Z = 1/(3+eps*k*tan(pair.mean()))
            gamma = 4*m/((1+3*t*cj**2)*radius**4+m)
            V = (k*k+3*cj*(aj-cj))*Z/cj-cj*gamma
            phi = 3*(aj/cj+3*t)*Z-2-3*t
            U = 3*t*(V-(aj-cj))-2*V-(aj-cj)*phi
            prime = 1-3*m/radius**4-aj**2+G*cj*(aj-cj)
            return V,phi,U+G*V,prime
        vi,fi,hi,pi1 = fields(1,0,ci,ai,ans.y[:2,-1])
        vo,fo,ho,po = fields(-1,mu,co,ao,ans.y[2:,-1])
        # Unit proper displacement, match first spatial form and material law.
        qi = -(alpha*ho+po-pi1)/(ho-hi)
        qo = qi+alpha
        if not details:
            return fo*qo-fi*qi+ao-ai
        V = vi*qi
        D = (L-3)/radius**2
        X = 1+3*V/D
        Z = -(vo*qo-V+co*(ao-co)-ci*(ai-ci))/(alpha*(1+w))
        E = 6*ci*V-2*D*qi
        M = -2*V
        h = (1+w)*(alpha*(1+3*w)-3*co*(sigma-w))
        force = -((ci-ai)*E+k*k*M)/D
        # Check the two invariant surface equations independently of the solve.
        assert abs((s*s+1/(ci*radius)**2-w*D)*X+h*Z-force)<2.e-7
        assert abs((s*s+k*k*sigma-3*ci*h)*Z+(3*ci*w+ai)*D*X+E)<2.e-6
        return Z
    start = k*sqrt(w)+shift
    s = brentq(response,start-1.,start+1.,xtol=2.e-13)
    Z = response(s,True)
    print("ell",ell,"sigma",sigma,"s",s,"shift",s-k*sqrt(w),
          "scaled",k*(s-start),"predicted",S,"Z",Z,"limit",Z0)
    return s,abs(S-k*(s-start)),abs(Z-Z0)


def inventory():
    root = Path(__file__).resolve().parent
    data = json.loads((root/"INVENTORY.json").read_text(encoding="utf8"))
    previous = json.loads((root/"../../checkpoint_2026_12_18/medium/INVENTORY.json").read_text(encoding="utf8"))
    assert data["comparison_reference"] == "../../checkpoint_2026_12_18/medium/INVENTORY.json"
    z = data["zenodo"]
    concepts = z["concept_inventory"]
    versions = {n for c in concepts for n in c["versions"]}
    assert len({c["concept"] for c in concepts}) == z["concepts"] == 9
    assert all(c["latest_version"] in c["versions"] for c in concepts)
    assert {c["latest_version"] for c in concepts} == set(z["latest_search"]["versions"])
    assert len(versions) == sum(len(c["versions"]) for c in concepts) == z["versions"] == 217
    for query in (z, z["cross_check"], z["orcid_search"]):
        assert query["versions"] == sum(query["page_lengths"])
        assert query["start_utc"] <= query["end_utc"]
        assert "allversions=true" in query["first_page"]
    assert z["cross_check"]["versions"] == z["versions"]
    who = z["orcid_search"]
    assert z["orcid"] in who["first_page"] and not (who["extra"] or who["missing"])
    assert len(set(z["name_only_matches"])) == 10 and set(z["name_only_matches"]) < versions
    attributed = versions - set(z["name_only_matches"])
    assert len(attributed) == who["versions"] == z["orcid_match_count"] == 207
    prior = {n for c in previous["zenodo"]["concept_inventory"] for n in c["versions"]}
    added = {v["version"] for v in z["added"]}
    assert versions-prior == added == {25400717,25400740,25400986,25401369}
    assert added < attributed and not prior-versions and not z["removed"]
    assert len(data["websites"]) == 4
    for page in data["websites"].values():
        assert re.fullmatch("[a-f0-9]{64}", page["sha256"])
    repos = data["github"]
    assert repos.keys() == previous["github"].keys() and len(repos) == 7
    advances = {"HDblast": 4, "Unified-Theory-of-Everything": 2}
    for name, repo in repos.items():
        assert repo["baseline"] == previous["github"][name]["commit"]
        assert repo["new_commits"] == advances.get(name, 0)
        assert (repo["commit"] == repo["baseline"]) == (name not in advances)
        assert repo["url"].endswith(repo["commit"])
        paths = {f["path"] for f in repo["selected_files"]}
        assert len(paths) == len(repo["selected_files"]) and "README.md" in paths
        for f in repo["selected_files"]:
            assert re.fullmatch("[a-f0-9]{40}", f["git_blob_sha1"])
    print("public snapshot", len(versions), "versions,", len(attributed), "ORCID matches")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    inventory()
    tide()
    radial_system()
    matching()
    for sigma in (0.,1/3,1.):
        runs = [test(n,sigma) for n in (80,160,320)]
        for previous,current in zip(runs,runs[1:]):
            assert current[1]<.60*previous[1]
            assert current[2]<.82*previous[2]
        if sigma==1.:
            for record,expected in zip(runs,(33.828079,67.580017,135.078342)):
                assert abs(record[0]-expected)<5.e-7
    print("Surface, matching and numerical controls passed")
