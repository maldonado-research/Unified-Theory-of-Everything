"""Offline checks of static layers, surface stresses and the public snapshot."""
import json
from pathlib import Path
import re
from mpmath import mp

if not __debug__:
    raise RuntimeError("Enable checks")


def inventory():
    root = Path(__file__).resolve().parent
    data = json.loads((root/"INVENTORY.json").read_text(encoding="utf8"))
    previous = json.loads((root/"../synchronization/INVENTORY.json").read_text(encoding="utf8"))
    assert data["comparison_reference"] == "../synchronization/INVENTORY.json"
    z = data["zenodo"]
    concepts = z["concept_inventory"]
    versions = {n for c in concepts for n in c["versions"]}
    assert len({c["concept"] for c in concepts}) == z["concepts"] == 9
    assert all(c["latest_version"] in c["versions"] for c in concepts)
    assert {c["latest_version"] for c in concepts} == set(z["latest_search"]["versions"])
    assert len(versions) == sum(len(c["versions"]) for c in concepts) == z["versions"] == 212
    for query in (z, z["cross_check"], z["orcid_search"]):
        assert query["versions"] == sum(query["page_lengths"])
        assert query["start_utc"] <= query["end_utc"]
        assert "allversions=true" in query["first_page"]
    assert z["cross_check"]["versions"] == z["versions"]
    who = z["orcid_search"]
    assert z["orcid"] in who["first_page"] and not (who["extra"] or who["missing"])
    assert len(set(z["name_only_matches"])) == 10 and set(z["name_only_matches"]) < versions
    attributed = versions - set(z["name_only_matches"])
    assert len(attributed) == who["versions"] == z["orcid_match_count"] == 202
    prior = {n for c in previous["zenodo"]["concept_inventory"] for n in c["versions"]}
    added = {v["version"] for v in z["added"]}
    assert versions-prior == added == {25396995, 25398462}
    assert added < attributed and not prior-versions and not z["removed"]
    assert len(data["websites"]) == 4
    for page in data["websites"].values():
        assert re.fullmatch("[a-f0-9]{64}", page["sha256"])
    repos = data["github"]
    assert repos.keys() == previous["github"].keys() and len(repos) == 7
    advances = {"HDblast": 7, "Unified-Theory-of-Everything": 2}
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


def layers():
    mp.dps = 45
    R, M, k = mp.mpf("1.8"), mp.mpf(8), 6
    A = mp.sqrt(1+R**2)
    d = lambda m: mp.sqrt(A*A-m/R**2)
    D = d(M)
    Q = 1+2*R**2
    B = Q/(A*D)
    gamma = (B-1)/3
    y = lambda m: B*(A-d(m))*(d(m)-D)
    sigma = 3*(A-D)/(k*R)
    # Direct extrinsic curvature calculation at zero power.
    p = ((R+M/R**3)/D-R/A+2*(D-A)/R)/k
    assert mp.almosteq(p, gamma*sigma)
    measure = lambda m: 3/(2*k*R**3*d(m))
    local = lambda m: (Q/d(m)**2-1)/3
    assert mp.almosteq(mp.quad(measure, [0,M]), sigma)
    assert mp.almosteq(mp.quad(lambda m: measure(m)*local(m), [0,M]), p)
    threshold = R**2*(3+2*R**2)/4
    frac = (mp.sqrt(Q/4)-D)/(A-D)
    assert threshold < M < R**2*(A*A-Q**2/(16*A*A))
    assert mp.almosteq(local(threshold), 1)
    assert mp.almosteq(mp.quad(measure,[threshold,M])/sigma, frac)
    assert gamma < 1 < local(M)
    for i in range(101):
        m = M*i/100
        assert mp.almosteq((Q+y(m))/d(m)**2-1+2*R**2*mp.diff(y,m), 3*gamma)
    print("surface and outer volume ratios, violating fraction",
          *(mp.nstr(v,12) for v in (gamma,local(M),frac)))

    # Analytic envelopes for the entire support.
    w = mp.mpf(".01")
    L, U = R-w/2, R+w/2
    C = B*(A-D)/(2*R**2*D)
    Y = B*(A-D)**2/4
    f = 1+L*L-M/L**2
    N = 1+(2+Y/R**2)*U**2
    g = 2*U*(2+Y/R**2)/f+N*(2*U+2*M/L**3)/f**2
    h = w*U**3*C/R**2
    err = (w/2*(g+8*U**3*C/R**2)+h*(2+N/f))/3
    assert f>0 and h<mp.mpf(".00419") and err<mp.mpf(".04969")
    assert 0 < gamma-err < gamma+err < mp.mpf(".62628")
    assert mp.almosteq(mp.quad(lambda m: 1/(2*R**2*d(m)**2), [0,M]), mp.log(A/D))
    delta_clock = w*U*Y/(R**2*f)
    assert 0 < delta_clock < mp.mpf(".001160")
    print("limiting cavity lapse, log clock correction bound",
          mp.nstr(D/A,12), mp.nstr(delta_clock,12))
    print("uniform radial ratio bound, tangential error",
          mp.nstr(h,12), mp.nstr(err,12))

    # Direct TOV with a cumulative cubic (continuous density across the edges).
    def pressure(s,width):
        r = R+width*(s-mp.mpf(".5"))
        mass = lambda x: M*x**2*(3-2*x)
        m = mass(s)
        F = 1+r**2-m/r**2
        rho = 3*mp.diff(mass,s)/(2*k*r**3*width)
        radial = lambda x: 3*y(mass(x))/(k*R**2)
        pr = radial(s)
        grad = (r**2+m/r**2+k*r**2*pr/3)/F
        pt = pr+((rho+pr)*grad+r*mp.diff(radial,s)/width)/3
        u = (r**2+m/r**2)/F
        v = k*r**2*pr/(3*F)
        identity = rho*u+(2+2*u+v)*pr
        return rho,pr,pt,identity,width/mp.sqrt(F)

    for i in range(1,100):
        rho,pr,pt,_,_ = pressure(mp.mpf(i)/100,w)
        assert 0 < pr/rho < h and abs(pt/rho-gamma)<err
    for j in (0,2,4):
        width = w/10**j
        def integrated(index):
            def f(s):
                values = pressure(s,width)
                return values[index]*values[-1]
            return mp.quad(f,[0,1],method="gauss-legendre")
        density,radial,stress,identity = map(integrated,range(4))
        assert mp.almosteq(3*stress, identity)
        def clock(s):
            r = R+width*(s-mp.mpf(".5"))
            m = M*s**2*(3-2*s)
            return width*r*y(m)/(R**2*(1+r**2-m/r**2))
        assert 0 < mp.quad(clock,[0,1]) < delta_clock*width/w
        assert abs(density/sigma-1) < width
        assert 0 < radial/density < h*width/w
        assert abs(stress/density-gamma)<err*width/w

    # Conservative lower test radius and upper mass for the comparison.
    r, mass = mp.mpf("4.68"), mp.mpf("9.396")
    speed2 = (r**2+mass/r**2)/(1+r**2-mass/r**2)
    assert 2*mass < r**2 and speed2 < 1
    print("static layer checks passed")


if __name__ == "__main__":
    inventory()
    layers()
