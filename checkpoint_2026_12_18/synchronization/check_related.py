"""Offline checks of orientation uncertainty, finite records and the public snapshot."""
import json
from pathlib import Path
import re
from mpmath import mp

if not __debug__:
    raise RuntimeError("Enable checks")


def inventory():
    root = Path(__file__).resolve().parent
    data = json.loads((root/"INVENTORY.json").read_text(encoding="utf8"))
    previous = json.loads((root/"../emitter/INVENTORY.json").read_text(encoding="utf8"))
    assert data["comparison_reference"] == "../emitter/INVENTORY.json"
    z = data["zenodo"]
    concepts = z["concept_inventory"]
    versions = {n for c in concepts for n in c["versions"]}
    assert len({c["concept"] for c in concepts}) == z["concepts"] == 9
    assert all(c["latest_version"] in c["versions"] for c in concepts)
    assert {c["latest_version"] for c in concepts} == set(z["latest_search"]["versions"])
    assert len(versions) == sum(len(c["versions"]) for c in concepts) == z["versions"] == 210
    for query in (z, z["cross_check"], z["orcid_search"]):
        assert query["versions"] == sum(query["page_lengths"])
        assert query["start_utc"] <= query["end_utc"]
        assert "allversions=true" in query["first_page"]
    assert z["cross_check"]["versions"] == z["versions"]
    who = z["orcid_search"]
    assert z["orcid"] in who["first_page"] and not (who["extra"] or who["missing"])
    assert len(set(z["name_only_matches"])) == 10 and set(z["name_only_matches"]) < versions
    attributed = versions - set(z["name_only_matches"])
    assert len(attributed) == who["versions"] == z["orcid_match_count"] == 200
    prior = {n for c in previous["zenodo"]["concept_inventory"] for n in c["versions"]}
    added = {v["version"] for v in z["added"]}
    assert versions-prior == added == {25394712, 25395417, 25395571}
    assert added < attributed and not prior-versions and not z["removed"]
    assert len(data["websites"]) == 3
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


def rate(r):
    def moment(k):
        return mp.besseli(1, k)/mp.besseli(0, k)
    lo, hi = mp.mpf(0), mp.mpf(1)
    while moment(hi) < r:
        hi *= 2
    for _ in range(145):
        k = (lo+hi)/2
        if moment(k) < r:
            lo = k
        else:
            hi = k
    assert abs(moment(k)-r) < mp.mpf("1e-39")
    return (k*r-mp.log(mp.besseli(0, k)))/mp.log(2)


def phase():
    mp.dps = 50
    # Check directly by integrating over a posterior on the circle.
    k = mp.mpf(4)
    norm = mp.besseli(0, k)
    r = mp.besseli(1, k)/norm
    def average(f):
        return mp.quad(lambda x: mp.exp(k*mp.cos(x))*f(x), [-mp.pi, 0, mp.pi])/(2*mp.pi*norm)
    assert mp.almosteq(average(lambda x: mp.cos(x)), r)
    assert mp.almosteq(average(lambda x: abs(mp.exp(1j*x)-r)**2), 1-r*r)
    nats = average(lambda x: k*mp.cos(x)-mp.log(norm))
    assert abs(nats/mp.log(2)-rate(r)) < mp.mpf("1e-39")
    # Half the trials have posterior moment zero, the rest 4/5.
    vals = (0, mp.mpf(4)/5)
    error = lambda a, x: 1+a*a-2*a*x
    assert mp.almosteq(sum(error(x, x) for x in vals)/2, mp.mpf("0.68"))
    assert mp.almosteq(sum(error(sum(vals)/2, x) for x in vals)/2, mp.mpf("0.84"))
    # Slope of L(sqrt(w)) is increasing.
    slopes = [k*mp.besseli(0, k)/(2*mp.besseli(1, k)) for k in map(mp.mpf, (0.01, 0.1, 1, 4, 100, 10000))]
    assert all(y > x for x, y in zip(slopes, slopes[1:]))
    for epsilon, optimum, forced in [
            ("0.5", "1.49926500", "1.55355885"),
            ("0.1", "3.92270372", "3.92451845"),
            ("0.01", "7.24822066", "7.24823870"),
            ("0.001", "10.57018447", "10.57018465")]:
        e = mp.mpf(epsilon)
        opt, unit = rate(mp.sqrt(1-e*e)), rate(1-e*e/2)
        assert abs(opt-mp.mpf(optimum)) < mp.mpf("5e-9")
        assert abs(unit-mp.mpf(forced)) < mp.mpf("5e-9")
        print("RMS, optimized and unit gain bits", epsilon, mp.nstr(opt, 14), mp.nstr(unit, 14))


def discrete():
    def w(p):
        return p*mp.sinc(mp.pi*p)**2
    for M in (2, 3, 4, 181, 182):
        p = mp.mpf(1)/M
        slope = mp.diff(w, p)
        for i in range(401):
            x = mp.mpf(i)/400
            if M == 2:
                assert w(x)+w(1-x) <= 4/mp.pi**2+mp.eps*10
            else:
                assert slope > 0 and w(x) <= w(p)+slope*(x-p)+mp.eps*10
        a = mp.pi/M
        r = mp.sin(a)/a
        mse = mp.quad(lambda x: abs(mp.exp(1j*x)-r)**2, [-a, a])/(2*a)
        assert abs(mse-(1-M*w(p))) < mp.mpf("1e-45")
        if M >= 181:
            assert (mp.sqrt(mse) <= mp.mpf("0.01")) == (M == 182)
            print("states and optimal RMS", M, mp.nstr(mp.sqrt(mse), 14))


def joint():
    # Product target with one real sinusoidal temporal harmonic.
    goal = mp.mpf("0.01")
    def rms(d, m):
        return mp.sqrt(1-(mp.cos(mp.pi/(d+1))*mp.sinc(mp.pi/m))**2)
    assert mp.sin(mp.pi/314) > goal >= mp.sin(mp.pi/315)
    assert abs(rms(314, 182)-mp.mpf("0.0140986")) < mp.mpf("5e-8")
    d0, m0 = 446, 255
    bound = d0*m0
    assert rms(d0, m0) < goal
    # For each possible d test the largest m with product strictly smaller.
    for d in range(314, (bound-1)//182 + 1):
        assert rms(d, (bound-1)//d) > goal
    t = mp.mpf("0.009769")
    assert mp.sqrt(1-(1-t*t)*mp.sinc(mp.pi/850)**2) < mp.mpf("0.0099994")
    print("joint one-tone minimum product, witness RMS", bound, mp.nstr(rms(d0, m0), 12))


if __name__ == "__main__":
    inventory()
    phase()
    discrete()
    joint()
