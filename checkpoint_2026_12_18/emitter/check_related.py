"""Offline checks for the two-slot phase calculation and public inventory."""
from fractions import Fraction as Q
from math import fsum, isclose, log, log1p
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable checks")


def divergence(prob, ref):
    assert min(prob) >= 0 and min(ref) > 0
    assert sum(prob) == sum(ref) == 1
    return fsum(x * log(x / y) for x, y in zip(prob, ref) if x)


def phases(p, j, t, n):
    # Label zero means empty. The remaining n labels are phase bins.
    def weight(a, b):
        if not a and not b:
            return 1 - 2*p + j
        if not a or not b:
            return (p - j)/n
        return t/n if a == b else (j - t)/(n*(n - 1))

    bins = range(n + 1)
    prob = [[weight(a, b) for b in bins] for a in bins]
    marginal = [1 - p] + [p/n]*n
    assert [sum(row) for row in prob] == marginal
    assert [sum(col) for col in zip(*prob)] == marginal
    assert sum(prob[a][a] for a in range(1, n+1)) == t
    return [x for row in prob for x in row]


def check():
    p, s = Q(1, 10), Q(1, 4)
    j, t = Q(1, 20), Q(13, 272)
    assert s*p*p < t < j < p
    assert (j-t)*(1-2*p+j) == (1-s)*(p-j)**2
    assert t/j == Q(65, 68)
    ref = phases(p, p*p, s*p*p, 4)
    opt = phases(p, j, t, 4)
    assert divergence(ref, ref) == 0
    cost = divergence(opt, ref)
    occ = [1-2*p+j, p-j, p-j, j]
    iid = [(1-p)**2, p*(1-p), p*(1-p), p*p]
    phase = divergence([t/j, 1-t/j], [s, 1-s])
    assert isclose(cost, divergence(occ, iid) + j*phase, abs_tol=1e-14)
    for x in (t, Q(49, 1000), Q(51, 1000), p):
        alt = phases(p, x, t, 4)
        excess = divergence(alt, ref) - cost
        assert excess > 0 and isclose(excess, divergence(alt, opt), abs_tol=1e-14)
    # Check the two asymptotic bounds for t=p/2 and s=p, using stable logs.
    for k in (2, 4, 8, 16):
        p = 10.0**(-k)
        t = p/2
        lower = t*log(t/p**3) + (1-t)*(log1p(-t)-log1p(-p**3))
        upper = (t*log(t/p**3) + 2*(p-t)*(log(0.5)-log1p(-p))
                 + (1-2*p+t)*(log1p(-2*p+t)-2*log1p(-p)))
        scale = p*log(1/p)
        assert lower < upper and max(abs(lower-scale), abs(upper-scale)) < 2*p
    print(f"Two-slot minimum {cost:.9f} nats, four phases")

    inv = json.loads(Path(__file__).with_name("INVENTORY.json").read_text())
    z = inv["zenodo"]
    rows = z["concept_inventory"]
    versions = [v for row in rows for v in row["versions"]]
    ids = set(versions)
    assert len(rows) == len({row["concept"] for row in rows}) == z["concepts"] == 9
    assert all(row["latest_version"] in row["versions"] for row in rows)
    assert len(versions) == len(ids) == z["versions"] == 207
    assert sum(z["page_lengths"]) == sum(z["cross_check"]["page_lengths"]) == len(ids)
    missing = set(z["name_only_matches"])
    assert missing <= ids and len(ids - missing) == z["orcid_match_count"] == 197
    by_orcid = z["orcid_search"]
    assert sum(by_orcid["page_lengths"]) == by_orcid["versions"] == len(ids - missing)
    assert not by_orcid["extra"] and not by_orcid["missing"]
    added = {r["version"] for r in z["added"]}
    assert len(added) == len(z["added"]) == 7 and added <= ids - missing
    assert not z["removed_or_reassigned"] and 25394712 not in ids
    later = z["hdblast_pairs"]["later_record"]
    assert later["doi"] == "10.5281/zenodo.25394712" and later["same_orcid"]
    assert int(later["concept"]) in {row["concept"] for row in rows}
    print("One additional HDblast version verified by separate direct lookup")
    repos = inv["github"]
    assert len(repos) == 7
    assert {k for k, v in repos.items() if v["commit"] != v["baseline"]} == {
        "HDblast", "Unified-Theory-of-Everything"}
    print(f"Inventory consistency checked for {len(ids)} versions and {len(repos)} repositories")


if __name__ == "__main__":
    check()
